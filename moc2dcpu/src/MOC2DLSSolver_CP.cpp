#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <moccp/sweep2dLinear.h>
#include <moccp/gencptable.h>
#include "moc2dcpu/MOC2DLSSolver_CP.h"

namespace moc2dcpu
{

  MOC2DLSSolverCP::MOC2DLSSolverCP(openmoc::TrackGenerator *track_generator, bool is_padded)
      : MOC2DLSSolver<segment_2D_linear, track_flat>(track_generator, is_padded)
  {
    std::string padded_str = is_padded ? "padded" : "unpadded";
    openmoc::log_printf(openmoc::HEADER, "[2D-MOC] Solver: LSR Assumption");
    openmoc::log_printf(openmoc::HEADER, "Sync: CP | Vec: %s | Sched: static", padded_str.c_str());

  }

  void MOC2DLSSolverCP::initialize()
  {
    MOC2DLSSolver<segment_2D_linear, track_flat>::initialize();
    FP_PRECISION partition_efficiency, load_imbalance;
    ext_id_index = handle_partition(&partition_efficiency, &load_imbalance);
    openmoc::log_printf(openmoc::HEADER, "PARTITION EFFICIENCY");
    openmoc::log_printf(openmoc::RESULT, "Partition Efficiency: %f", partition_efficiency);
    openmoc::log_printf(openmoc::RESULT, "Load Imbalance: %f", load_imbalance);

    openmoc::Track **_tracks = _track_generator->get2DTracksArray();
    int _num_2D_tracks = _track_generator->getNum2DTracks();
    this->max_num_2D_segment = 0;
    for (int i = 0; i < _num_2D_tracks; i++)
      if (_tracks[i]->getNumSegments() > max_num_2D_segment)
        max_num_2D_segment = _tracks[i]->getNumSegments();

    _timer->startTimer();
#pragma omp parallel
    {
      int tid = omp_get_thread_num();
      moccp::genDataAccessTable(ext_id_index[tid], ext_id_index[tid + 1], _mt3k_segments, max_num_2D_segment);
    }
    _timer->stopTimer();
    _timer->recordSplit("Generating Pool Access Table");

    grouptiling.initialize(get_buffer_bytes(), _geometry->getNumEnergyGroups(), is_padded);
  }

  long MOC2DLSSolverCP::get_buffer_bytes()
  {
    long buffer_bytes = 0;
    auto _num_groups = _geometry->getNumEnergyGroups();
    if (is_padded)
    {
      moccp::Sweep2dLinear<true, track_flat, segment_2D_linear> oneloopOverTrack2Ds(_num_groups, _num_groups, _num_polar, _fluxes_per_track, max_num_2D_segment, weights, inv_sin_thetas, cos_phis, sin_phis, _scalar_flux, _scalar_flux_xyz, _sigma_t.data(), _reduced_sources, _reduced_sources_xyz, _boundary_flux, _FSR_locks, track_2ds.data(), _mt3k_segments);
      buffer_bytes = oneloopOverTrack2Ds.buffer_bytes();
    }
    else
    {
      moccp::Sweep2dLinear<false, track_flat, segment_2D_linear> oneloopOverTrack2Ds(_num_groups, _num_groups, _num_polar, _fluxes_per_track, max_num_2D_segment, weights, inv_sin_thetas, cos_phis, sin_phis, _scalar_flux, _scalar_flux_xyz, _sigma_t.data(), _reduced_sources, _reduced_sources_xyz, _boundary_flux, _FSR_locks, track_2ds.data(), _mt3k_segments);
      buffer_bytes = oneloopOverTrack2Ds.buffer_bytes();
    }
    return buffer_bytes;
  }

  template<bool is_padded>
  void MOC2DLSSolverCP::loopOverTrack2Ds()
  {
    const int num_2D_tracks = _track_generator->getNum2DTracks();

#pragma omp parallel
    {
      int tid = omp_get_thread_num();
      for (unsigned t = 0; t < grouptiling.tile_count(); ++t)
      {
        unsigned offset = grouptiling.tile_offset(t);
        moccp::Sweep2dLinear<is_padded, track_flat, segment_2D_linear> oneloopOverTrack2Ds(grouptiling.tile_size(t), _num_groups, _num_polar, _fluxes_per_track, max_num_2D_segment, weights, inv_sin_thetas, cos_phis, sin_phis, _scalar_flux + offset, _scalar_flux_xyz + offset, _sigma_t.data() + offset, _reduced_sources + offset, _reduced_sources_xyz + offset, _boundary_flux + offset, _FSR_locks, track_2ds.data(), _mt3k_segments);

        /* Loop over flattened 2D tracks */
        for (int ext_id = ext_id_index[tid]; ext_id < ext_id_index[tid + 1]; ext_id++)
          oneloopOverTrack2Ds.compute(ext_id);
      }
    }

#ifndef ONLYVACUUMBC
    handle_reflective_periodic_bc();
#endif
  }

  /**
   * @brief This method performs one transport sweep of all azimuthal angles,
   *        Tracks, Track segments, polar angles and energy groups.
   * @details The method integrates the flux along each Track and updates the
   *          boundary fluxes for the corresponding output Track, while updating
   *          the scalar flux in each flat source region.
   */

  void MOC2DLSSolverCP::transportSweep()
  {
    openmoc::log_printf(openmoc::DEBUG, "Transport sweep with %d OpenMP threads",
                        _num_threads);

    if (!is_initialized)
    {
      initialize();
      is_initialized = true;
    }

    if (_cmfd != NULL && _cmfd->isFluxUpdateOn())
      _cmfd->zeroCurrents();

    /* Initialize flux in each FSR to zero */
    flattenFSRFluxes(0.0);

#ifndef ONLYVACUUMBC
    /* Copy starting flux to current flux */
    copyBoundaryFluxes();
#endif

    /* Tally the starting fluxes to boundaries */
    if (_cmfd != NULL)
      if (_cmfd->isSigmaTRebalanceOn())
        tallyStartingCurrents();

    /* Zero boundary leakage tally */
    if (_boundary_leakage != NULL)
      memset(_boundary_leakage, 0, _tot_num_tracks * sizeof(float));

    /* Tracks are traversed and the MOC equations from this MOC2DLSSolver are applied
       to all Tracks and corresponding segments */
    assert(!_OTF_transport);
    _timer->startTimer();
#ifdef PAPI_PROFILE
    // Start PAPI counters
#endif
    if (is_padded)
      loopOverTrack2Ds<true>();
    else
      loopOverTrack2Ds<false>();

#ifdef PAPI_PROFILE
    // Stop PAPI counters
#endif
    /* Record sweep time */
    _timer->stopTimer();
    _timer->recordSplit("Transport Sweep");

#ifdef MPIx
    /* Transfer all interface fluxes after the transport sweep */
    if (_track_generator->getGeometry()->isDomainDecomposed())
      transferAllInterfaceFluxes();
#endif

#ifdef ONLYVACUUMBC
    resetBoundaryFluxes();
#endif
  }
  
  long MOC2DLSSolverCP::getCapacityBytes()
  {
    long result = MOC2DLSSolver<segment_2D_linear, track_flat>::getCapacityBytes();
    long buffer_bytes = get_buffer_bytes();
    result += buffer_bytes * _num_threads;
    return result;
  }

  MOC2DLSSolverCP::~MOC2DLSSolverCP()
  {
    long buffer_bytes = get_buffer_bytes();

    openmoc::log_printf(openmoc::HEADER, "CACHE POOL REPORT");
    openmoc::log_printf(openmoc::RESULT, "Per-thread cache pool blocks: %d", max_num_2D_segment);
    openmoc::log_printf(openmoc::RESULT, "Per-thread cache pool capacity: %.4f MB", buffer_bytes / 1.0e6);
    FP_PRECISION tot_time = _timer->getSplit("Generating Pool Access Table");
    std::string msg_string = "  Generating Pool Access Table time";
    msg_string.resize(53, '.');
    openmoc::log_printf(openmoc::RESULT, "%s%1.4E sec", msg_string.c_str(), tot_time);
  }
}
