#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <mocrtba/sweep2dLinear.h>
#include <mocrtba/genrtbatable.h>
#include "moc2dcpu/MOC2DLSSolver_RTBA.h"

namespace moc2dcpu
{

  MOC2DLSSolverRTBA::MOC2DLSSolverRTBA(openmoc::TrackGenerator *track_generator, bool is_padded)
      : MOC2DLSSolver<segment_2D_linear, track_flat>(track_generator, is_padded)
  {
    std::string padded_str = is_padded ? "padded" : "unpadded";
    openmoc::log_printf(openmoc::HEADER, "[2D-MOC] Solver: LSR Assumption");
    openmoc::log_printf(openmoc::HEADER, "Sync: RTBA | Vec: %s | Sched: static", padded_str.c_str());

  }

  void MOC2DLSSolverRTBA::initialize()
  {
    MOC2DLSSolver<segment_2D_linear, track_flat>::initialize();
    FP_PRECISION partition_efficiency, load_imbalance;
    ext_id_index = handle_partition(&partition_efficiency, &load_imbalance);
    openmoc::log_printf(openmoc::HEADER, "PARTITION EFFICIENCY");
    openmoc::log_printf(openmoc::RESULT, "Partition Efficiency: %f", partition_efficiency);
    openmoc::log_printf(openmoc::RESULT, "Load Imbalance: %f", load_imbalance);

    _timer->startTimer();
    this->trace_indices.resize(_num_threads);
#pragma omp parallel
    {
      int tid = omp_get_thread_num();
      trace_indices[tid] = mocrtba::genDataAccessTable(ext_id_index[tid], ext_id_index[tid + 1], _mt3k_segments, track_2ds);
    }
    _timer->stopTimer();
    _timer->recordSplit("Generating Pool Access Table");
  }

  template<bool is_padded>
  void MOC2DLSSolverRTBA::loopOverTrack2Ds()
  {
    const int num_2D_tracks = _track_generator->getNum2DTracks();
      
#pragma omp parallel
    {
      int tid = omp_get_thread_num();
      mocrtba::Sweep2dLinear<is_padded, track_flat, segment_2D_linear> oneloopOverTrack2Ds(_num_groups, _num_polar, _fluxes_per_track, _num_FSRs, weights, inv_sin_thetas, cos_phis, sin_phis, _scalar_flux, _scalar_flux_xyz, _sigma_t.data(), _reduced_sources, _reduced_sources_xyz, _boundary_flux, _FSR_locks, track_2ds.data(), _mt3k_segments, trace_indices.at(tid));

      if (tid == 0)
        buffer_bytes = oneloopOverTrack2Ds.buffer_bytes();

      /* Loop over flattened 2D tracks */
      for (int ext_id = ext_id_index[tid]; ext_id < ext_id_index[tid + 1]; ext_id++)
        oneloopOverTrack2Ds.compute(ext_id);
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

  void MOC2DLSSolverRTBA::transportSweep()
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

  long MOC2DLSSolverRTBA::getCapacityBytes()
  {
    long result = MOC2DLSSolver<segment_2D_linear, track_flat>::getCapacityBytes();
    // Buffer size
    {
      result += buffer_bytes * _num_threads;
    }
    // Trace indexes size
    {
      long bytes = 0;
      for (auto &trace_indices_tid : trace_indices)
        for (auto &it : trace_indices_tid)
          bytes += it.size() * sizeof(unsigned);

      result += bytes;
    }

    return result;
  }
}
