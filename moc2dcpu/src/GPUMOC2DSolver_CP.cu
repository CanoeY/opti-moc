#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <moccp/gencptable.h>
#include "moc2dcpu/GPUMOC2DSolver_CP.h"

#include "moccp/GPUsweep2dFlat.h"

namespace moc2dcpu
{

  GPUMOC2DSolverCP::GPUMOC2DSolverCP(openmoc::TrackGenerator *track_generator, bool is_padded)
      : GPUMOC2DSolver<segment_2D, track_flat>(track_generator, is_padded)
  {
    std::string padded_str = is_padded ? "padded" : "unpadded";
    openmoc::log_printf(openmoc::HEADER, "[2D-MOC] Solver: FSR Assumption");
    openmoc::log_printf(openmoc::HEADER, "Sync: CP | Vec: %s | Sched: static", padded_str.c_str());
    if(is_padded)
      throw std::runtime_error("Padding is not allowed!"); 
  }

  void GPUMOC2DSolverCP::initialize()
  {
    MOC2DSolver<segment_2D, track_flat>::initialize();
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

  long GPUMOC2DSolverCP::get_buffer_bytes()
  {
    long buffer_bytes = 0;
    auto _num_groups = _geometry->getNumEnergyGroups();
    const int num_2D_tracks = _track_generator->getNum2DTracks();

    moccp::GPUSweep2dFlat<track_flat, segment_2D> oneloopOverTrack2Ds(_num_FSRs, num_2D_tracks, _num_groups, _num_groups, _num_polar, _fluxes_per_track, max_num_2D_segment, weights, inv_sin_thetas, _scalar_flux, _sigma_t.data(), _reduced_sources, _boundary_flux, track_2ds.data(), _mt3k_segments);
    buffer_bytes = oneloopOverTrack2Ds.buffer_bytes();

    oneloopOverTrack2Ds.free();
    return buffer_bytes;
  }

  __global__ void computeOnDevice(moccp::GPUSweep2dFlat<track_flat, segment_2D> oneloop)
  {
    // int i = blockDim.x * blockIdx.x + threadIdx.x;
    int ext_id = blockIdx.x;
    oneloop.compute(ext_id);
  }

  void GPUMOC2DSolverCP::loopOverTrack2Ds()
  {
    const int num_2D_tracks = _track_generator->getNum2DTracks();
    for (unsigned t = 0; t < grouptiling.tile_count(); ++t)
    {
      const unsigned offset = grouptiling.tile_offset(t);

      moccp::GPUSweep2dFlat<track_flat, segment_2D> oneloopOverTrack2Ds(_num_FSRs, num_2D_tracks, grouptiling.tile_size(t), _num_groups, _num_polar, _fluxes_per_track, max_num_2D_segment, weights, inv_sin_thetas, _scalar_flux + offset, _sigma_t.data() + offset, _reduced_sources + offset, _boundary_flux + offset, track_2ds.data(), _mt3k_segments);

      /* Loop over flattened 2D tracks */
      int numThreadsPerBlock = _num_groups * _num_polar / 2;
      int numBlocks = ext_id_index.back();
      computeOnDevice<<<numBlocks, numThreadsPerBlock>>>(oneloopOverTrack2Ds);

      cudaMemcpy(this->_boundary_flux, oneloopOverTrack2Ds.boundary_flux, num_2D_tracks * 2 * _fluxes_per_track * sizeof(float), cudaMemcpyDeviceToHost);
      getLastCudaError("GPUMOC2DSolverAtomic: _boundary_flux");
      cudaMemcpy(this->_scalar_flux, oneloopOverTrack2Ds.scalar_flux, _num_FSRs * _num_groups * sizeof(FP_PRECISION), cudaMemcpyDeviceToHost);
      getLastCudaError("GPUMOC2DSolverAtomic: _scalar_flux");

      oneloopOverTrack2Ds.free();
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

  void GPUMOC2DSolverCP::transportSweep()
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

    /* Tracks are traversed and the MOC equations from this MOC2DSolver are applied
       to all Tracks and corresponding segments */
    assert(!_OTF_transport);
    _timer->startTimer();
#ifdef PAPI_PROFILE
    // Start PAPI counters
#endif
    loopOverTrack2Ds();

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

  long GPUMOC2DSolverCP::getCapacityBytes()
  {
    long result = MOC2DSolver<segment_2D, track_flat>::getCapacityBytes();
    auto buffer_bytes = get_buffer_bytes();
    result += buffer_bytes * _num_threads;
    return result;
  }

  GPUMOC2DSolverCP::~GPUMOC2DSolverCP()
  {
    auto buffer_bytes = get_buffer_bytes();
    openmoc::log_printf(openmoc::HEADER, "CACHE POOL REPORT");
    openmoc::log_printf(openmoc::RESULT, "Per-thread cache pool blocks: %d", max_num_2D_segment);
    openmoc::log_printf(openmoc::RESULT, "Per-thread cache pool capacity: %.4f MB", buffer_bytes / 1.0e6);
    FP_PRECISION tot_time = _timer->getSplit("Generating Pool Access Table");
    std::string msg_string = "  Generating Pool Access Table time";
    msg_string.resize(53, '.');
    openmoc::log_printf(openmoc::RESULT, "%s%1.4E sec", msg_string.c_str(), tot_time);
  }
}
