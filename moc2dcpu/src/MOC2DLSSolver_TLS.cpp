#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <moctls/sweep2dLinear.h>
#include "moc2dcpu/MOC2DLSSolver_TLS.h"
#include "moc2dcpu/trackinfo.h"

namespace moc2dcpu
{

  MOC2DLSSolverTLS::MOC2DLSSolverTLS(openmoc::TrackGenerator *track_generator, bool is_padded)
      : MOC2DLSSolver<segment_2D_linear, track_flat>(track_generator, is_padded)
  {
    std::string padded_str = is_padded ? "padded" : "unpadded";
    openmoc::log_printf(openmoc::HEADER, "[2D-MOC] Solver: LSR Assumption");
    openmoc::log_printf(openmoc::HEADER, "Sync: TLS | Vec: %s | Sched: static", padded_str.c_str());
  }

  void MOC2DLSSolverTLS::initialize()
  {
    MOC2DLSSolver<segment_2D_linear, track_flat>::initialize();
    FP_PRECISION partition_efficiency, load_imbalance;
    ext_id_index = handle_partition(&partition_efficiency, &load_imbalance);
    openmoc::log_printf(openmoc::HEADER, "PARTITION EFFICIENCY");
    openmoc::log_printf(openmoc::RESULT, "Partition Efficiency: %f", partition_efficiency);
    openmoc::log_printf(openmoc::RESULT, "Load Imbalance: %f", load_imbalance);
  }

  void MOC2DLSSolverTLS::initializeFluxArrays()
  {
    MOC2DLSSolver<segment_2D_linear, track_flat>::initializeFluxArrays();
    sflux_tls.resize(_num_threads);
    sflux_xyz_tls.resize(_num_threads);

#pragma omp parallel
    {
      int tid = omp_get_thread_num();
      sflux_tls[tid] = (FP_PRECISION *)aligned_alloc(CacheLineByte, _num_FSRs * _num_groups * sizeof(FP_PRECISION));
      sflux_xyz_tls[tid] = (FP_PRECISION *)aligned_alloc(CacheLineByte, _num_FSRs * _num_groups * 3 * sizeof(FP_PRECISION));
    }
  }

  MOC2DLSSolverTLS::~MOC2DLSSolverTLS()
  {
    for (auto &i : sflux_tls)
      free(i);
    for (auto &i : sflux_xyz_tls)
      free(i);
  }

  void MOC2DLSSolverTLS::flattenFSRFluxes(FP_PRECISION value)
  {
    MOC2DLSSolver<segment_2D_linear, track_flat>::flattenFSRFluxes(value);

    #pragma omp parallel
    {
      int tid = omp_get_thread_num();
      FP_PRECISION *scalar_flux_tid = sflux_tls[tid];
      for (long r = 0; r < _num_FSRs * _num_groups; r++)
      {
        scalar_flux_tid[r] = value;
      }
      FP_PRECISION *scalar_flux_xyz_tid = sflux_xyz_tls[tid];
      for (long r = 0; r < _num_FSRs * _num_groups * 3; r++)
      {
        scalar_flux_xyz_tid[r] = value;
      }
    }
  }

  template<bool is_padded>
  void MOC2DLSSolverTLS::loopOverTrack2Ds()
  {
    const int num_2D_tracks = _track_generator->getNum2DTracks();
#pragma omp parallel
    {
      int tid = omp_get_thread_num();
      FP_PRECISION *scalar_flux_tid = sflux_tls[tid];
      FP_PRECISION *scalar_flux_xyz_tid = sflux_xyz_tls[tid];
      moctls::Sweep2dLinear<is_padded, track_flat, segment_2D_linear> oneloopOverTrack2Ds(_num_groups, _num_polar, _fluxes_per_track, weights, inv_sin_thetas, cos_phis, sin_phis, scalar_flux_tid, scalar_flux_xyz_tid, _sigma_t.data(), _reduced_sources, _reduced_sources_xyz, _boundary_flux, track_2ds.data(), _mt3k_segments);

      /* Loop over flattened 2D tracks */
      for (int ext_id = ext_id_index[tid]; ext_id < ext_id_index[tid + 1]; ext_id++)
        oneloopOverTrack2Ds.compute(ext_id);
    }

    for (unsigned t = 0; t < _num_threads; ++t)
    {
      const long scalesize = _num_FSRs * _num_groups;
      FP_PRECISION *scalar_flux_tid = sflux_tls[t];
#pragma omp parallel for schedule(static)
      for (unsigned n = 0; n < scalesize; ++n)
        _scalar_flux[n] += scalar_flux_tid[n];
      const long scalesize_xyz = _num_FSRs * _num_groups * 3;
      FP_PRECISION *scalar_flux_xyz_tid = sflux_xyz_tls[t];
#pragma omp parallel for schedule(static)
      for (unsigned n = 0; n < scalesize_xyz; ++n)
        _scalar_flux_xyz[n] += scalar_flux_xyz_tid[n];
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

  void MOC2DLSSolverTLS::transportSweep()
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
    // start PAPI profiling
#endif
    if (is_padded)
      loopOverTrack2Ds<true>();
    else
      loopOverTrack2Ds<false>();
#ifdef PAPI_PROFILE
    // stop PAPI profiling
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

  long MOC2DLSSolverTLS::getCapacityBytes()
  {
    long result = MOC2DLSSolver<segment_2D_linear, track_flat>::getCapacityBytes();
    // Max scalar flux storage for TLS per domain
    {
      long size = _num_FSRs * _num_groups;
#ifdef MPIx
      if (_geometry->isDomainDecomposed())
        MPI_Allreduce(MPI_IN_PLACE, &size, 1, MPI_LONG, MPI_MAX,
                      _geometry->getMPICart());
#endif

      result += _num_threads * size * sizeof(FP_PRECISION);
    }
    // Max linear scalar flux storage for TLS per domain
    {
      long size = _num_FSRs * _num_groups * 3;
#ifdef MPIx
      if (_geometry->isDomainDecomposed())
        MPI_Allreduce(MPI_IN_PLACE, &size, 1, MPI_LONG, MPI_MAX,
                      _geometry->getMPICart());
#endif
      result += _num_threads * size * sizeof(FP_PRECISION);
    }

    return result;
  }
}
