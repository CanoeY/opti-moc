#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include "moc2dcpu/GPUMOC2DSolver_Atomic.h"

#include "mocatomic/GPUsweep2dFlat.h"

namespace moc2dcpu
{

  GPUMOC2DSolverAtomic::GPUMOC2DSolverAtomic(openmoc::TrackGenerator *track_generator, bool is_padded, GPUShedule shedule)
      : GPUMOC2DSolver<segment_2D, track_flat>(track_generator, is_padded), shedule(shedule)
  {
    std::string padded_str = is_padded ? "padded" : "unpadded";
    openmoc::log_printf(openmoc::HEADER, "[2D-MOC] Solver: FSR Assumption");
    openmoc::log_printf(openmoc::HEADER, "Sync: Atomic-GPU | Vec: %s | Sched: static", padded_str.c_str());

    if(is_padded)
      throw std::runtime_error("Padding is not allowed!");
  }

  void GPUMOC2DSolverAtomic::initialize()
  {
    MOC2DSolver<segment_2D, track_flat>::initialize();
    FP_PRECISION partition_efficiency, load_imbalance;
    ext_id_index = handle_partition(&partition_efficiency, &load_imbalance);
    cudaMalloc(&ext_id_index_device, ext_id_index.size() * sizeof(int));
    cudaMemcpy(ext_id_index_device, ext_id_index.data(), ext_id_index.size() * sizeof(int), cudaMemcpyHostToDevice);

    openmoc::log_printf(openmoc::HEADER, "PARTITION EFFICIENCY");
    openmoc::log_printf(openmoc::RESULT, "Partition Efficiency: %f", partition_efficiency);
    openmoc::log_printf(openmoc::RESULT, "Load Imbalance: %f", load_imbalance);
  }

  GPUMOC2DSolverAtomic::~GPUMOC2DSolverAtomic()
  {
    cudaFree(ext_id_index_device);
    ext_id_index_device = nullptr;
  }

  __global__ void computePersistentKernel(mocatomic::GPUSweep2dFlat<track_flat, segment_2D> oneloop, int *ext_id_index)
  {
    /* Loop over flattened 2D tracks */
    int tid = blockIdx.x;
    for (int ext_id = ext_id_index[tid]; ext_id < ext_id_index[tid + 1]; ext_id++)
      oneloop.compute(ext_id);
  }

  __global__ void computeKernel_polargroup(mocatomic::GPUSweep2dFlat<track_flat, segment_2D> oneloop)
  {
    int thread_id_in_grid = threadIdx.x + blockIdx.x * blockDim.x;
    int ext_id = thread_id_in_grid / (oneloop._num_groups * oneloop._num_polar / 2);
    if (ext_id < oneloop._num_tracks)
      oneloop.compute(ext_id);
  }

  void GPUMOC2DSolverAtomic::loopOverTrack2Ds()
  {
    const int num_2D_tracks = _track_generator->getNum2DTracks();

    mocatomic::GPUSweep2dFlat<track_flat, segment_2D> oneloopOverTrack2Ds(_num_FSRs, num_2D_tracks, _num_groups, _num_polar, _fluxes_per_track, weights, inv_sin_thetas, this->_scalar_flux, _sigma_t.data(), _reduced_sources, this->_boundary_flux, track_2ds.data(), _mt3k_segments);
    switch (shedule)
    {
    case KernelPolarGroupThread:
    {
      int numThreadsPerBlock = _num_groups * _num_polar / 2;
      int numBlocks = ext_id_index.back();
      computeKernel_polargroup<<<numBlocks, numThreadsPerBlock>>>(oneloopOverTrack2Ds);
      getLastCudaError("GPUMOC2DSolverAtomic: KernelPolarGroupThread");
      break;
    }
    case KernelMaxThreadsPerBlock:
    {
      const int paraDegree = ext_id_index.back() * _num_groups * _num_polar / 2;
      if(getDeviceCount() != 1)
        throw std::runtime_error("One and only one device is supported");
      int numThreadsPerBlock = getMaxThreadsPerBlock(0);
      int numBlocks = (paraDegree + numThreadsPerBlock - 1) / numThreadsPerBlock;
      computeKernel_polargroup<<<numBlocks, numThreadsPerBlock>>>(oneloopOverTrack2Ds);
      getLastCudaError("GPUMOC2DSolverAtomic: KernelMaxThreadsPerBlock");
      break;
    }
    case KernelPersistentShedule:
    {
      int numBlocks = ext_id_index.size() - 1;
      int numThreadsPerBlock = _num_groups * _num_polar / 2;
      computePersistentKernel<<<numBlocks, numThreadsPerBlock>>>(oneloopOverTrack2Ds, ext_id_index_device);
      getLastCudaError("GPUMOC2DSolverAtomic: KernelPersistentShedule");
      break;
    }
    }

    // 数据传输函数（如 cudaMemcpy）默认阻塞主机，直到传输完成
    // 隐式cudaDeviceSynchronize();
    cudaMemcpy(this->_boundary_flux, oneloopOverTrack2Ds.boundary_flux, num_2D_tracks * 2 * _fluxes_per_track * sizeof(float), cudaMemcpyDeviceToHost);
    getLastCudaError("GPUMOC2DSolverAtomic: _boundary_flux");
    cudaMemcpy(this->_scalar_flux, oneloopOverTrack2Ds.scalar_flux, _num_FSRs * _num_groups * sizeof(FP_PRECISION), cudaMemcpyDeviceToHost);
    getLastCudaError("GPUMOC2DSolverAtomic: _scalar_flux");

#ifndef ONLYVACUUMBC
    handle_reflective_periodic_bc();
#endif

    oneloopOverTrack2Ds.free();
  }

  /**
   * @brief This method performs one transport sweep of all azimuthal angles,
   *        Tracks, Track segments, polar angles and energy groups.
   * @details The method integrates the flux along each Track and updates the
   *          boundary fluxes for the corresponding output Track, while updating
   *          the scalar flux in each flat source region.
   */

  void GPUMOC2DSolverAtomic::transportSweep()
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

}
