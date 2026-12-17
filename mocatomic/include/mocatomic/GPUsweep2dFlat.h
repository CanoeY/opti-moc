#ifndef MOCATOMIC_GPUSWEEP2DFLAT_H
#define MOCATOMIC_GPUSWEEP2DFLAT_H

#include <vector>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <omp.h>
#include <variant>
#include <type_traits>
#include <xtensor/xadapt.hpp>
#include <cuda_runtime.h>
#include <device_launch_parameters.h>
#include <customize/customized_container.h>
#include "trackinfo.h"
#include "helper_cuda.h"

#include <thrust/device_vector.h>
#include <thrust/host_vector.h>

namespace mocatomic
{
  using namespace customized;
  // ===================== GPUSweep2dFlat: 资源构造器 =====================
  template <typename track_flat, typename segment_2D>
  class GPUSweep2dFlat
  {
  public:
    FP_PRECISION *scalar_flux = nullptr;
    FP_PRECISION *sigma_t = nullptr;
    FP_PRECISION *reduced_sources = nullptr;
    float *boundary_flux = nullptr;
    track_flat *track_2ds = nullptr;
    DeviceMatrix<FP_PRECISION> weights;
    DeviceMatrix<FP_PRECISION> inv_sin_thetas;
    DeviceVecVec<segment_2D> _segments;
    // int *FSR_locks;

    int _num_groups = 0;
    int _num_polar = 0;
    int _num_tracks = 0;
    int _fluxes_per_track = 0; // (num_tracks, 2, fluxes_per_track)

    GPUSweep2dFlat(int num_FSRs, int num_tracks, int num_groups, int num_polar, int fluxes_per_track,
                   const xt::xtensor<FP_PRECISION, 2> &weights_host,
                   const xt::xtensor<FP_PRECISION, 2> &inv_sin_thetas_host,
                   FP_PRECISION *scalar_flux_host,
                   FP_PRECISION *sigma_t_host,
                   FP_PRECISION *reduced_sources_host,
                   float *boundary_flux_host,
                   track_flat *track_2ds_host,
                   const std::vector<std::vector<segment_2D>> &host_segments)
        : _num_groups(num_groups), _num_polar(num_polar), _num_tracks(num_tracks), _fluxes_per_track(fluxes_per_track), _segments(host_segments),weights(weights_host), inv_sin_thetas(inv_sin_thetas_host)
    {
      auto allocate_and_copy = [](auto **device_ptr, auto *host_ptr, size_t count)
      {
        cudaMalloc(device_ptr, count * sizeof(**device_ptr));
        cudaMemcpy(*device_ptr, host_ptr, count * sizeof(**device_ptr), cudaMemcpyHostToDevice);
        getLastCudaError("GPUSweep2dFlat: allocate_and_copy");
      };
      allocate_and_copy(&scalar_flux, scalar_flux_host, num_FSRs * num_groups);
      // printf("GPUSweep2dFlat:: scalar_flux %p : \n", scalar_flux);
      allocate_and_copy(&sigma_t, sigma_t_host, num_FSRs * num_groups);
      // printf("GPUSweep2dFlat:: sigma_t %p : \n", sigma_t);
      allocate_and_copy(&reduced_sources, reduced_sources_host, num_FSRs * num_groups);
      // printf("GPUSweep2dFlat:: reduced_sources %p : \n", reduced_sources);
      allocate_and_copy(&boundary_flux, boundary_flux_host, num_tracks * 2 * fluxes_per_track);
      // printf("GPUSweep2dFlat:: boundary_flux %p : \n", boundary_flux);
      allocate_and_copy(&track_2ds, track_2ds_host, num_tracks);
      // printf("GPUSweep2dFlat:: track_2ds %p : \n", track_2ds);

      // cudaMalloc(&FSR_locks, num_FSRs * sizeof(int));
      // cudaMemset(FSR_locks, 0, num_FSRs * sizeof(int));
    }

    // __device__ void blockLock(int fsr_id)
    // {
    //   // only thread 0 in the block does the atomic CAS
    //   if (threadIdx.x == 0)
    //   {
    //     // spin until we flip from 0→1
    //     while (atomicCAS(FSR_locks + fsr_id, 0, 1) != 0)
    //     { /* busy‑spin */
    //     }
    //   }
    //   // now that thread 0 has the lock, let the rest of the block in
    //   __syncthreads();
    // }

    // __device__ void blockUnlock(int fsr_id)
    // {
    //   // make sure block writes are visible to other blocks
    //   __threadfence();
    //   __syncthreads(); // wait for all threads
    //   if (threadIdx.x == 0)
    //   {
    //     // drop the lock
    //     atomicExch(FSR_locks + fsr_id, 0);
    //   }
    //   __syncthreads(); // ensure everyone sees the unlock
    // }

    void free()
    {
      auto cudaFreeSafe = [](auto *&ptr)
      {
        cudaFree(ptr);
        ptr = nullptr;
        getLastCudaError("GPUSweep2dFlat: cudaFreeSafe");
      };

      cudaFreeSafe(scalar_flux);
      cudaFreeSafe(sigma_t);
      cudaFreeSafe(reduced_sources);
      cudaFreeSafe(boundary_flux);
      cudaFreeSafe(track_2ds);

      weights.free();
      inv_sin_thetas.free();
      _segments.free();
    }

   __device__ inline float &boundary_flux_at(int i, int j, int pe) const
    {
      return boundary_flux[i * 2 * _fluxes_per_track + j * _fluxes_per_track + pe];
    }

    __device__ inline FP_PRECISION &sigma_t_at(int i, int j) const
    {
      return sigma_t[i * _num_groups + j];
    }

    __device__ inline FP_PRECISION &reduced_source_at(int i, int j) const
    {
      return reduced_sources[i * _num_groups + j];
    }

    __device__ inline FP_PRECISION *ptr_scalar_flux(int i, int j)
    {
      return &scalar_flux[i * _num_groups + j];
    }

    __device__ void compute(int ext_id);
  };

} // namespace mocatomic

#include "GPUsweep2dFlat.cxx"

#endif // GEN_DATA_ACCESS_TABLE_H