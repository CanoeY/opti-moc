#ifndef MOCCP_GPUSWEEP2DFLAT_H
#define MOCCP_GPUSWEEP2DFLAT_H

#include <vector>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <omp.h>
#include <variant>
#include <type_traits>
#include <xtensor/xadapt.hpp>
#include <moccp/gencptable.h>
#include <cuda_runtime.h>
#include <device_launch_parameters.h>
#include <thrust/device_vector.h>
#include <thrust/host_vector.h>

#include "GPUbuffer.h"
#include "trackinfo.h"
#include "helper_cuda.h"
#include "customize/customized_container.h"

namespace moccp
{
  using namespace customized;
  template <typename track_flat, typename segment_2D>
  class GPUSweep2dFlat
  {
  public:
    using BufferBlock = moccp::GPUBufferBlockFlat<true>;

    FP_PRECISION *scalar_flux = nullptr;
    FP_PRECISION *sigma_t = nullptr;
    FP_PRECISION *reduced_sources = nullptr;
    float *boundary_flux = nullptr;
    track_flat *track_2ds = nullptr;
    DeviceMatrix<FP_PRECISION> weights;
    DeviceMatrix<FP_PRECISION> inv_sin_thetas;
    DeviceVecVec<segment_2D> _segments;
    GPUBufferBlockVector<BufferBlock> buffer_vector;

    int _num_groups = 0;
    int group_stride = 0;
    int _num_polar = 0;
    int _fluxes_per_track = 0; // (num_tracks, 2, fluxes_per_track)

    GPUSweep2dFlat(int num_FSRs, int num_tracks, int num_groups, int group_stride, int num_polar, int fluxes_per_track, int max_num_2D_segment,
                   const xt::xtensor<FP_PRECISION, 2> &weights_host,
                   const xt::xtensor<FP_PRECISION, 2> &inv_sin_thetas_host,
                   FP_PRECISION *scalar_flux_host,
                   FP_PRECISION *sigma_t_host,
                   FP_PRECISION *reduced_sources_host,
                   float *boundary_flux_host,
                   track_flat *track_2ds_host,
                   const std::vector<std::vector<segment_2D>> &host_segments)
        : _num_groups(num_groups), group_stride(group_stride), _num_polar(num_polar), _fluxes_per_track(fluxes_per_track), _segments(host_segments), weights(weights_host), inv_sin_thetas(inv_sin_thetas_host), buffer_vector{BufferBlock(num_groups), max_num_2D_segment}
    {
      auto allocate_and_copy = [](auto **device_ptr, auto *host_ptr, size_t count)
      {
        cudaMalloc(device_ptr, count * sizeof(**device_ptr));
        cudaMemcpy(*device_ptr, host_ptr, count * sizeof(**device_ptr), cudaMemcpyHostToDevice);
        getLastCudaError("GPUSweep2dFlat: allocate_and_copy");
      };
      allocate_and_copy(&scalar_flux, scalar_flux_host, num_FSRs * num_groups);
      allocate_and_copy(&sigma_t, sigma_t_host, num_FSRs * num_groups);
      allocate_and_copy(&reduced_sources, reduced_sources_host, num_FSRs * num_groups);
      allocate_and_copy(&boundary_flux, boundary_flux_host, num_tracks * 2 * fluxes_per_track);
      allocate_and_copy(&track_2ds, track_2ds_host, num_tracks);
    }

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
      buffer_vector.free();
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

    __host__ long buffer_bytes() const { return buffer_vector.bytes(); }
  };
}

#include "GPUsweep2dFlat.cxx"

#endif // GEN_DATA_ACCESS_TABLE_H