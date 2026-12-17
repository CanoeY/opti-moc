#ifndef MOCCP_GPUBUFFER_BLOCK_H
#define MOCCP_GPUBUFFER_BLOCK_H

#include <cuda_runtime.h>
#include <device_launch_parameters.h>

#include "helper_cuda.h"

namespace moccp
{
  // is2D: 2D or 3D
  template <bool is2D>
  struct GPUBufferBlockFlat
  {
    __host__ GPUBufferBlockFlat(unsigned num_group) : num_group(num_group) {}

    __device__ unsigned double_count() const
    {
      return (num_group * 3);
    }

    __device__ inline __attribute__((always_inline)) void address(FP_PRECISION *ptr, const FP_PRECISION **sigmaT, const FP_PRECISION **source, FP_PRECISION **flux)
    {
      *sigmaT = ptr;
      ptr += num_group;
      *source = ptr;
      ptr += num_group;
      *flux = ptr;
      ptr += num_group;
    }

    __device__ inline __attribute__((always_inline)) void load_data(FP_PRECISION *ptr, FP_PRECISION *sigmaT, FP_PRECISION *source)
    {
      FP_PRECISION *bsigmaT, *bsource;
      FP_PRECISION *bflux;
      address(ptr, (const FP_PRECISION **)(&bsigmaT), (const FP_PRECISION **)(&bsource), &bflux);

      memcpyInBlock(bsigmaT, sigmaT, (num_group) * sizeof(FP_PRECISION));
      memcpyInBlock(bsource, source, num_group * sizeof(FP_PRECISION));
      memsetInBlock(bflux, 0, num_group * sizeof(FP_PRECISION));
    }

    __device__ inline __attribute__((always_inline)) void atomic_store_data(unsigned g, FP_PRECISION *__restrict__ ptr, FP_PRECISION *__restrict__ flux)
    {
      FP_PRECISION *bflux;
      ptr += num_group;
      ptr += num_group;
      bflux = ptr;

      atomicAdd(flux + g, bflux[g]);
    }
    unsigned num_group;
  };

  template <bool is2D>
  struct GPUBufferBlockLinear
  {
    GPUBufferBlockLinear(unsigned num_group) : num_group(num_group) {}

    unsigned double_count() const
    {
      unsigned fine_block_size;
      if (!is2D)
      {
        fine_block_size = (num_group * 9);
      }
      else
      {
        fine_block_size = (num_group * 7);
      }
      return fine_block_size;
    }

    inline __attribute__((always_inline)) void address(FP_PRECISION *ptr, const FP_PRECISION **sigmaT, const FP_PRECISION **source, FP_PRECISION **flux, const FP_PRECISION **source_x, const FP_PRECISION **source_y, FP_PRECISION **flux_x, FP_PRECISION **flux_y)
    {
      static_assert(is2D, "is2D must be true");
      *sigmaT = ptr;
      ptr += num_group;
      *source = ptr;
      ptr += num_group;
      *flux = ptr;
      ptr += num_group;

      *source_x = ptr;
      ptr += num_group;
      *source_y = ptr;
      ptr += num_group;
      *flux_x = ptr;
      ptr += num_group;
      *flux_y = ptr;
    }

    inline __attribute__((always_inline)) void address(FP_PRECISION *ptr, const FP_PRECISION **sigmaT, const FP_PRECISION **source, FP_PRECISION **flux, const FP_PRECISION **source_x, const FP_PRECISION **source_y, const FP_PRECISION **source_z, FP_PRECISION **flux_x, FP_PRECISION **flux_y, FP_PRECISION **flux_z)
    {
      assert(!is2D);
      *sigmaT = ptr;
      ptr += num_group;
      *source = ptr;
      ptr += num_group;
      *flux = ptr;
      ptr += num_group;

      *source_x = ptr;
      ptr += num_group;
      *source_y = ptr;
      ptr += num_group;
      *source_z = ptr;
      ptr += num_group;

      *flux_x = ptr;
      ptr += num_group;
      *flux_y = ptr;
      ptr += num_group;
      *flux_z = ptr;
    }

    inline __attribute__((always_inline)) void load_data(FP_PRECISION *ptr, FP_PRECISION *sigmaT, FP_PRECISION *source, FP_PRECISION *source_xyz, unsigned group_stride)
    {
      constexpr int numxyz = is2D ? 2 : 3;
      FP_PRECISION *bsigmaT, *bsource, *bsource_x, *bsource_y, *bsource_z;
      FP_PRECISION *bflux, *bflux_x, *bflux_y, *bflux_z;
      if constexpr (is2D)
        address(ptr, (const FP_PRECISION **)(&bsigmaT), (const FP_PRECISION **)(&bsource), &bflux, (const FP_PRECISION **)(&bsource_x), (const FP_PRECISION **)(&bsource_y), &bflux_x, &bflux_y);
      else
        address(ptr, (const FP_PRECISION **)(&bsigmaT), (const FP_PRECISION **)(&bsource), &bflux, (const FP_PRECISION **)(&bsource_x), (const FP_PRECISION **)(&bsource_y), (const FP_PRECISION **)(&bsource_z), &bflux_x, &bflux_y, &bflux_z);

      memcpy(bsigmaT, sigmaT, (num_group) * sizeof(FP_PRECISION));
      memcpy(bsource, source, num_group * sizeof(FP_PRECISION));
      memcpy(bsource_x, source_xyz, num_group * sizeof(FP_PRECISION));
      memcpy(bsource_y, source_xyz + group_stride, num_group * sizeof(FP_PRECISION));
      if (!is2D)
        memcpy(bsource_z, source_xyz + 2 * group_stride, num_group * sizeof(FP_PRECISION));
      memset(bflux, 0, num_group * sizeof(FP_PRECISION));
      memset(bflux_x, 0, num_group * numxyz * sizeof(FP_PRECISION));
    }
    inline __attribute__((always_inline)) void load_data(FP_PRECISION *ptr, FP_PRECISION *sigmaT, FP_PRECISION *source, FP_PRECISION *source_xyz);

    inline __attribute__((always_inline)) void store_data(FP_PRECISION *__restrict__ ptr, FP_PRECISION *__restrict__ flux, FP_PRECISION *__restrict__ flux_xyz, unsigned group_stride)
    {
      FP_PRECISION *bflux, *bflux_xyz;
      ptr += num_group;
      ptr += num_group;
      bflux = ptr;
      ptr += num_group;
      ptr += num_group * (is2D ? 2 : 3);
      bflux_xyz = ptr;

#pragma omp simd
      for (unsigned g = 0; g < num_group; ++g)
      {
        flux[g] += bflux[g];
        flux_xyz[g] += bflux_xyz[g];
        flux_xyz[g + group_stride] += bflux_xyz[g + num_group];
        if (!is2D)
          flux_xyz[g + 2 * group_stride] += bflux_xyz[g + 2 * num_group];
      }
    }
    inline __attribute__((always_inline)) void store_data(FP_PRECISION *__restrict__ ptr, FP_PRECISION *__restrict__ flux, FP_PRECISION *__restrict__ flux_xyz);

    unsigned num_group;
  };
  template <>
  inline __attribute__((always_inline)) void GPUBufferBlockLinear<false>::load_data(FP_PRECISION *ptr, FP_PRECISION *sigmaT, FP_PRECISION *source, FP_PRECISION *source_xyz)
  {
    load_data(ptr, sigmaT, source, source_xyz, num_group);
  }

  template <>
  inline __attribute__((always_inline)) void GPUBufferBlockLinear<false>::store_data(FP_PRECISION *__restrict__ ptr, FP_PRECISION *__restrict__ flux, FP_PRECISION *__restrict__ flux_xyz)
  {
    store_data(ptr, flux, flux_xyz, num_group);
  }
}

#endif // MOCCP_BUFFER_H
