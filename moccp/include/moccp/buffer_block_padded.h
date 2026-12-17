#ifndef MOCCP_BUFFER_BLOCK_PADDED_H
#define MOCCP_BUFFER_BLOCK_PADDED_H

namespace moccp
{
  // is2D: 2D or 3D
  template <bool is2D>
  struct BufferBlockFlat_Padded
  {
    BufferBlockFlat_Padded(unsigned num_group)
    {
      constexpr unsigned padding = VPUByte / sizeof(FP_PRECISION);
      num_group_padded = ((num_group + padding - 1) / padding) * padding;
    }

    unsigned double_count() const
    {
      return num_group_padded * 3;
    }

    inline __attribute__((always_inline)) void address(FP_PRECISION *ptr, const FP_PRECISION **sigmaT, const FP_PRECISION **source, FP_PRECISION **flux)
    {
      *sigmaT = ptr;
      ptr += num_group_padded;
      *source = ptr;
      ptr += num_group_padded;
      *flux = ptr;
      ptr += num_group_padded;
    }

    inline __attribute__((always_inline)) void load_data(FP_PRECISION *ptr, FP_PRECISION *sigmaT, FP_PRECISION *source, int num_group)
    {
      FP_PRECISION *bsigmaT, *bsource;
      FP_PRECISION *bflux;
      address(ptr, (const FP_PRECISION **)(&bsigmaT), (const FP_PRECISION **)(&bsource), &bflux);

      memcpy(bsigmaT, sigmaT, (num_group) * sizeof(FP_PRECISION));
      memcpy(bsource, source, num_group * sizeof(FP_PRECISION));
      memset(bflux, 0, num_group * sizeof(FP_PRECISION));
    }

    inline __attribute__((always_inline)) void store_data(FP_PRECISION *__restrict__ ptr, FP_PRECISION *__restrict__ flux, int num_group)
    {
      FP_PRECISION *bflux;
      ptr += num_group_padded;
      ptr += num_group_padded;
      bflux = ptr;

#pragma omp simd
      for (unsigned g = 0; g < num_group; ++g)
        flux[g] += bflux[g];
    }
    unsigned num_group_padded;
  };

  template <bool is2D>
  struct BufferBlockLinear_Padded
  {
    BufferBlockLinear_Padded(unsigned num_group)
    {
      constexpr unsigned padding = VPUByte / sizeof(FP_PRECISION);
      num_group_padded = ((num_group + padding - 1) / padding) * padding;
    }

    unsigned double_count() const
    {
      unsigned fine_block_size;
      if (!is2D)
      {
        fine_block_size = (num_group_padded * 9);
      }
      else
      {
        fine_block_size = (num_group_padded * 7);
      }
      return fine_block_size;
    }

    inline __attribute__((always_inline)) void address(FP_PRECISION *ptr, const FP_PRECISION **sigmaT, const FP_PRECISION **source, FP_PRECISION **flux, const FP_PRECISION **source_x, const FP_PRECISION **source_y, FP_PRECISION **flux_x, FP_PRECISION **flux_y)
    {
      assert(is2D);
      *sigmaT = ptr;
      ptr += num_group_padded;
      *source = ptr;
      ptr += num_group_padded;
      *flux = ptr;
      ptr += num_group_padded;

      *source_x = ptr;
      ptr += num_group_padded;
      *source_y = ptr;
      ptr += num_group_padded;

      *flux_x = ptr;
      ptr += num_group_padded;
      *flux_y = ptr;
    }

    inline __attribute__((always_inline)) void address(FP_PRECISION *ptr, const FP_PRECISION **sigmaT, const FP_PRECISION **source, FP_PRECISION **flux, const FP_PRECISION **source_x, const FP_PRECISION **source_y, const FP_PRECISION **source_z, FP_PRECISION **flux_x, FP_PRECISION **flux_y, FP_PRECISION **flux_z)
    {
      assert(!is2D);
      *sigmaT = ptr;
      ptr += num_group_padded;
      *source = ptr;
      ptr += num_group_padded;
      *flux = ptr;
      ptr += num_group_padded;

      *source_x = ptr;
      ptr += num_group_padded;
      *source_y = ptr;
      ptr += num_group_padded;
      *source_z = ptr;
      ptr += num_group_padded;

      *flux_x = ptr;
      ptr += num_group_padded;
      *flux_y = ptr;
      ptr += num_group_padded;
      *flux_z = ptr;
    }

    inline __attribute__((always_inline)) void load_data(FP_PRECISION *ptr, FP_PRECISION *sigmaT, FP_PRECISION *source, FP_PRECISION *source_xyz, int num_group, unsigned group_stride)
    {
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

      memset(bflux, 0, num_group_padded * sizeof(FP_PRECISION));
      constexpr int numxyz = is2D ? 2 : 3;
      memset(bflux_x, 0, num_group_padded * numxyz * sizeof(FP_PRECISION));
    }
    inline __attribute__((always_inline)) void load_data(FP_PRECISION *ptr, FP_PRECISION *sigmaT, FP_PRECISION *source, FP_PRECISION *source_xyz, int num_group);

    inline __attribute__((always_inline)) void store_data(FP_PRECISION *__restrict__ ptr, FP_PRECISION *__restrict__ flux, FP_PRECISION *__restrict__ flux_xyz, int num_group, unsigned group_stride)
    {
      FP_PRECISION *bflux, *bflux_xyz;
      ptr += num_group_padded;
      ptr += num_group_padded;
      bflux = ptr;
      ptr += num_group_padded;
      ptr += num_group_padded * (is2D ? 2 : 3);
      bflux_xyz = ptr;

#pragma omp simd
      for (unsigned g = 0; g < num_group; ++g)
      {
        flux[g] += bflux[g];
        flux_xyz[g] += bflux_xyz[g];
        flux_xyz[g + group_stride] += bflux_xyz[g + num_group_padded];
        if (!is2D)
          flux_xyz[g + 2 * group_stride] += bflux_xyz[g + 2 * num_group_padded];
      }
    }
    inline __attribute__((always_inline)) void store_data(FP_PRECISION *__restrict__ ptr, FP_PRECISION *__restrict__ flux, FP_PRECISION *__restrict__ flux_xyz, int num_group);

    unsigned num_group_padded;
  };

  template <>
  inline __attribute__((always_inline)) void BufferBlockLinear_Padded<false>::load_data(FP_PRECISION *ptr, FP_PRECISION *sigmaT, FP_PRECISION *source, FP_PRECISION *source_xyz, int num_group)
  {
    load_data(ptr, sigmaT, source, source_xyz, num_group, num_group);
  }

  template <>
  inline __attribute__((always_inline)) void BufferBlockLinear_Padded<false>::store_data(FP_PRECISION *__restrict__ ptr, FP_PRECISION *__restrict__ flux, FP_PRECISION *__restrict__ flux_xyz, int num_group)
  {
    store_data(ptr, flux, flux_xyz, num_group, num_group);
  }
}

#endif // MOCCP_BUFFER_H
