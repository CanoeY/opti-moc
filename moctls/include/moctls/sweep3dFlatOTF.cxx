#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <mocsimd/tallyscalarflux.h>
#include <mocsimd/tallyscalarflux-VE.h>

#include "moctls/sweep3dFlatOTF.h"
namespace moctls
{
  template <bool is_padded, typename track_flat, typename segment_3D, typename segment_2D, typename first_track_3D>
  void Sweep3dFlatOTF<is_padded, track_flat, segment_3D, segment_2D, first_track_3D>::compute(int ext_id)
  {
    constexpr int vec_length = VPUByte / sizeof(FP_PRECISION);
    const int num_group_padding = ((_num_groups + vec_length - 1) / vec_length) * vec_length;

    auto forward = [&](const segment_3D &seg, int regionID_1st, const FP_PRECISION &sin_theta, const FP_PRECISION &weight)
    {
      FP_PRECISION *cur_sflux = &_scalar_flux(seg._region_id, 0);
      if constexpr (!is_padded)
      {
        mocsimd::tallyScalarFlux3D(_num_groups, seg._length, weight,
                                   &_reduced_sources(seg._region_id, 0), &_sigma_t(seg._region_id, 0),
                                   cur_sflux, &_boundary_flux(seg._track_idx, 0, 0));
      }
      else
      {
        FP_PRECISION sigmaT_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
        FP_PRECISION cur_source_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
        FP_PRECISION cur_sflux_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
        memcpy(sigmaT_padded, &_sigma_t(seg._region_id, 0), _num_groups * sizeof(FP_PRECISION));
        memcpy(cur_source_padded, &_reduced_sources(seg._region_id, 0), _num_groups * sizeof(FP_PRECISION));
        memset(cur_sflux_padded, 0, _num_groups * sizeof(FP_PRECISION));
        mocsimd::tallyScalarFlux3D_VE(num_group_padding, seg._length, weight, cur_source_padded, sigmaT_padded, cur_sflux_padded, &_boundary_flux(seg._track_idx, 0, 0));
#pragma omp simd
        for (int g = 0; g < _num_groups; g++)
        {
          cur_sflux[g] += cur_sflux_padded[g];
        }
      }
    };

    otf.template compute<true, false, false>(ext_id, forward, [&](auto) {}, [&](auto) {});

    auto backward = [&](const segment_3D &seg, int regionID_1st, const FP_PRECISION &sin_theta, const FP_PRECISION &weight) __attribute__((always_inline))
    {
      FP_PRECISION *cur_sflux = &_scalar_flux(seg._region_id, 0);
      if constexpr (!is_padded)
      {
        mocsimd::tallyScalarFlux3D(_num_groups, seg._length, weight,
                                   &_reduced_sources(seg._region_id, 0), &_sigma_t(seg._region_id, 0),
                                   cur_sflux, &_boundary_flux(seg._track_idx, 1, 0));
      }
      else
      {
        FP_PRECISION sigmaT_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
        FP_PRECISION cur_source_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
        FP_PRECISION cur_sflux_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
        memcpy(sigmaT_padded, &_sigma_t(seg._region_id, 0), _num_groups * sizeof(FP_PRECISION));
        memcpy(cur_source_padded, &_reduced_sources(seg._region_id, 0), _num_groups * sizeof(FP_PRECISION));
        memset(cur_sflux_padded, 0, _num_groups * sizeof(FP_PRECISION));
        mocsimd::tallyScalarFlux3D_VE(num_group_padding, seg._length, weight, cur_source_padded, sigmaT_padded, cur_sflux_padded, &_boundary_flux(seg._track_idx, 1, 0));
#pragma omp simd
        for (int g = 0; g < _num_groups; g++)
        {
          cur_sflux[g] += cur_sflux_padded[g];
        }
      }
    };

    otf.template compute<false, false, false>(ext_id, backward, [&](auto) {}, [&](auto) {});
  }

} // namespace moctls