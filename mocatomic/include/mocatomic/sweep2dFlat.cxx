#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <mocsimd/tallyscalarflux.h>
#include <mocsimd/tallyscalarflux-VE.h>

#include "mocatomic/sweep2dFlat.h"
namespace mocatomic
{
  template <bool is_padded, typename track_flat, typename segment_2D>
  void Sweep2dFlat<is_padded, track_flat, segment_2D>::compute(int ext_id)
  {
    const track_flat *flattened_track = &track_2ds[ext_id];
    const long curr_track_id = flattened_track->track_id;
    const auto azim = flattened_track->_azim_index;

    const FP_PRECISION *weight = &weights(azim, 0);
    const FP_PRECISION *inv_sin_theta = &inv_sin_thetas(azim, 0);

    constexpr int vec_length = VPUByte / sizeof(FP_PRECISION);
    const int num_group_padding = ((_num_groups + vec_length - 1) / vec_length) * vec_length;

    const auto &segments_2D = _segments[ext_id];
    for (auto beg = segments_2D.begin(); beg != segments_2D.end(); ++beg)
    {
      const auto regionID = beg->_region_id;
      const FP_PRECISION *sigmaT = &_sigma_t(regionID, 0);
      const FP_PRECISION *cur_source = &_reduced_sources(regionID, 0);

      FP_PRECISION sflux_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
      memset(sflux_padded, 0, _num_groups * sizeof(FP_PRECISION));
      if constexpr (!is_padded)
      {
        mocsimd::tallyScalarFlux2D(_num_groups, _num_polar, beg->_length, weight, inv_sin_theta, cur_source, sigmaT, sflux_padded, &_boundary_flux(curr_track_id, 0, 0));
      }
      else
      {
        FP_PRECISION source_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
        FP_PRECISION sigmaT_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
        memcpy(source_padded, cur_source, _num_groups * sizeof(FP_PRECISION));
        memcpy(sigmaT_padded, sigmaT, _num_groups * sizeof(FP_PRECISION));
        mocsimd::tallyScalarFlux2D_VE(num_group_padding, _num_polar, beg->_length, weight, inv_sin_theta, source_padded, sigmaT_padded, sflux_padded, &_boundary_flux(curr_track_id, 0, 0));
      }
      omp_set_lock(&FSR_locks[regionID]);
#pragma omp simd
      for (int g = 0; g < _num_groups; g++)
      {
        _scalar_flux(regionID, g) += sflux_padded[g];
      }
      omp_unset_lock(&FSR_locks[regionID]);
    }

    for (auto rbeg = segments_2D.rbegin(); rbeg != segments_2D.rend(); ++rbeg)
    {
      const auto regionID = rbeg->_region_id;
      const FP_PRECISION *sigmaT = &_sigma_t(regionID, 0);
      const FP_PRECISION *cur_source = &_reduced_sources(regionID, 0);
      FP_PRECISION sflux_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
      memset(sflux_padded, 0, _num_groups * sizeof(FP_PRECISION));

      if constexpr (!is_padded)
      {
        mocsimd::tallyScalarFlux2D(_num_groups, _num_polar, rbeg->_length, weight, inv_sin_theta, cur_source, sigmaT, sflux_padded, &_boundary_flux(curr_track_id, 1, 0));
      }
      else
      {
        FP_PRECISION source_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
        FP_PRECISION sigmaT_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
        memcpy(source_padded, cur_source, _num_groups * sizeof(FP_PRECISION));
        memcpy(sigmaT_padded, sigmaT, _num_groups * sizeof(FP_PRECISION));
        mocsimd::tallyScalarFlux2D_VE(num_group_padding, _num_polar, rbeg->_length, weight, inv_sin_theta, source_padded, sigmaT_padded, sflux_padded, &_boundary_flux(curr_track_id, 1, 0));
      }
      omp_set_lock(&FSR_locks[regionID]);
#pragma omp simd
      for (int g = 0; g < _num_groups; g++)
      {
        _scalar_flux(regionID, g) += sflux_padded[g];
      }
      omp_unset_lock(&FSR_locks[regionID]);
    }
  }
} // namespace mocatomic