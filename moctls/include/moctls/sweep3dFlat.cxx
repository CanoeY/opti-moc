#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <mocsimd/tallyscalarflux.h>
#include <mocsimd/tallyscalarflux-VE.h>

#include "moctls/sweep3dFlat.h"
namespace moctls
{
  template <bool is_padded, typename track_flat, typename segment_3D, typename segment_2D>
  void Sweep3dFlat<is_padded, track_flat, segment_3D, segment_2D>::compute(int ext_id)
  {
    const track_flat *flattened_track = &track_2ds[ext_id];
    const auto azim = flattened_track->_azim_index;
    const auto &seg_block_indexes = segment_block_index[ext_id];
    const std::vector<segment_2D> &segments_2D_ = _mt3k_segments[ext_id];
    constexpr int vec_length = VPUByte / sizeof(FP_PRECISION);
    const int num_group_padding = ((_num_groups + vec_length - 1) / vec_length) * vec_length;

    for (int s = 0; s < segments_2D_.size(); ++s)
    {
      const auto regionID_1st = segments_2D_[s]._region_id;
      auto &extid_segments = segment_buffer[ext_id];
      auto *seg_ptr = extid_segments.data();

      for (auto beg = seg_ptr + seg_block_indexes[s], end = seg_ptr + seg_block_indexes[s + 1]; beg != end;)
      {
        auto seg = *beg++;
        const FP_PRECISION &weight = weights(azim, seg.polar);

        FP_PRECISION *cur_sflux = &_scalar_flux(seg._region_id, 0);
        if constexpr (!is_padded)
          mocsimd::tallyScalarFlux3D(_num_groups, seg._length, weight,
                                     &_reduced_sources(seg._region_id, 0), &_sigma_t(seg._region_id, 0),
                                     cur_sflux, &_boundary_flux(seg._track_idx, 0, 0));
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
      }
    }

    for (int s = segments_2D_.size() - 1; s >= 0; --s)
    {
      const auto regionID_1st = segments_2D_[s]._region_id;
      auto &extid_segments = segment_buffer[ext_id];
      auto *seg_ptr = extid_segments.data();

      for (auto beg = seg_ptr + seg_block_indexes[s + 1] - 1, end = seg_ptr + seg_block_indexes[s] - 1; beg != end;)
      {
        auto seg = *beg--;
        const FP_PRECISION &weight = weights(azim, seg.polar);

        FP_PRECISION *cur_sflux = &_scalar_flux(seg._region_id, 0);
        if constexpr (!is_padded)
          mocsimd::tallyScalarFlux3D(_num_groups, seg._length, weight,
                                     &_reduced_sources(seg._region_id, 0), &_sigma_t(seg._region_id, 0),
                                     cur_sflux, &_boundary_flux(seg._track_idx, 1, 0));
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
      }
    }
  }

} // namespace moctls