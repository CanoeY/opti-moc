#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <mocsimd/tallyscalarflux.h>
#include <mocsimd/tallyscalarflux-VE.h>

#include "mocatomic/sweep3dFlat.h"
namespace mocatomic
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

      for (auto beg = extid_segments.data() + seg_block_indexes[s], end = extid_segments.data() + seg_block_indexes[s + 1]; beg != end; ++beg)
      {
        const FP_PRECISION weight = weights(azim, beg->polar);
        const FP_PRECISION *sigmaT = &_sigma_t(beg->_region_id, 0);
        const FP_PRECISION *cur_source = &_reduced_sources(beg->_region_id, 0);
        FP_PRECISION sflux_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
        memset(sflux_padded, 0, _num_groups * sizeof(FP_PRECISION));

        if constexpr (!is_padded)
        {
          mocsimd::tallyScalarFlux3D(_num_groups, beg->_length, weight, cur_source, sigmaT, sflux_padded, &_boundary_flux(beg->_track_idx, 0, 0));
        }
        else
        {
          FP_PRECISION source_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
          FP_PRECISION sigmaT_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
          memcpy(source_padded, cur_source, _num_groups * sizeof(FP_PRECISION));
          memcpy(sigmaT_padded, sigmaT, _num_groups * sizeof(FP_PRECISION));
          mocsimd::tallyScalarFlux3D_VE(num_group_padding, beg->_length, weight, source_padded, sigmaT_padded, sflux_padded, &_boundary_flux(beg->_track_idx, 0, 0));
        }
        omp_set_lock(&FSR_locks[beg->_region_id]);
#pragma omp simd
        for (int g = 0; g < _num_groups; g++)
        {
          _scalar_flux(beg->_region_id, g) += sflux_padded[g];
        }
        omp_unset_lock(&FSR_locks[beg->_region_id]);
      }
    }

    for (int s = segments_2D_.size() - 1; s >= 0; --s)
    {
      const auto regionID_1st = segments_2D_[s]._region_id;
      auto &extid_segments = segment_buffer[ext_id];
      for (auto rbeg = extid_segments.data() + seg_block_indexes[s + 1], rend = extid_segments.data() + seg_block_indexes[s]; rbeg != rend;)
      {
        --rbeg;
        const FP_PRECISION weight = weights(azim, rbeg->polar);
        const FP_PRECISION *sigmaT = &_sigma_t(rbeg->_region_id, 0);
        const FP_PRECISION *cur_source = &_reduced_sources(rbeg->_region_id, 0);
        FP_PRECISION sflux_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
        memset(sflux_padded, 0, _num_groups * sizeof(FP_PRECISION));
        if constexpr (!is_padded)
        {
          mocsimd::tallyScalarFlux3D(_num_groups, rbeg->_length, weight, cur_source, sigmaT, sflux_padded, &_boundary_flux(rbeg->_track_idx, 1, 0));
        }
        else
        {
          FP_PRECISION source_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
          FP_PRECISION sigmaT_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
          memcpy(source_padded, cur_source, _num_groups * sizeof(FP_PRECISION));
          memcpy(sigmaT_padded, sigmaT, _num_groups * sizeof(FP_PRECISION));
          mocsimd::tallyScalarFlux3D_VE(num_group_padding, rbeg->_length, weight, source_padded, sigmaT_padded, sflux_padded, &_boundary_flux(rbeg->_track_idx, 1, 0));
        }
        omp_set_lock(&FSR_locks[rbeg->_region_id]);
#pragma omp simd
        for (int g = 0; g < _num_groups; g++)
        {
          _scalar_flux(rbeg->_region_id, g) += sflux_padded[g];
        }
        omp_unset_lock(&FSR_locks[rbeg->_region_id]);
      }
    }
  }

} // namespace mocatomic