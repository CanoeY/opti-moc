#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <mocsimd/tallyscalarflux.h>
#include <mocsimd/tallyscalarflux-VE.h>

#include "moctls/sweep3dLinear.h"
namespace moctls
{
  template <bool is_padded, typename track_flat, typename segment_3D, typename segment_2D>
  void Sweep3dLinear<is_padded, track_flat, segment_3D, segment_2D>::compute(int ext_id)
  {
    const track_flat *flattened_track = &track_2ds[ext_id];
    const auto azim = flattened_track->_azim_index;
    auto [cos_phi, sin_phi] = cos_sin_phis.at(azim);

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
        auto [cos_theta, sin_theta] = cos_sin_thetas(azim, beg->polar);
        const FP_PRECISION *sigmaT = &_sigma_t(beg->_region_id, 0);
        const FP_PRECISION *cur_source = &_reduced_sources(beg->_region_id, 0);

        FP_PRECISION *sflux = &(_scalar_flux(beg->_region_id, 0));
        FP_PRECISION *sflux_x = &(_scalar_flux_xyz(beg->_region_id, 0, 0));
        FP_PRECISION *sflux_y = &(_scalar_flux_xyz(beg->_region_id, 0, 1));
        FP_PRECISION *sflux_z = &(_scalar_flux_xyz(beg->_region_id, 0, 2));

        const FP_PRECISION *source_x = &_reduced_sources_xyz(beg->_region_id, 0, 0);
        const FP_PRECISION *source_y = source_x + _num_groups;
        const FP_PRECISION *source_z = source_y + _num_groups;

        FP_PRECISION direction[3] = {cos_phi * sin_theta, sin_phi * sin_theta, cos_theta};
        FP_PRECISION position[3] = {beg->_starting_position[0], beg->_starting_position[1], beg->_starting_position[2]};

        if constexpr (!is_padded)
          mocsimd::tallyLSScalarFlux3D(_num_groups, beg->_length, weight, direction, position, sigmaT, cur_source, source_x, source_y, source_z, sflux, sflux_x, sflux_y, sflux_z, &_boundary_flux(beg->_track_idx, 0, 0));
        else
        {
          FP_PRECISION sflux_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
          memset(sflux_padded, 0, _num_groups * sizeof(FP_PRECISION));
          FP_PRECISION sflux_x_padded[num_group_padding * 3] __attribute__((aligned(CacheLineByte)));
          FP_PRECISION *sflux_y_padded = sflux_x_padded + num_group_padding;
          FP_PRECISION *sflux_z_padded = sflux_y_padded + num_group_padding;
          memset(sflux_x_padded, 0, num_group_padding * 3 * sizeof(FP_PRECISION));

          FP_PRECISION source_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
          FP_PRECISION sigmaT_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
          memcpy(source_padded, cur_source, _num_groups * sizeof(FP_PRECISION));
          memcpy(sigmaT_padded, sigmaT, _num_groups * sizeof(FP_PRECISION));

          FP_PRECISION source_x_padded[num_group_padding * 2] __attribute__((aligned(CacheLineByte)));
          FP_PRECISION *source_y_padded = source_x_padded + num_group_padding;
          FP_PRECISION *source_z_padded = source_y_padded + num_group_padding;
          memcpy(source_x_padded, source_x, _num_groups * sizeof(FP_PRECISION));
          memcpy(source_y_padded, source_y, _num_groups * sizeof(FP_PRECISION));
          memcpy(source_z_padded, source_z, _num_groups * sizeof(FP_PRECISION));

          mocsimd::tallyLSScalarFlux3D_VE(num_group_padding, beg->_length, weight, direction, position, sigmaT_padded, source_padded, source_x_padded, source_y_padded, source_z_padded, sflux_padded, sflux_x_padded, sflux_y_padded, sflux_z_padded, &_boundary_flux(beg->_track_idx, 0, 0));

#pragma omp simd
          for (int g = 0; g < _num_groups; g++)
          {
            sflux[g] += sflux_padded[g];
            sflux_x[g] += sflux_x_padded[g];
            sflux_y[g] += sflux_y_padded[g];
            sflux_z[g] += sflux_z_padded[g];
          }
        }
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
        auto [cos_theta, sin_theta] = cos_sin_thetas(azim, rbeg->polar);
        const FP_PRECISION *sigmaT = &_sigma_t(rbeg->_region_id, 0);
        const FP_PRECISION *cur_source = &_reduced_sources(rbeg->_region_id, 0);

        FP_PRECISION *sflux = &(_scalar_flux(rbeg->_region_id, 0));
        FP_PRECISION *sflux_x = &(_scalar_flux_xyz(rbeg->_region_id, 0, 0));
        FP_PRECISION *sflux_y = &(_scalar_flux_xyz(rbeg->_region_id, 0, 1));
        FP_PRECISION *sflux_z = &(_scalar_flux_xyz(rbeg->_region_id, 0, 2));

        const FP_PRECISION *source_x = &_reduced_sources_xyz(rbeg->_region_id, 0, 0);
        const FP_PRECISION *source_y = source_x + _num_groups;
        const FP_PRECISION *source_z = source_y + _num_groups;

        FP_PRECISION direction[3] = {-cos_phi * sin_theta, -sin_phi * sin_theta, -cos_theta};
        FP_PRECISION position[3] = {rbeg->_starting_position[0] - direction[0] * rbeg->_length,
                              rbeg->_starting_position[1] - direction[1] * rbeg->_length,
                              rbeg->_starting_position[2] - direction[2] * rbeg->_length};

        if constexpr (!is_padded)
          mocsimd::tallyLSScalarFlux3D(_num_groups, rbeg->_length, weight, direction, position, sigmaT, cur_source, source_x, source_y, source_z, sflux, sflux_x, sflux_y, sflux_z, &_boundary_flux(rbeg->_track_idx, 1, 0));
        else
        {
          FP_PRECISION sflux_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
          memset(sflux_padded, 0, _num_groups * sizeof(FP_PRECISION));
          FP_PRECISION sflux_x_padded[num_group_padding * 3] __attribute__((aligned(CacheLineByte)));
          FP_PRECISION *sflux_y_padded = sflux_x_padded + num_group_padding;
          FP_PRECISION *sflux_z_padded = sflux_y_padded + num_group_padding;
          memset(sflux_x_padded, 0, num_group_padding * 3 * sizeof(FP_PRECISION));

          FP_PRECISION source_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
          FP_PRECISION sigmaT_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
          memcpy(source_padded, cur_source, _num_groups * sizeof(FP_PRECISION));
          memcpy(sigmaT_padded, sigmaT, _num_groups * sizeof(FP_PRECISION));

          FP_PRECISION source_x_padded[num_group_padding * 2] __attribute__((aligned(CacheLineByte)));
          FP_PRECISION *source_y_padded = source_x_padded + num_group_padding;
          FP_PRECISION *source_z_padded = source_y_padded + num_group_padding;
          memcpy(source_x_padded, source_x, _num_groups * sizeof(FP_PRECISION));
          memcpy(source_y_padded, source_y, _num_groups * sizeof(FP_PRECISION));
          memcpy(source_z_padded, source_z, _num_groups * sizeof(FP_PRECISION));

          mocsimd::tallyLSScalarFlux3D_VE(num_group_padding, rbeg->_length, weight, direction, position, sigmaT_padded, source_padded, source_x_padded, source_y_padded, source_z_padded, sflux_padded, sflux_x_padded, sflux_y_padded, sflux_z_padded, &_boundary_flux(rbeg->_track_idx, 1, 0));

#pragma omp simd
          for (int g = 0; g < _num_groups; g++)
          {
            sflux[g] += sflux_padded[g];
            sflux_x[g] += sflux_x_padded[g];
            sflux_y[g] += sflux_y_padded[g];
            sflux_z[g] += sflux_z_padded[g];
          }
        }
      }
    }
  }

} // namespace moctls