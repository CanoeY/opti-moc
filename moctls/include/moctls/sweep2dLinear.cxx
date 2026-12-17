#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <mocsimd/tallyscalarflux.h>
#include <mocsimd/tallyscalarflux-VE.h>

#include "moctls/sweep2dLinear.h"
namespace moctls
{
  template <bool is_padded, typename track_flat, typename segment_2D>
  void Sweep2dLinear<is_padded, track_flat, segment_2D>::compute(int ext_id)
  {
    const track_flat *flattened_track = &track_2ds[ext_id];
    const long curr_track_id = flattened_track->track_id;
    const auto azim = flattened_track->_azim_index;

    const FP_PRECISION *weight = &weights(azim, 0);
    const FP_PRECISION *inv_sin_theta = &inv_sin_thetas(azim, 0);
    const FP_PRECISION cos_phi = cos_phis.at(azim);
    const FP_PRECISION sin_phi = sin_phis.at(azim);

    constexpr int vec_length = VPUByte / sizeof(FP_PRECISION);
    const int num_group_padding = ((_num_groups + vec_length - 1) / vec_length) * vec_length;

    const auto &segments_2D = _segments[ext_id];
    for (auto beg = segments_2D.begin(); beg != segments_2D.end(); ++beg)
    {
      const auto regionID = beg->_region_id;
      const FP_PRECISION *sigmaT = &_sigma_t(regionID, 0);
      const FP_PRECISION *cur_source = &_reduced_sources(regionID, 0);

      FP_PRECISION *sflux = &(_scalar_flux(regionID, 0));
      FP_PRECISION *sflux_x = &(_scalar_flux_xyz(regionID, 0, 0));
      FP_PRECISION *sflux_y = &(_scalar_flux_xyz(regionID, 0, 1));

      const FP_PRECISION *source_x = &_reduced_sources_xyz(regionID, 0, 0);
      const FP_PRECISION *source_y = source_x + _num_groups;

      FP_PRECISION direction[2] = {cos_phi, sin_phi};
      FP_PRECISION position[2] = {beg->_starting_position[0], beg->_starting_position[1]};

      if constexpr (!is_padded)
        mocsimd::tallyLSScalarFlux2D(_num_groups, _num_polar, beg->_length, weight, direction, position, inv_sin_theta, sigmaT, cur_source, source_x, source_y, sflux, sflux_x, sflux_y, &_boundary_flux(curr_track_id, 0, 0));
      else
      {
        FP_PRECISION sflux_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
        memset(sflux_padded, 0, _num_groups * sizeof(FP_PRECISION));

        FP_PRECISION sflux_x_padded[num_group_padding * 2] __attribute__((aligned(CacheLineByte)));
        FP_PRECISION *sflux_y_padded = sflux_x_padded + num_group_padding;
        memset(sflux_x_padded, 0, num_group_padding * 2 * sizeof(FP_PRECISION));

        FP_PRECISION source_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
        FP_PRECISION sigmaT_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
        memcpy(source_padded, cur_source, _num_groups * sizeof(FP_PRECISION));
        memcpy(sigmaT_padded, sigmaT, _num_groups * sizeof(FP_PRECISION));

        FP_PRECISION source_x_padded[num_group_padding * 2] __attribute__((aligned(CacheLineByte)));
        FP_PRECISION *source_y_padded = source_x_padded + num_group_padding;
        memcpy(source_x_padded, source_x, _num_groups * sizeof(FP_PRECISION));
        memcpy(source_y_padded, source_y, _num_groups * sizeof(FP_PRECISION));

        mocsimd::tallyLSScalarFlux2D_VE(num_group_padding, _num_polar, beg->_length, weight, direction, position, inv_sin_theta, sigmaT_padded, source_padded, source_x_padded, source_y_padded, sflux_padded, sflux_x_padded, sflux_y_padded, &_boundary_flux(curr_track_id, 0, 0));

#pragma omp simd
        for (int g = 0; g < _num_groups; g++)
        {
          sflux[g] += sflux_padded[g];
          sflux_x[g] += sflux_x_padded[g];
          sflux_y[g] += sflux_y_padded[g];
        }
      }
    }

    for (auto rbeg = segments_2D.rbegin(); rbeg != segments_2D.rend(); ++rbeg)
    {
      const auto regionID = rbeg->_region_id;
      FP_PRECISION *sflux = &(_scalar_flux(regionID, 0));
      FP_PRECISION *sflux_x = &(_scalar_flux_xyz(regionID, 0, 0));
      FP_PRECISION *sflux_y = &(_scalar_flux_xyz(regionID, 0, 1));
      const FP_PRECISION *sigmaT = &_sigma_t(regionID, 0);
      const FP_PRECISION *cur_source = &_reduced_sources(regionID, 0);
      const FP_PRECISION *source_x = &_reduced_sources_xyz(regionID, 0, 0);
      const FP_PRECISION *source_y = source_x + _num_groups;

      FP_PRECISION direction[2] = {-cos_phi, -sin_phi};
      FP_PRECISION position[2] = {rbeg->_starting_position[0] - direction[0] * rbeg->_length,
                            rbeg->_starting_position[1] - direction[1] * rbeg->_length};

      if constexpr (!is_padded)
        mocsimd::tallyLSScalarFlux2D(_num_groups, _num_polar, rbeg->_length, weight, direction, position, inv_sin_theta, sigmaT, cur_source, source_x, source_y, sflux, sflux_x, sflux_y, &_boundary_flux(curr_track_id, 1, 0));
      else
      {
        FP_PRECISION sflux_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
        memset(sflux_padded, 0, _num_groups * sizeof(FP_PRECISION));
        FP_PRECISION sflux_x_padded[num_group_padding * 2] __attribute__((aligned(CacheLineByte)));
        FP_PRECISION *sflux_y_padded = sflux_x_padded + num_group_padding;
        memset(sflux_x_padded, 0, num_group_padding * 2 * sizeof(FP_PRECISION));

        FP_PRECISION source_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
        FP_PRECISION sigmaT_padded[num_group_padding] __attribute__((aligned(CacheLineByte)));
        memcpy(source_padded, cur_source, _num_groups * sizeof(FP_PRECISION));
        memcpy(sigmaT_padded, sigmaT, _num_groups * sizeof(FP_PRECISION));

        FP_PRECISION source_x_padded[num_group_padding * 2] __attribute__((aligned(CacheLineByte)));
        FP_PRECISION *source_y_padded = source_x_padded + num_group_padding;
        memcpy(source_x_padded, source_x, _num_groups * sizeof(FP_PRECISION));
        memcpy(source_y_padded, source_y, _num_groups * sizeof(FP_PRECISION));

        mocsimd::tallyLSScalarFlux2D_VE(num_group_padding, _num_polar, rbeg->_length, weight, direction, position, inv_sin_theta, sigmaT_padded, source_padded, source_x_padded, source_y_padded, sflux_padded, sflux_x_padded, sflux_y_padded, &_boundary_flux(curr_track_id, 1, 0));

#pragma omp simd
        for (int g = 0; g < _num_groups; g++)
        {
          sflux[g] += sflux_padded[g];
          sflux_x[g] += sflux_x_padded[g];
          sflux_y[g] += sflux_y_padded[g];
        }
      }
    }
  }

} // namespace moctls