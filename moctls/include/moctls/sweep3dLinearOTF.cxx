#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <mocsimd/tallyscalarflux.h>
#include <mocsimd/tallyscalarflux-VE.h>

#include "moctls/sweep3dLinearOTF.h"
namespace moctls
{
  template <bool is_padded, typename track_flat, typename segment_3D, typename segment_2D, typename first_track_3D>
  void Sweep3dLinearOTF<is_padded, track_flat, segment_3D, segment_2D, first_track_3D>::compute(int ext_id)
  {
    const auto azim = otf.track_2ds[ext_id]._azim_index;
    auto [cos_phi, sin_phi] = cos_sin_phis.at(azim);

    constexpr int vec_length = VPUByte / sizeof(FP_PRECISION);
    const int num_group_padding = ((_num_groups + vec_length - 1) / vec_length) * vec_length;

    auto forward = [&](const segment_3D &seg, int regionID_1st, const FP_PRECISION &sin_theta, const FP_PRECISION &weight)
    {
      auto [cos_theta, _] = cos_sin_thetas(azim, seg.polar);
      const FP_PRECISION *sigmaT = &_sigma_t(seg._region_id, 0);
      const FP_PRECISION *cur_source = &_reduced_sources(seg._region_id, 0);

      FP_PRECISION *sflux = &(_scalar_flux(seg._region_id, 0));
      FP_PRECISION *sflux_x = &(_scalar_flux_xyz(seg._region_id, 0, 0));
      FP_PRECISION *sflux_y = &(_scalar_flux_xyz(seg._region_id, 0, 1));
      FP_PRECISION *sflux_z = &(_scalar_flux_xyz(seg._region_id, 0, 2));

      const FP_PRECISION *source_x = &_reduced_sources_xyz(seg._region_id, 0, 0);
      const FP_PRECISION *source_y = source_x + _num_groups;
      const FP_PRECISION *source_z = source_y + _num_groups;
      FP_PRECISION direction[3] = {cos_phi * sin_theta, sin_phi * sin_theta, cos_theta};
      FP_PRECISION position[3] = {seg._starting_position[0], seg._starting_position[1], seg._starting_position[2]};

      if constexpr (!is_padded)
        mocsimd::tallyLSScalarFlux3D(_num_groups, seg._length, weight, direction, position, sigmaT, cur_source, source_x, source_y, source_z, sflux, sflux_x, sflux_y, sflux_z, &_boundary_flux(seg._track_idx, 0, 0));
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

        mocsimd::tallyLSScalarFlux3D_VE(num_group_padding, seg._length, weight, direction, position, sigmaT_padded, source_padded, source_x_padded, source_y_padded, source_z_padded, sflux_padded, sflux_x_padded, sflux_y_padded, sflux_z_padded, &_boundary_flux(seg._track_idx, 0, 0));

#pragma omp simd
        for (int g = 0; g < _num_groups; g++)
        {
          sflux[g] += sflux_padded[g];
          sflux_x[g] += sflux_x_padded[g];
          sflux_y[g] += sflux_y_padded[g];
          sflux_z[g] += sflux_z_padded[g];
        }
      }
    };
    otf.template compute<true, false, true>(ext_id, forward, [&](auto) {}, [&](auto) {});

    auto backward = [&](const segment_3D &seg, int regionID_1st, const FP_PRECISION &sin_theta, const FP_PRECISION &weight) __attribute__((always_inline))
    {
      auto [cos_theta, _] = cos_sin_thetas(azim, seg.polar);
      const FP_PRECISION *sigmaT = &_sigma_t(seg._region_id, 0);
      const FP_PRECISION *cur_source = &_reduced_sources(seg._region_id, 0);

      FP_PRECISION *sflux = &(_scalar_flux(seg._region_id, 0));
      FP_PRECISION *sflux_x = &(_scalar_flux_xyz(seg._region_id, 0, 0));
      FP_PRECISION *sflux_y = &(_scalar_flux_xyz(seg._region_id, 0, 1));
      FP_PRECISION *sflux_z = &(_scalar_flux_xyz(seg._region_id, 0, 2));

      const FP_PRECISION *source_x = &_reduced_sources_xyz(seg._region_id, 0, 0);
      const FP_PRECISION *source_y = source_x + _num_groups;
      const FP_PRECISION *source_z = source_y + _num_groups;

      FP_PRECISION direction[3] = {-cos_phi * sin_theta, -sin_phi * sin_theta, -cos_theta};
      FP_PRECISION position[3] = {seg._starting_position[0] - direction[0] * seg._length,
                            seg._starting_position[1] - direction[1] * seg._length,
                            seg._starting_position[2] - direction[2] * seg._length};

      if constexpr (!is_padded)
        mocsimd::tallyLSScalarFlux3D(_num_groups, seg._length, weight, direction, position, sigmaT, cur_source, source_x, source_y, source_z, sflux, sflux_x, sflux_y, sflux_z, &_boundary_flux(seg._track_idx, 1, 0));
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

        mocsimd::tallyLSScalarFlux3D_VE(num_group_padding, seg._length, weight, direction, position, sigmaT_padded, source_padded, source_x_padded, source_y_padded, source_z_padded, sflux_padded, sflux_x_padded, sflux_y_padded, sflux_z_padded, &_boundary_flux(seg._track_idx, 1, 0));
#pragma omp simd
        for (int g = 0; g < _num_groups; g++)
        {
          sflux[g] += sflux_padded[g];
          sflux_x[g] += sflux_x_padded[g];
          sflux_y[g] += sflux_y_padded[g];
          sflux_z[g] += sflux_z_padded[g];
        }
      }
    };

    otf.template compute<false, false, true>(ext_id, backward, [&](auto) {}, [&](auto) {});
  }

} // namespace moctls