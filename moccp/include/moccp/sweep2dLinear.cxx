#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <mocsimd/tallyscalarflux.h>
#include <mocsimd/tallyscalarflux-VE.h>

#include "moccp/sweep2dLinear.h"
namespace moccp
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

    auto &&segments_2D = _segments[ext_id];

    auto beg = &(segments_2D[0]);
    auto end = beg + flattened_track->_num_segments;
    for (; beg != end;)
    {
      const auto slotIndex = beg->slotIndex;
      const auto bufferID = (slotIndex & ~(STORE_AM | LOAD_AM | MARK_INDEX));
      const auto regionID = beg->_region_id;
      if ((slotIndex & LOAD_AM))
      {
        if constexpr (!is_padded)
          buffer_vector.bufferBlock.load_data(buffer_vector.block_ptr(bufferID), &_sigma_t(regionID, 0), &_reduced_sources(regionID, 0), &_reduced_sources_xyz(regionID, 0, 0), group_stride);
        else
          buffer_vector.bufferBlock.load_data(buffer_vector.block_ptr(bufferID), &_sigma_t(regionID, 0), &_reduced_sources(regionID, 0), &_reduced_sources_xyz(regionID, 0, 0), _num_groups, group_stride);
      }

      auto seg = *beg;
      ++beg;

      FP_PRECISION *cur_sflux;
      const FP_PRECISION *sigmaT;
      const FP_PRECISION *cur_source;
      const FP_PRECISION *cur_source_x;
      const FP_PRECISION *cur_source_y;
      FP_PRECISION *cur_scalar_flux_x;
      FP_PRECISION *cur_scalar_flux_y;

      buffer_vector.bufferBlock.address(buffer_vector.block_ptr(bufferID), &sigmaT, &cur_source, &cur_sflux, &cur_source_x, &cur_source_y, &cur_scalar_flux_x, &cur_scalar_flux_y);
      FP_PRECISION direction[2] = {cos_phi, sin_phi};
      FP_PRECISION position[2] = {seg._starting_position[0], seg._starting_position[1]};

      if constexpr (!is_padded)
        mocsimd::tallyLSScalarFlux2D(_num_groups, group_stride, _num_polar, seg._length, weight, direction, position, inv_sin_theta, sigmaT, cur_source, cur_source_x, cur_source_y, cur_sflux, cur_scalar_flux_x, cur_scalar_flux_y, &_boundary_flux(curr_track_id, 0, 0));
      else
        mocsimd::tallyLSScalarFlux2D_VE(num_group_padding, group_stride, _num_polar, seg._length, weight, direction, position, inv_sin_theta, sigmaT, cur_source, cur_source_x, cur_source_y, cur_sflux, cur_scalar_flux_x, cur_scalar_flux_y, &_boundary_flux(curr_track_id, 0, 0));
    }

    beg = &(segments_2D[flattened_track->_num_segments - 1]);
    end = beg - flattened_track->_num_segments;

    for (; beg != end;)
    {
      const auto slotIndex = beg->slotIndex;
      const auto bufferID = (slotIndex & ~(STORE_AM | LOAD_AM | MARK_INDEX));
      const auto regionID = beg->_region_id;

      auto seg = *beg;
      --beg;

      FP_PRECISION *cur_sflux;
      const FP_PRECISION *sigmaT;
      const FP_PRECISION *cur_source;
      const FP_PRECISION *cur_source_x;
      const FP_PRECISION *cur_source_y;
      FP_PRECISION *cur_scalar_flux_x;
      FP_PRECISION *cur_scalar_flux_y;
      buffer_vector.bufferBlock.address(buffer_vector.block_ptr(bufferID), &sigmaT, &cur_source, &cur_sflux, &cur_source_x, &cur_source_y, &cur_scalar_flux_x, &cur_scalar_flux_y);

      FP_PRECISION direction[2] = {-cos_phi, -sin_phi};
      FP_PRECISION position[2] = {seg._starting_position[0] - direction[0] * seg._length,
                            seg._starting_position[1] - direction[1] * seg._length};

      if constexpr (!is_padded)
        mocsimd::tallyLSScalarFlux2D(_num_groups, group_stride, _num_polar, seg._length, weight, direction, position, inv_sin_theta, sigmaT, cur_source, cur_source_x, cur_source_y, cur_sflux, cur_scalar_flux_x, cur_scalar_flux_y, &_boundary_flux(curr_track_id, 1, 0));
      else
        mocsimd::tallyLSScalarFlux2D_VE(num_group_padding, group_stride, _num_polar, seg._length, weight, direction, position, inv_sin_theta, sigmaT, cur_source, cur_source_x, cur_source_y, cur_sflux, cur_scalar_flux_x, cur_scalar_flux_y, &_boundary_flux(curr_track_id, 1, 0));

      if ((slotIndex & STORE_AM))
      {
        omp_set_lock(&FSR_locks[regionID]);
        if constexpr (!is_padded)
          buffer_vector.bufferBlock.store_data(buffer_vector.block_ptr(bufferID), &_scalar_flux(regionID, 0), &_scalar_flux_xyz(regionID, 0, 0), group_stride);
        else
          buffer_vector.bufferBlock.store_data(buffer_vector.block_ptr(bufferID), &_scalar_flux(regionID, 0), &_scalar_flux_xyz(regionID, 0, 0), _num_groups, group_stride);
        omp_unset_lock(&FSR_locks[regionID]);
      }
    }
  }

} // namespace moccp