#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <mocsimd/tallyscalarflux.h>
#include <mocsimd/tallyscalarflux-VE.h>

#include "mocrtba/sweep3dLinear.h"
namespace mocrtba
{
  template <bool is_padded, typename track_flat, typename segment_3D, typename segment_2D>
  void Sweep3dLinear<is_padded, track_flat, segment_3D, segment_2D>::storeData(const std::vector<unsigned> &trace_index)
  {
    omp_set_lock(FSR_locks);
    for (unsigned bufferID = 0; bufferID < trace_index.size(); ++bufferID)
    {
      auto bufferID_1st = bufferID * num_z;
      auto regionID_1st = trace_index.at(bufferID);
      for (auto iz = 0; iz < num_z; ++iz)
      {
        FP_PRECISION *ptr_block = buffer_vector.block_ptr(bufferID_1st + iz);
        const auto regionID = regionID_1st + iz;
        if constexpr (!is_padded)
          buffer_vector.bufferBlock.store_data(ptr_block, &_scalar_flux(regionID, 0), &_scalar_flux_xyz(regionID, 0, 0));
        else
          buffer_vector.bufferBlock.store_data(ptr_block, &_scalar_flux(regionID, 0), &_scalar_flux_xyz(regionID, 0, 0), _num_groups);
      }
    }
    omp_unset_lock(FSR_locks);
  }

  template <bool is_padded, typename track_flat, typename segment_3D, typename segment_2D>
  void Sweep3dLinear<is_padded, track_flat, segment_3D, segment_2D>::loadData(const std::vector<unsigned> &trace_index)
  {
    for (unsigned bufferID = 0; bufferID < trace_index.size(); ++bufferID)
    {
      auto bufferID_1st = bufferID * num_z;
      auto regionID_1st = trace_index.at(bufferID);
      for (auto iz = 0; iz < num_z; ++iz)
      {
        FP_PRECISION *ptr_block = buffer_vector.block_ptr(bufferID_1st + iz);
        const auto regionID = regionID_1st + iz;
        if constexpr (!is_padded)
          buffer_vector.bufferBlock.load_data(ptr_block, &_sigma_t(regionID, 0), &_reduced_sources(regionID, 0), &_reduced_sources_xyz(regionID, 0, 0));
        else
          buffer_vector.bufferBlock.load_data(ptr_block, &_sigma_t(regionID, 0), &_reduced_sources(regionID, 0), &_reduced_sources_xyz(regionID, 0, 0), _num_groups);
      }
    }
  }

  template <bool is_padded, typename track_flat, typename segment_3D, typename segment_2D>
  void Sweep3dLinear<is_padded, track_flat, segment_3D, segment_2D>::compute(int ext_id)
  {
    const track_flat *flattened_track = &track_2ds[ext_id];
    const auto azim = flattened_track->_azim_index;

    if (prev_azim != azim)
    {
      if (prev_trace_index != nullptr)
      {
        storeData(*prev_trace_index);
      }
      loadData(*cur_trace_index);

      prev_trace_index = cur_trace_index;
      prev_azim = azim;
      ++cur_trace_index;
    }
    compute_inline(ext_id, azim);
  }

  template <bool is_padded, typename track_flat, typename segment_3D, typename segment_2D>
  void Sweep3dLinear<is_padded, track_flat, segment_3D, segment_2D>::compute_inline(int ext_id, int azim)
  {
    const FP_PRECISION *weight = &weights(azim, 0);
    auto [cos_phi, sin_phi] = cos_sin_phis.at(azim);
    const auto &seg_block_indexes = segment_block_index[ext_id];

    constexpr int vec_length = VPUByte / sizeof(FP_PRECISION);
    const int num_group_padding = ((_num_groups + vec_length - 1) / vec_length) * vec_length;

    const std::vector<segment_2D> &segments_2D_ = _mt3k_segments[ext_id];
    for (int s = 0; s < segments_2D_.size(); ++s)
    {
      const auto bufferID_1st = (segments_2D_[s].slotIndex & ~(STORE_AM | LOAD_AM | MARK_INDEX)) * num_z;
      const auto regionID_1st = segments_2D_[s]._region_id;
      auto *seg_ptr = segment_buffer[ext_id].data();
      for (auto beg = seg_ptr + seg_block_indexes[s], end = seg_ptr + seg_block_indexes[s + 1]; beg != end;)
      {
        auto seg = *beg++;
        const FP_PRECISION &weight = weights(azim, seg.polar);
        auto [cos_theta, sin_theta] = cos_sin_thetas(azim, seg.polar);
        const int iz = seg._region_id - regionID_1st;

        FP_PRECISION *cur_sflux;
        const FP_PRECISION *sigmaT;
        const FP_PRECISION *cur_source;
        const FP_PRECISION *cur_source_x;
        const FP_PRECISION *cur_source_y;
        const FP_PRECISION *cur_source_z;
        FP_PRECISION *cur_scalar_flux_x;
        FP_PRECISION *cur_scalar_flux_y;
        FP_PRECISION *cur_scalar_flux_z;

        buffer_vector.bufferBlock.address(buffer_vector.block_ptr(bufferID_1st + iz), &sigmaT, &cur_source, &cur_sflux, &cur_source_x, &cur_source_y, &cur_source_z, &cur_scalar_flux_x, &cur_scalar_flux_y, &cur_scalar_flux_z);

        FP_PRECISION direction[3] = {cos_phi * sin_theta, sin_phi * sin_theta, cos_theta};
        FP_PRECISION position[3] = {seg._starting_position[0], seg._starting_position[1], seg._starting_position[2]};

        if constexpr (!is_padded)
          mocsimd::tallyLSScalarFlux3D(_num_groups, seg._length, weight, direction, position, sigmaT, cur_source, cur_source_x, cur_source_y, cur_source_z, cur_sflux, cur_scalar_flux_x, cur_scalar_flux_y, cur_scalar_flux_z, &_boundary_flux(seg._track_idx, 0, 0));
        else
          mocsimd::tallyLSScalarFlux3D_VE(num_group_padding, seg._length, weight, direction, position, sigmaT, cur_source, cur_source_x, cur_source_y, cur_source_z, cur_sflux, cur_scalar_flux_x, cur_scalar_flux_y, cur_scalar_flux_z, &_boundary_flux(seg._track_idx, 0, 0));
      }
    }

    for (int s = segments_2D_.size() - 1; s >= 0; --s)
    {
      const auto bufferID_1st = (segments_2D_[s].slotIndex & ~(STORE_AM | LOAD_AM | MARK_INDEX)) * num_z;
      const auto regionID_1st = segments_2D_[s]._region_id;
      auto *seg_ptr = segment_buffer[ext_id].data();
      for (auto beg = seg_ptr + seg_block_indexes[s + 1] - 1, end = seg_ptr + seg_block_indexes[s] - 1; beg != end;)
      {
        auto seg = *beg--;
        const FP_PRECISION &weight = weights(azim, seg.polar);
        auto [cos_theta, sin_theta] = cos_sin_thetas(azim, seg.polar);
        const int iz = seg._region_id - regionID_1st;

        FP_PRECISION *cur_sflux;
        const FP_PRECISION *sigmaT;
        const FP_PRECISION *cur_source;
        const FP_PRECISION *cur_source_x;
        const FP_PRECISION *cur_source_y;
        const FP_PRECISION *cur_source_z;
        FP_PRECISION *cur_scalar_flux_x;
        FP_PRECISION *cur_scalar_flux_y;
        FP_PRECISION *cur_scalar_flux_z;

        buffer_vector.bufferBlock.address(buffer_vector.block_ptr(bufferID_1st + iz), &sigmaT, &cur_source, &cur_sflux, &cur_source_x, &cur_source_y, &cur_source_z, &cur_scalar_flux_x, &cur_scalar_flux_y, &cur_scalar_flux_z);

        FP_PRECISION direction[3] = {-cos_phi * sin_theta, -sin_phi * sin_theta, -cos_theta};
        FP_PRECISION position[3] = {seg._starting_position[0] - direction[0] * seg._length,
                              seg._starting_position[1] - direction[1] * seg._length,
                              seg._starting_position[2] - direction[2] * seg._length};

        if constexpr (!is_padded)
          mocsimd::tallyLSScalarFlux3D(_num_groups, seg._length, weight, direction, position, sigmaT, cur_source, cur_source_x, cur_source_y, cur_source_z, cur_sflux, cur_scalar_flux_x, cur_scalar_flux_y, cur_scalar_flux_z, &_boundary_flux(seg._track_idx, 1, 0));
        else
          mocsimd::tallyLSScalarFlux3D_VE(num_group_padding, seg._length, weight, direction, position, sigmaT, cur_source, cur_source_x, cur_source_y, cur_source_z, cur_sflux, cur_scalar_flux_x, cur_scalar_flux_y, cur_scalar_flux_z, &_boundary_flux(seg._track_idx, 1, 0));
      }
    }
  }

} // namespace mocrtba