#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <mocsimd/tallyscalarflux.h>
#include <mocsimd/tallyscalarflux-VE.h>

#include "mocrtba/sweep3dFlatOTF.h"
namespace mocrtba
{
  template <bool is_padded, typename track_flat, typename segment_3D, typename segment_2D, typename first_track_3D>
  void Sweep3dFlatOTF<is_padded, track_flat, segment_3D, segment_2D, first_track_3D>::storeData(const std::vector<unsigned> &trace_index)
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
          buffer_vector.bufferBlock.store_data(ptr_block, &_scalar_flux(regionID, 0));
        else
          buffer_vector.bufferBlock.store_data(ptr_block, &_scalar_flux(regionID, 0), _num_groups);
      }
    }
    omp_unset_lock(FSR_locks);
  }

  template <bool is_padded, typename track_flat, typename segment_3D, typename segment_2D, typename first_track_3D>
  void Sweep3dFlatOTF<is_padded, track_flat, segment_3D, segment_2D, first_track_3D>::loadData(const std::vector<unsigned> &trace_index)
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
          buffer_vector.bufferBlock.load_data(ptr_block, &_sigma_t(regionID, 0), &_reduced_sources(regionID, 0));
        else
          buffer_vector.bufferBlock.load_data(ptr_block, &_sigma_t(regionID, 0), &_reduced_sources(regionID, 0), _num_groups);
      }
    }
  }

  template <bool is_padded, typename track_flat, typename segment_3D, typename segment_2D, typename first_track_3D>
  void Sweep3dFlatOTF<is_padded, track_flat, segment_3D, segment_2D, first_track_3D>::compute(int ext_id)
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

  template <bool is_padded, typename track_flat, typename segment_3D, typename segment_2D, typename first_track_3D>
  void Sweep3dFlatOTF<is_padded, track_flat, segment_3D, segment_2D, first_track_3D>::compute_inline(int ext_id, int azim)
  {
    constexpr int vec_length = VPUByte / sizeof(FP_PRECISION);
    const int num_group_padding = ((_num_groups + vec_length - 1) / vec_length) * vec_length;

    int bufferID_1st;
    auto pre_forward = [&](const auto &segments_2D_) __attribute__((always_inline))
    {
      bufferID_1st = (segments_2D_.slotIndex & ~(STORE_AM | LOAD_AM | MARK_INDEX)) * num_z;
    };

    auto forward =
        [&](const segment_3D &seg, int regionID_1st, const FP_PRECISION &sin_theta, const FP_PRECISION &weight)
    {
      const int iz = seg._region_id - regionID_1st;

      FP_PRECISION *cur_sflux;
      const FP_PRECISION *sigmaT;
      const FP_PRECISION *cur_source;
      buffer_vector.bufferBlock.address(buffer_vector.block_ptr(bufferID_1st + iz), &sigmaT, &cur_source, &cur_sflux);

      if constexpr (!is_padded)
        mocsimd::tallyScalarFlux3D(_num_groups, seg._length, weight, cur_source, sigmaT, cur_sflux, &_boundary_flux(seg._track_idx, 0, 0));
      else
        mocsimd::tallyScalarFlux3D_VE(num_group_padding, seg._length, weight, cur_source, sigmaT, cur_sflux, &_boundary_flux(seg._track_idx, 0, 0));
    };

    otf.template compute<true, false, false>(ext_id, forward, pre_forward, [&](auto) {});

    auto pre_backward = [&](const auto &segments_2D_) __attribute__((always_inline))
    {
      bufferID_1st = (segments_2D_.slotIndex & ~(STORE_AM | LOAD_AM | MARK_INDEX)) * num_z;
    };

    auto backward = [&](const segment_3D &seg, int regionID_1st, const FP_PRECISION &sin_theta, const FP_PRECISION &weight) __attribute__((always_inline))
    {
      const int iz = seg._region_id - regionID_1st;
      FP_PRECISION *cur_sflux;
      const FP_PRECISION *sigmaT;
      const FP_PRECISION *cur_source;

      buffer_vector.bufferBlock.address(buffer_vector.block_ptr(bufferID_1st + iz), &sigmaT, &cur_source, &cur_sflux);

      if constexpr (!is_padded)
        mocsimd::tallyScalarFlux3D(_num_groups, seg._length, weight, cur_source, sigmaT, cur_sflux, &_boundary_flux(seg._track_idx, 1, 0));
      else
        mocsimd::tallyScalarFlux3D_VE(num_group_padding, seg._length, weight, cur_source, sigmaT, cur_sflux, &_boundary_flux(seg._track_idx, 1, 0));
    };
    otf.template compute<false, false, false>(ext_id, backward, pre_backward, [](auto) {});
  }

} // namespace mocrtba