#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <mocsimd/tallyscalarflux.h>
#include <mocsimd/tallyscalarflux-VE.h>

#include "mocrtba/sweep2dFlat.h"
namespace mocrtba
{
  template <bool is_padded, typename track_flat, typename segment_2D>
  void Sweep2dFlat<is_padded, track_flat, segment_2D>::storeData(const std::vector<unsigned> &trace_index)
  {
    omp_set_lock(&FSR_locks[0]);
    for (unsigned bufferID = 0; bufferID < trace_index.size(); ++bufferID)
    {
      FP_PRECISION *ptr_block = buffer_vector.block_ptr(bufferID);
      const auto regionID = trace_index.at(bufferID);
      if constexpr (!is_padded)
        buffer_vector.bufferBlock.store_data(ptr_block, &_scalar_flux(regionID, 0));
      else
        buffer_vector.bufferBlock.store_data(ptr_block, &_scalar_flux(regionID, 0), _num_groups);
    }
    omp_unset_lock(&FSR_locks[0]);
  }

  template <bool is_padded, typename track_flat, typename segment_2D>
  void Sweep2dFlat<is_padded, track_flat, segment_2D>::loadData(const std::vector<unsigned> &trace_index)
  {
    for (unsigned bufferID = 0; bufferID < trace_index.size(); ++bufferID)
    {
      FP_PRECISION *ptr_block = buffer_vector.block_ptr(bufferID);
      const auto regionID = trace_index.at(bufferID);
      if constexpr (!is_padded)
        buffer_vector.bufferBlock.load_data(ptr_block, &_sigma_t(regionID, 0), &_reduced_sources(regionID, 0));
      else
        buffer_vector.bufferBlock.load_data(ptr_block, &_sigma_t(regionID, 0), &_reduced_sources(regionID, 0), _num_groups);
    }
  }

  template <bool is_padded, typename track_flat, typename segment_2D>
  void Sweep2dFlat<is_padded, track_flat, segment_2D>::compute(int ext_id)
  {  
    const track_flat *flattened_track = &track_2ds[ext_id];
    const long curr_track_id = flattened_track->track_id;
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
    compute_inline(ext_id, azim, curr_track_id);
  }

  template <bool is_padded, typename track_flat, typename segment_2D>
  void Sweep2dFlat<is_padded, track_flat, segment_2D>::compute_inline(int ext_id, int azim, long curr_track_id)
  {
    const FP_PRECISION *weight = &weights(azim, 0);
    const FP_PRECISION *inv_sin_theta = &inv_sin_thetas(azim, 0);

    constexpr int vec_length = VPUByte / sizeof(FP_PRECISION);
    const int num_group_padding = ((_num_groups + vec_length - 1) / vec_length) * vec_length;

    const auto &segments_2D = _segments[ext_id];
    for (auto beg = segments_2D.begin(); beg != segments_2D.end(); ++beg)
    {
      FP_PRECISION *cur_sflux;
      const FP_PRECISION *sigmaT;
      const FP_PRECISION *cur_source;
      const auto bufferID = (beg->slotIndex & ~(STORE_AM | LOAD_AM | MARK_INDEX));
      buffer_vector.bufferBlock.address(buffer_vector.block_ptr(bufferID), &sigmaT, &cur_source, &cur_sflux);

      if constexpr (!is_padded)
        mocsimd::tallyScalarFlux2D(_num_groups, _num_polar, beg->_length, weight, inv_sin_theta, cur_source, sigmaT, cur_sflux, &_boundary_flux(curr_track_id, 0, 0));
      else
        mocsimd::tallyScalarFlux2D_VE(num_group_padding, _num_polar, beg->_length, weight, inv_sin_theta, cur_source, sigmaT, cur_sflux, &_boundary_flux(curr_track_id, 0, 0));
    }

    for (auto rbeg = segments_2D.rbegin(); rbeg != segments_2D.rend(); ++rbeg)
    {
      FP_PRECISION *cur_sflux;
      const FP_PRECISION *sigmaT;
      const FP_PRECISION *cur_source;
      const auto bufferID = (rbeg->slotIndex & ~(STORE_AM | LOAD_AM | MARK_INDEX));
      buffer_vector.bufferBlock.address(buffer_vector.block_ptr(bufferID), &sigmaT, &cur_source, &cur_sflux);

      if constexpr (!is_padded)
        mocsimd::tallyScalarFlux2D(_num_groups, _num_polar, rbeg->_length, weight, inv_sin_theta, cur_source, sigmaT, cur_sflux, &_boundary_flux(curr_track_id, 1, 0));
      else
        mocsimd::tallyScalarFlux2D_VE(num_group_padding, _num_polar, rbeg->_length, weight, inv_sin_theta, cur_source, sigmaT, cur_sflux, &_boundary_flux(curr_track_id, 1, 0));
    }
  }

} // namespace mocrtba