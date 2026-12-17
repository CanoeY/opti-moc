#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <device_launch_parameters.h>
#include <thrust/device_vector.h>
#include <thrust/host_vector.h>
#include <cuda_runtime.h>
#include "moccp/GPUsweep2dFlat.h"
#include "mocsimd/tallyscalarflux_GPU.h"
#include <mocsimd/tallyscalarflux-VE.h>

namespace moccp
{
  template <typename track_flat, typename segment_2D>
  __device__ void GPUSweep2dFlat<track_flat, segment_2D>::compute(int ext_id)
  {
    const track_flat *flattened_track = track_2ds + ext_id;
    const long curr_track_id = flattened_track->track_id;
    const auto azim = flattened_track->_azim_index;
    const FP_PRECISION *weight = &weights(azim, 0);
    const FP_PRECISION *inv_sin_theta = &inv_sin_thetas(azim, 0);

    const int thread_id_in_grid = threadIdx.x + blockIdx.x * blockDim.x;
    const int num_groups_polar2 = _num_groups * _num_polar / 2;
    const int pe = thread_id_in_grid % num_groups_polar2;
    const int p = pe / _num_groups;
    const int e = pe - p * _num_groups;

    auto &&segments_2D = _segments.data(ext_id);

    auto beg = &(segments_2D[0]);
    auto end = beg + flattened_track->_num_segments;
    for (; beg != end;)
    {
      const auto slotIndex = beg->slotIndex;
      const auto bufferID = (slotIndex & ~(STORE_AM | LOAD_AM | MARK_INDEX));
      const auto regionID = beg->_region_id;
      if ((slotIndex & LOAD_AM))
      {
        buffer_vector.bufferBlock.load_data(buffer_vector.block_ptr(bufferID), &sigma_t_at(regionID, 0), &reduced_source_at(regionID, 0));
      }

      auto seg = *beg;
      ++beg;

      FP_PRECISION *cur_sflux;
      const FP_PRECISION *sigmaT;
      const FP_PRECISION *cur_source;

      buffer_vector.bufferBlock.address(buffer_vector.block_ptr(bufferID), &sigmaT, &cur_source, &cur_sflux);

      mocsimd::tallyScalarFlux2D_GPU(e, p, _num_groups, seg._length, weight, inv_sin_theta, cur_source, sigmaT, cur_sflux[e], &boundary_flux_at(curr_track_id, 0, 0));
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
      buffer_vector.bufferBlock.address(buffer_vector.block_ptr(bufferID), &sigmaT, &cur_source, &cur_sflux);

      mocsimd::tallyScalarFlux2D_GPU(e, p, _num_groups, seg._length, weight, inv_sin_theta, cur_source, sigmaT, cur_sflux[e], &boundary_flux_at(curr_track_id, 1, 0));
      if ((slotIndex & STORE_AM))
      {
        buffer_vector.bufferBlock.atomic_store_data(e, buffer_vector.block_ptr(bufferID), ptr_scalar_flux(regionID, 0));
      }
    }
  }

} // namespace moccp