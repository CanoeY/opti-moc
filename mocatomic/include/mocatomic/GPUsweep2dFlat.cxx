#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <device_launch_parameters.h>
#include <thrust/device_vector.h>
#include <thrust/host_vector.h>
#include <cuda_runtime.h>
#include "mocatomic/GPUsweep2dFlat.h"
#include "mocsimd/tallyscalarflux_GPU.h"

namespace mocatomic
{
  template <typename track_flat, typename segment_2D>
  __device__ void GPUSweep2dFlat<track_flat, segment_2D>::compute(int ext_id)
  {
    const track_flat *flattened_track = track_2ds + ext_id;
    const long curr_track_id = flattened_track->track_id;
    const auto azim = flattened_track->_azim_index;

    const FP_PRECISION *weight = &weights(azim, 0);
    const FP_PRECISION *inv_sin_theta = &inv_sin_thetas(azim, 0);

    const auto segments_2D = _segments.data(ext_id);
    const auto segments_2D_length = _segments.cols(ext_id);
    int thread_id_in_grid = threadIdx.x + blockIdx.x * blockDim.x;
    const int num_groups_polar2 = _num_groups * _num_polar / 2;
    int pe = thread_id_in_grid % num_groups_polar2;
    int p = pe / _num_groups;
    int e = pe - p * _num_groups;
    for (int i = 0; i < segments_2D_length; ++i)
    {
      const auto regionID = segments_2D[i]._region_id;
      const FP_PRECISION *sigmaT = &sigma_t_at(regionID, 0);
      const FP_PRECISION *cur_source = &reduced_source_at(regionID, 0);

      // 初始化
      FP_PRECISION sflux = 0;
      // ----

      mocsimd::tallyScalarFlux2D_GPU(e, p, _num_groups, segments_2D[i]._length, weight, inv_sin_theta, cur_source, sigmaT, sflux, &boundary_flux_at(curr_track_id, 0, 0));

      // // 第一种同步办法
      // blockLock(regionID);
      // if (g < _num_groups)
      // {
      //   ptr_scalar_flux(regionID, g) += sflux_padded[g];
      // }
      // blockUnlock(regionID);
      
      // 第二种同步办法
      atomicAdd(ptr_scalar_flux(regionID, e), sflux);
    }

    for (int i = segments_2D_length - 1; i >= 0; --i)
    {
      const auto regionID = segments_2D[i]._region_id;
      const FP_PRECISION *sigmaT = &sigma_t_at(regionID, 0);
      const FP_PRECISION *cur_source = &reduced_source_at(regionID, 0);

      FP_PRECISION sflux = 0;
      // ----

      mocsimd::tallyScalarFlux2D_GPU(e, p, _num_groups, segments_2D[i]._length, weight, inv_sin_theta, cur_source, sigmaT, sflux, &boundary_flux_at(curr_track_id, 1, 0));
      // // 第一种同步办法
      // blockLock(regionID);
      // if (g < _num_groups)
      // {
      //   ptr_scalar_flux(regionID, g) += sflux_padded[g];
      // }
      // blockUnlock(regionID);

      // 第二种同步办法
      atomicAdd(ptr_scalar_flux(regionID, e), sflux);
    }
  }
} // namespace mocatomic