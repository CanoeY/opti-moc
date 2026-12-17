#ifndef MOCCP_SWEEP2DLINEAR_H
#define MOCCP_SWEEP2DLINEAR_H

#include <vector>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <omp.h>
#include <variant>
#include <type_traits>
#include <xtensor/xadapt.hpp>
#include <moccp/gencptable.h>
#include "buffer.h"
#include "trackinfo.h"

namespace moccp
{
  template <bool is_padded, typename track_flat, typename segment_2D>
  class Sweep2dLinear
  {
  public:
    using BufferBlock = typename std::conditional<is_padded,
                                                  BufferBlockLinear_Padded<true>, // 若 is_padded 为 true 时选择的类型
                                                  BufferBlockLinear<true>         // 若 is_padded 为 false 时选择的类型
                                                  >::type;
    Sweep2dLinear(int num_groups, int group_stride, int num_polar, int _fluxes_per_track, int max_num_2D_segment, const xt::xtensor<FP_PRECISION, 2> &weights, const xt::xtensor<FP_PRECISION, 2> &inv_sin_thetas, const std::vector<FP_PRECISION> &cos_phis, const std::vector<FP_PRECISION> &sin_phis, FP_PRECISION *scalar_flux, FP_PRECISION *scalar_flux_xyz, FP_PRECISION *sigma_t, FP_PRECISION *reduced_sources, FP_PRECISION *reduced_sources_xyz, float *boundary_flux, omp_lock_t *FSR_locks, track_flat *track_2ds, const std::vector<std::vector<segment_2D>> &segments)
        : _num_groups(num_groups), group_stride(group_stride), _num_polar(num_polar), _fluxes_per_track(_fluxes_per_track), weights(weights), inv_sin_thetas(inv_sin_thetas), cos_phis(cos_phis), sin_phis(sin_phis), pscalar_flux(scalar_flux), pscalar_flux_xyz(scalar_flux_xyz), psigma_t(sigma_t), preduced_sources(reduced_sources), preduced_sources_xyz(reduced_sources_xyz), pboundary_flux(boundary_flux), FSR_locks(FSR_locks), track_2ds(track_2ds), _segments(segments), buffer_vector(BufferBlock(num_groups), max_num_2D_segment)
    {
    }
    void compute(int ext_id);

    long buffer_bytes() const { return buffer_vector.bytes(); }

  private:
    const std::vector<FP_PRECISION> &cos_phis;
    const std::vector<FP_PRECISION> &sin_phis;
    FP_PRECISION *pscalar_flux_xyz;
    inline long flux_index(long r, int e) const { return r * static_cast<long>(group_stride) + e; }
    inline long moment_index(long r, int e, int x) const { return r * static_cast<long>(group_stride) * 3L + x * static_cast<long>(group_stride) + e; }
    inline FP_PRECISION &_scalar_flux_xyz(long r, int e, int x) { return pscalar_flux_xyz[moment_index(r, e, x)]; }
    FP_PRECISION *preduced_sources_xyz;
    inline FP_PRECISION &_reduced_sources_xyz(long r, int e, int x) { return preduced_sources_xyz[moment_index(r, e, x)]; }

  private:
    const int _num_groups;
    const int group_stride;
    const int _num_polar;
    const int _fluxes_per_track;
    const xt::xtensor<FP_PRECISION, 2> &weights; // (num_azim, num_polar)
    const xt::xtensor<FP_PRECISION, 2> &inv_sin_thetas;
    // xt::xtensor_pointer<FP_PRECISION, 2> _scalar_flux;     // (num_FSRs, num_groups)
    FP_PRECISION *pscalar_flux;
    inline FP_PRECISION &_scalar_flux(long i, int j) { return pscalar_flux[flux_index(i, j)]; }
    // xt::xtensor_pointer<FP_PRECISION, 2> _sigma_t;         // (num_FSRs, num_groups)
    FP_PRECISION *psigma_t;
    inline FP_PRECISION &_sigma_t(long i, int j) { return psigma_t[flux_index(i, j)]; }
    // xt::xtensor_pointer<FP_PRECISION, 2> _reduced_sources; // (num_FSRs, num_groups)
    FP_PRECISION *preduced_sources;
    inline FP_PRECISION &_reduced_sources(long i, int j) { return preduced_sources[flux_index(i, j)]; }
    // xt::xtensor_pointer<float, 3> _boundary_flux;    // (num_tracks, 2, fluxes_per_track)
    float *pboundary_flux;
    inline float &_boundary_flux(int i, int j, int pe) { return pboundary_flux[i * 2 * _fluxes_per_track + j * _fluxes_per_track + pe]; }
    /** OpenMP mutual exclusion locks for atomic FSR scalar flux updates */
    // xt::xtensor_pointer<omp_lock_t, 1> _FSR_locks; // (num_FSRs)
    omp_lock_t *FSR_locks;
    // xt::xtensor_pointer<track_flat, 1> track_2ds;
    track_flat *track_2ds;
    const std::vector<std::vector<segment_2D>> &_segments; //
    BufferBlockVector<BufferBlock> buffer_vector;
  };
}

#include "sweep2dLinear.cxx"

#endif // GEN_DATA_ACCESS_TABLE_H
