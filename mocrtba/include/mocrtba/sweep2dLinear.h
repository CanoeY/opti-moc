#ifndef MOCRTBA_SWEEP2DLINEAR_H
#define MOCRTBA_SWEEP2DLINEAR_H

#include <vector>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <omp.h>
#include <variant>
#include <type_traits>
#include <xtensor/xadapt.hpp>
#include "genrtbatable.h"
#include "buffer.h"
#include "trackinfo.h"

namespace mocrtba
{
  template <bool is_padded, typename track_flat, typename segment_2D>
  class Sweep2dLinear
  {
  public:
    using BufferBlock = typename std::conditional<is_padded,
                                                  BufferBlockLinear_Padded<true>, // 若 is_padded 为 true 时选择的类型
                                                  BufferBlockLinear<true>         // 若 is_padded 为 false 时选择的类型
                                                  >::type;
    Sweep2dLinear(int num_groups, int num_polar, int _fluxes_per_track, int _num_FSRs, const xt::xtensor<FP_PRECISION, 2> &weights, const xt::xtensor<FP_PRECISION, 2> &inv_sin_thetas, const std::vector<FP_PRECISION> &cos_phis, const std::vector<FP_PRECISION> &sin_phis, FP_PRECISION *scalar_flux, FP_PRECISION *scalar_flux_xyz, FP_PRECISION *sigma_t, FP_PRECISION *reduced_sources, FP_PRECISION *reduced_sources_xyz, float *boundary_flux, omp_lock_t *FSR_locks, track_flat *track_2ds, const std::vector<std::vector<segment_2D>> &segments, const std::vector<std::vector<unsigned>> &trace_indexes)
        : _num_groups(num_groups), _num_polar(num_polar), _fluxes_per_track(_fluxes_per_track), weights(weights), inv_sin_thetas(inv_sin_thetas), cos_phis(cos_phis), sin_phis(sin_phis), scalar_flux(scalar_flux), scalar_flux_xyz(scalar_flux_xyz), sigma_t(sigma_t), reduced_sources(reduced_sources), reduced_sources_xyz(reduced_sources_xyz), boundary_flux(boundary_flux), FSR_locks(FSR_locks), track_2ds(track_2ds), _segments(segments), buffer_vector(BufferBlock(num_groups), _num_FSRs), cur_trace_index(trace_indexes.data())
    {
    }

    ~Sweep2dLinear()
    {
      if (prev_trace_index)
        storeData(*prev_trace_index);
    }

    void compute(int ext_id);

    long buffer_bytes() const { return buffer_vector.bytes(); }

  protected:
    void compute_inline(int ext_id, int azim, long curr_track_id);
    void storeData(const std::vector<unsigned> &trace_index);
    void loadData(const std::vector<unsigned> &trace_index);

  private:
    const std::vector<FP_PRECISION> &cos_phis;
    const std::vector<FP_PRECISION> &sin_phis;
    FP_PRECISION *scalar_flux_xyz;
    inline long flux_index(long r, int e) const { return r * static_cast<long>(_num_groups) + e; }
    inline long moment_index(long r, int e, int x) const { return r * static_cast<long>(_num_groups) * 3L + x * static_cast<long>(_num_groups) + e; }
    inline FP_PRECISION &_scalar_flux_xyz(long r, int e, int x) { return scalar_flux_xyz[moment_index(r, e, x)]; }
    FP_PRECISION *reduced_sources_xyz;
    inline FP_PRECISION &_reduced_sources_xyz(long r, int e, int x) { return reduced_sources_xyz[moment_index(r, e, x)]; }

  private:
    int _num_groups;
    int _num_polar;
    int _fluxes_per_track;
    const xt::xtensor<FP_PRECISION, 2> &weights; // (num_azim, num_polar)
    const xt::xtensor<FP_PRECISION, 2> &inv_sin_thetas;
    // xt::xtensor_pointer<FP_PRECISION, 2> _scalar_flux;     // (num_FSRs, num_groups)
    FP_PRECISION *scalar_flux;
    inline FP_PRECISION &_scalar_flux(long i, int j) { return scalar_flux[flux_index(i, j)]; }
    // xt::xtensor_pointer<FP_PRECISION, 2> _sigma_t;         // (num_FSRs, num_groups)
    FP_PRECISION *sigma_t;
    inline FP_PRECISION &_sigma_t(long i, int j) { return sigma_t[flux_index(i, j)]; }
    // xt::xtensor_pointer<FP_PRECISION, 2> _reduced_sources; // (num_FSRs, num_groups)
    FP_PRECISION *reduced_sources;
    inline FP_PRECISION &_reduced_sources(long i, int j) { return reduced_sources[flux_index(i, j)]; }
    // xt::xtensor_pointer<float, 3> _boundary_flux;    // (num_tracks, 2, fluxes_per_track)
    float *boundary_flux;
    inline float &_boundary_flux(int i, int j, int pe) { return boundary_flux[i * 2 * _fluxes_per_track + j * _fluxes_per_track + pe]; }
    /** OpenMP mutual exclusion locks for atomic FSR scalar flux updates */
    // xt::xtensor_pointer<omp_lock_t, 1> _FSR_locks; // (num_FSRs)
    omp_lock_t *FSR_locks;
    // xt::xtensor_pointer<track_flat, 1> track_2ds;
    track_flat *track_2ds;
    const std::vector<std::vector<segment_2D>> &_segments; //
    BufferBlockVector<BufferBlock> buffer_vector;
  private:
    const std::vector<unsigned> *cur_trace_index{nullptr};
    const std::vector<unsigned> *prev_trace_index{nullptr};
    int prev_azim{-1};
  };
}

#include "sweep2dLinear.cxx"

#endif // GEN_DATA_ACCESS_TABLE_H
