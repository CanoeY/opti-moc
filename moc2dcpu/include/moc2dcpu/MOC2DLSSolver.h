#ifndef MOC2DCPU_MOC2DLSSOLVER_H
#define MOC2DCPU_MOC2DLSSOLVER_H

#include <omp.h>
#include <cassert>
#include <openmoc/CPULSSolver.h>
#include <xtensor/xtensor.hpp>

#ifdef PAPI_PROFILE
#include <papi.h>
#endif

namespace moc2dcpu
{  
  template<typename segment_2D, typename track_flat>
  class MOC2DLSSolver : public openmoc::CPULSSolver
  {
  protected:
    void initialize();
    std::vector<std::vector<int>> handle_noatomic_partition(FP_PRECISION *partition_efficiency);
    std::vector<int> handle_partition(FP_PRECISION *partition_efficiency, FP_PRECISION *load_imbalance);
    void clone_track(openmoc::Track* track_h, track_flat* track_d, std::vector<segment_2D> &segment_buffer);
    void initializeFSRs() override;
    void handle_reflective_periodic_bc();
    std::vector<int> gen_partition_info(int num_2D_tracks, long total_num_seg, int _num_threads, unsigned *num_seg_per_track2d);

    std::vector<track_flat> track_2ds; // 2D tracks的信息
    xt::xtensor<FP_PRECISION, 2> weights;
    xt::xtensor<FP_PRECISION, 2> inv_sin_thetas;
    std::vector<FP_PRECISION> cos_phis;
    std::vector<FP_PRECISION> sin_phis;
    xt::xtensor<FP_PRECISION, 2> _sigma_t; // (num_FSRs, num_groups)
    std::vector<std::vector<segment_2D>> _mt3k_segments; //

    bool is_padded{true};

#ifdef PAPI_PROFILE
    // PAPI counters
#endif

  public:
    MOC2DLSSolver(openmoc::TrackGenerator *track_generator, bool is_padded);
    void printOptiReport();
    virtual long getCapacityBytes();

    virtual ~MOC2DLSSolver() = default;
  };
}

#include "MOC2DLSSolver.cxx"

#endif // MOC2DSOLVER_H
