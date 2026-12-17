#ifndef MOC2DCPU_MOC2DSOLVER_RTBA_H
#define MOC2DCPU_MOC2DSOLVER_RTBA_H

#include "trackinfo.h"
#include "MOC2DSolver.h"

namespace moc2dcpu
{
  class MOC2DSolverRTBA : public MOC2DSolver<segment_2D, track_flat>
  {
  private:
    bool is_initialized{false};
    long buffer_bytes{0};
  protected:
    template <bool is_padded>
    void loopOverTrack2Ds();
    void transportSweep() override;
    void initialize();
    std::vector<int> ext_id_index;
    std::vector<std::vector<std::vector<unsigned>>> trace_indices;
  public:
    MOC2DSolverRTBA(openmoc::TrackGenerator *track_generator, bool is_padded);
    virtual ~MOC2DSolverRTBA() = default;
    long getCapacityBytes() override;
  };
}

#endif // MOC2DCPU_MOC2DSOLVER_RTBA_H
