#ifndef MOC2DCPU_MOC2DLSSOLVER_CP_H
#define MOC2DCPU_MOC2DLSSOLVER_CP_H

#include "trackinfo.h"
#include "MOC2DLSSolver.h"
#include "grouptiling.h"

namespace moc2dcpu
{
  class MOC2DLSSolverCP : public MOC2DLSSolver<segment_2D_linear, track_flat>
  {
  private:
    bool is_initialized{false};
  protected:
    template <bool is_padded>
    void loopOverTrack2Ds();
    void transportSweep() override;
    long get_buffer_bytes();
    std::vector<int> ext_id_index;
    unsigned max_num_2D_segment{0};
    GroupTiling grouptiling;
  public:
    void initialize();
    long getCapacityBytes() override;

    MOC2DLSSolverCP(openmoc::TrackGenerator *track_generator, bool is_padded);
    ~MOC2DLSSolverCP() override;
  };
}

#endif // MOC2DCPU_MOC2DSOLVER_CP_H
