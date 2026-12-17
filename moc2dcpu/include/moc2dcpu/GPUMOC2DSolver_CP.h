#ifndef MOC2DCPU_GPUMOC2DSOLVER_CP_H
#define MOC2DCPU_GPUMOC2DSOLVER_CP_H

#include "trackinfo.h"
#include "GPUMOC2DSolver.h"
#include "grouptiling.h"

namespace moc2dcpu
{
  class GPUMOC2DSolverCP : public GPUMOC2DSolver<segment_2D, track_flat>
  {
  private:
    bool is_initialized{false};
  protected:
    void loopOverTrack2Ds();
    void transportSweep() override;
    long get_buffer_bytes();
    std::vector<int> ext_id_index;
    unsigned max_num_2D_segment{0};
    GroupTiling grouptiling;
  public:
    void initialize();
    long getCapacityBytes() override;

    GPUMOC2DSolverCP(openmoc::TrackGenerator *track_generator, bool is_padded);
    ~GPUMOC2DSolverCP() override;
  };
}

#endif // MOC2DCPU_MOC2DSOLVER_CP_H
