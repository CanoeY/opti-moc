#ifndef MOC2DCPU_MOC2DSOLVER_ATOMIC_H
#define MOC2DCPU_MOC2DSOLVER_ATOMIC_H

#include "trackinfo.h"
#include "MOC2DSolver.h"

namespace moc2dcpu
{
  class MOC2DSolverAtomic : public MOC2DSolver<segment_2D, track_flat>
  {
  private:
    bool is_initialized{false};
  protected:
    template <bool is_padded>
    void loopOverTrack2Ds();
    void transportSweep() override;
    void initialize();
    std::vector<int> ext_id_index;
  public:
    MOC2DSolverAtomic(openmoc::TrackGenerator *track_generator, bool is_padded);
    virtual ~MOC2DSolverAtomic() = default;
  };
}

#endif // MOC2DCPU_MOC2DSOLVER_ATOMIC_H
