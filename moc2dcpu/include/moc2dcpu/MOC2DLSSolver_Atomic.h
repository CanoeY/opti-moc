#ifndef MOC2DCPU_MOC2DLSSOLVER_ATOMIC_H
#define MOC2DCPU_MOC2DLSSOLVER_ATOMIC_H

#include "trackinfo.h"
#include "MOC2DLSSolver.h"

namespace moc2dcpu
{
  class MOC2DLSSolverAtomic : public MOC2DLSSolver<segment_2D_linear, track_flat>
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
    MOC2DLSSolverAtomic(openmoc::TrackGenerator *track_generator, bool is_padded);
    virtual ~MOC2DLSSolverAtomic() = default;
  };
}

#endif // MOC2DCPU_MOC2DSOLVER_ATOMIC_H
