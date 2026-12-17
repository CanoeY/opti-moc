#ifndef MOC2DCPU_MOC2DLSSOLVER_RACEFREE_H
#define MOC2DCPU_MOC2DLSSOLVER_RACEFREE_H

#include "trackinfo.h"
#include "MOC2DLSSolver.h"
#include "trackinfo.h"

namespace moc2dcpu
{
  class MOC2DLSSolverRaceFree : public MOC2DLSSolver<segment_2D_linear, track_flat>
  {
  private:
    bool is_initialized{false};
  protected:
    template <bool is_padded>
    void loopOverTrack2Ds();
    void transportSweep() override;
    void initialize();
    std::vector<std::vector<int>> ext_id_indexes;
  public:
    MOC2DLSSolverRaceFree(openmoc::TrackGenerator *track_generator, bool is_padded);
    virtual ~MOC2DLSSolverRaceFree() = default;
  };
}

#endif // MOC2DCPU_MOC2DSOLVER_TLS_H
