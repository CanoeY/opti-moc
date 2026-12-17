#ifndef MOC2DCPU_GPUMOC2DSOLVER_ATOMIC_H
#define MOC2DCPU_GPUMOC2DSOLVER_ATOMIC_H

#include "trackinfo.h"
#include "GPUMOC2DSolver.h"

namespace moc2dcpu
{
  enum GPUShedule{KernelPersistentShedule, KernelMaxThreadsPerBlock, KernelPolarGroupThread};
  class GPUMOC2DSolverAtomic : public GPUMOC2DSolver<segment_2D, track_flat>
  {
  private:
    bool is_initialized{false};
    int* ext_id_index_device{nullptr};
    GPUShedule shedule{KernelPolarGroupThread};
  protected:
    void loopOverTrack2Ds();
    void transportSweep() override;
    void initialize();
    std::vector<int> ext_id_index;
  public:
    GPUMOC2DSolverAtomic(openmoc::TrackGenerator *track_generator, bool is_padded, GPUShedule shedule);
    virtual ~GPUMOC2DSolverAtomic();
  };
}

#endif // MOC2DCPU_MOC2DSOLVER_CISB_H
