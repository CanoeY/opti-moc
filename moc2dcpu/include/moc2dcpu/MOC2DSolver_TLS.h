#ifndef MOC2DCPU_MOC2DSOLVER_TLS_H
#define MOC2DCPU_MOC2DSOLVER_TLS_H

#include "trackinfo.h"
#include "MOC2DSolver.h"
#include "trackinfo.h"

namespace moc2dcpu
{
  class MOC2DSolverTLS : public MOC2DSolver<segment_2D, track_flat>
  {
  private:
    bool is_initialized{false};
    std::vector<FP_PRECISION *> sflux_tls;
  protected:
    template <bool is_padded>
    void loopOverTrack2Ds();
    void transportSweep() override;
    void initializeFluxArrays() override;
    void flattenFSRFluxes(FP_PRECISION value) override;
    void initialize();
    std::vector<int> ext_id_index;
  public:
    MOC2DSolverTLS(openmoc::TrackGenerator *track_generator, bool is_padded);
    virtual ~MOC2DSolverTLS() override;
    long getCapacityBytes() override;
  };
}

#endif // MOC2DCPU_MOC2DSOLVER_TLS_H
