#ifndef MOCOTF_TRACEOTF_H
#define MOCOTF_TRACEOTF_H

#include <openmoc/TrackGenerator3D.h>
#include <openmoc/Cmfd.h>
#include "mocotf/track.h"

namespace mocotf
{
  // track_flat: 2D track
  // segment_2D_CMFD: 2D segment
  // first_track_3D: first 3D track
  template <typename track_flat, typename segment_2D_CMFD, typename first_track_3D>
  class Trace_OTF
  {
  private:
    openmoc::TrackGenerator3D *_track_generator_3D;
    openmoc::Cmfd *_cmfd{nullptr};
    openmoc::Geometry *_geometry;

    std::vector<int> _axial_mesh_lookup; // 小整数
    std::vector<int> _axial_mesh_index;  //
    std::vector<FP_PRECISION> _axial_mesh;

    std::vector<FP_PRECISION> _axial_mesh_c; // coarse mesh
    std::vector<int> _axial_mesh_c_index;

    // 2D tracks的信息
    const std::vector<std::vector<segment_2D_CMFD>> &_mt3k_segments;
    // 第一个 3D track corresponding to each 2D track and each polar angle
    const std::vector<first_track_3D> &first_tracks; // num_2d_track * num_polar
  protected:
    void initialize();

  public:
    Trace_OTF(openmoc::TrackGenerator3D *track_generator_3D,
              const std::vector<track_flat> &track_2ds,
              const std::vector<std::vector<segment_2D_CMFD>> &mt3k_segments,
              const std::vector<first_track_3D> &first_tracks)
        : _track_generator_3D(track_generator_3D),
          track_2ds(track_2ds),
          _mt3k_segments(mt3k_segments),
          first_tracks(first_tracks)
    {
      _geometry = _track_generator_3D->getGeometry();
      _cmfd = _geometry->getCmfd();

      initialize();
    }

    template <bool forward, bool hasCMFD, bool linear, typename Fun, typename PreFun, typename PostFun>
    inline __attribute__((always_inline)) void compute(int ext_id, Fun &&fun, PreFun prefunc, PostFun postfunc) const;
    const std::vector<track_flat> &track_2ds;

    int num_z{0};
  };

}

#include "mocotf/traceOTF.cxx"

#endif // MOCOTF_TRACEOTF_H
