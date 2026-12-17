#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <mocsimd/tallyscalarflux.h>
#include <mocsimd/tallyscalarflux-VE.h>

#include "moctls/sweep3dFlatOTF.h"
namespace moctls
{
  template class Sweep3dFlatOTF<true, track_flat, segment_3D, segment_2D, mocotf::first_track_3D>;
  template class Sweep3dFlatOTF<false, track_flat, segment_3D, segment_2D, mocotf::first_track_3D>;
} // namespace moctls