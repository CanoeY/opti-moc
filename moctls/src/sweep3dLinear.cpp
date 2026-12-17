#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <mocsimd/tallyscalarflux.h>
#include <mocsimd/tallyscalarflux-VE.h>

#include "moctls/sweep3dFlat.h"
namespace moctls
{
  template class Sweep3dFlat<true, track_flat, segment_3D, segment_2D>;
  template class Sweep3dFlat<false, track_flat, segment_3D, segment_2D>;
} // namespace moctls