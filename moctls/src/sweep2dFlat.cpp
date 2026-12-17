#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <mocsimd/tallyscalarflux.h>
#include <mocsimd/tallyscalarflux-VE.h>

#include "moctls/sweep2dFlat.h"
namespace moctls
{
  template class Sweep2dFlat<true, track_flat, segment_2D>;
  template class Sweep2dFlat<false, track_flat, segment_2D>;
} // namespace moctls