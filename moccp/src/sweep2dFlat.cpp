#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <mocsimd/tallyscalarflux.h>
#include <mocsimd/tallyscalarflux-VE.h>

#include "moccp/sweep2dFlat.h"
namespace moccp
{
  template class Sweep2dFlat<true, track_flat, segment_2D>;
  template class Sweep2dFlat<false, track_flat, segment_2D>;
} // namespace moccp