#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <mocsimd/tallyscalarflux.h>
#include <mocsimd/tallyscalarflux-VE.h>

#include "mocatomic/sweep2dLinear.h"

namespace mocatomic
{
  template class Sweep2dLinear<true, track_flat, segment_2D_linear>;
  template class Sweep2dLinear<false, track_flat, segment_2D_linear>;
} // namespace mocatomic 