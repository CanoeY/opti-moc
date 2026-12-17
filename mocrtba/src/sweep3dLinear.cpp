#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <mocsimd/tallyscalarflux.h>
#include <mocsimd/tallyscalarflux-VE.h>

#include "mocrtba/sweep3dLinear.h"
#include "mocrtba/trackinfo.h"

namespace mocrtba
{
  template class Sweep3dLinear<true, track_flat, segment_3D_linear, segment_2D>;
  template class Sweep3dLinear<false, track_flat, segment_3D_linear, segment_2D>;
} // namespace mocrtba