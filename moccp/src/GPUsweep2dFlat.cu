#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <mocsimd/tallyscalarflux.h>
#include <mocsimd/tallyscalarflux-VE.h>

#include "moccp/GPUsweep2dFlat.h"
namespace moccp
{
  template class GPUSweep2dFlat<track_flat, segment_2D>;
} // namespace moccp