#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <mocsimd/tallyscalarflux.h>
#include <mocsimd/tallyscalarflux-VE.h>

#include "mocrtba/sweep3dLinearOTF.h"

namespace mocrtba 
{
  template class Sweep3dLinearOTF<true, track_flat, segment_3D_linear, segment_2D, mocotf::first_track_3D>;
  template class Sweep3dLinearOTF<false, track_flat, segment_3D_linear, segment_2D, mocotf::first_track_3D>;
} // namespace mocrtba 