#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include <mocsimd/tallyscalarflux.h>
#include <mocsimd/tallyscalarflux-VE.h>

#include "mocatomic/GPUsweep2dFlat.h"

namespace mocatomic
{
  //类模板的实例化，这里生成了两个真正的类.
  //对普通类来说，类名就是类型；但是对于模板类来说，类名和类型不一样。
  template class GPUSweep2dFlat<track_flat, segment_2D>;
} // namespace mocatomic