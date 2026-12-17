#ifndef MOC2DCPU_GROUPTILING_H
#define MOC2DCPU_GROUPTILING_H

#include <openmoc/log.h>

namespace moc2dcpu
{
  struct GroupTiling
  {
    void initialize(long buffer_bytes, unsigned _num_groups, bool is_padded)
    {
      _tile_size = _num_groups;
      _tile_count = 1;
      _res_tile_size = 0;

#ifdef TOTAL_CACHE_KB
      int tmp = std::round((FP_PRECISION)buffer_bytes / (FP_PRECISION)(TOTAL_CACHE_KB * 1024));
      if (tmp >= 2)
      {
        _tile_size = _num_groups / tmp;
        // lower bound
        if (_tile_size < TILING_GROUP_SIZE_LOWER_BOUND)
          _tile_size = TILING_GROUP_SIZE_LOWER_BOUND;

        // padding
        if (is_padded)
        {
          constexpr int vec_length = VPUByte / sizeof(FP_PRECISION);
          if (TILING_GROUP_SIZE_LOWER_BOUND % vec_length != 0)
            throw std::runtime_error("TILING_GROUP_SIZE_LOWER_BOUND is not aligned with VPUByte");
          _tile_size = ((_tile_size + vec_length - 1) / vec_length) * vec_length;
        }

        _tile_count = _num_groups / _tile_size;
        _res_tile_size = _num_groups - _tile_size * _tile_count;

        if (_res_tile_size < _num_groups && _res_tile_size < std::max(_tile_size * 0.75, (FP_PRECISION)TILING_GROUP_SIZE_LOWER_BOUND))
        {
          _tile_count--;
          _res_tile_size += _tile_size;
        }
      }

      switch (tile_count())
      {
      case 0:
        throw std::runtime_error("tile_count == 0");
        break;
      case 1:
        if (tile_size(0) != _num_groups)
          throw std::runtime_error("tile_count == 1 but tile_size != num_groups");
      default:
        openmoc::log_printf(openmoc::HEADER, "TILING REPORT");
        openmoc::log_printf(openmoc::RESULT, "TOTAL_CACHE_KB: %d KB", TOTAL_CACHE_KB);
        openmoc::log_printf(openmoc::RESULT, "TILING_GROUP_SIZE_LOWER_BOUND: %d", TILING_GROUP_SIZE_LOWER_BOUND);
        openmoc::log_printf(openmoc::RESULT, "Buffer bytes: %.3f KB", buffer_bytes / 1024.0);
        openmoc::log_printf(openmoc::RESULT, "Number groups: %d", _num_groups);
        openmoc::log_printf(openmoc::RESULT, "Tile count: %u", tile_count());
        openmoc::log_printf(openmoc::RESULT, "Tile size: %u", tile_size(0));
        openmoc::log_printf(openmoc::RESULT, "Last tile size: %u", tile_size(tile_count() - 1));
        break;
      }
#endif
    }

    unsigned tile_size(unsigned i) const
    {
      return (i == _tile_count) ? _res_tile_size : _tile_size;
    }
    unsigned tile_offset(unsigned i) const
    {
      return i * _tile_size;
    }
    unsigned tile_count() const
    {
      return _res_tile_size == 0 ? _tile_count : _tile_count + 1;
    }

  private:
    unsigned _tile_size{0};
    unsigned _tile_count{0};
    unsigned _res_tile_size{0};
  };
}

#endif // MOC2DCPU_GROUPTILING_H