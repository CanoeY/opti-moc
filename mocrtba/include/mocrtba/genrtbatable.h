#ifndef MOCRTBA_GENCISBTABLE_H
#define MOCRTBA_GENCISBTABLE_H

#include <vector>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include "trackinfo.h"
namespace mocrtba
{
  constexpr unsigned LOAD_AM = (1 << (sizeof(unsigned) * 8 - 2)); // keep it negative
  constexpr unsigned STORE_AM = (1 << (sizeof(unsigned) * 8 - 3));
  constexpr unsigned MARK_INDEX = (1 << (sizeof(unsigned) * 8 - 1));

  template <typename segment_2D_CMFD>
  void set_difference(segment_2D_CMFD *first1, segment_2D_CMFD *last1,
                      segment_2D_CMFD *first2, segment_2D_CMFD *last2,
                      std::vector<unsigned> &trace_indexes)
  {
    std::vector<unsigned> index1(last1 - first1);
    int s = 0;
    for (auto it = first1; it != last1; ++it, ++s)
      index1[s] = s;
    std::stable_sort(index1.begin(), index1.end(),
                     [&](auto &a, auto &b)
                     {
                       return (first1 + a)->_region_id < (first1 + b)->_region_id;
                     });
    std::vector<unsigned> index2(last2 - first2);
    s = 0;
    for (auto it = first2; it != last2; ++it, ++s)
      index2[s] = s;
    std::stable_sort(index2.begin(), index2.end(),
                     [&](auto &a, auto &b)
                     {
                       return (first2 + a)->_region_id < (first2 + b)->_region_id;
                     });

    // 保存初始指针
    segment_2D_CMFD *const segment_2d_1 = first1;
    segment_2D_CMFD *const segment_2d_2 = first2;

    auto it_idx1 = index1.begin();
    auto it_idx2 = index2.begin();

    unsigned pre_id_node_2 = UINT32_MAX;
    unsigned pre_idx_node_2 = UINT32_MAX;

    // 保证1链结尾。
    while (first1 != last1)
    {
      // 如果2链结尾，1链还未结尾
      if (first2 == last2)
      {
        while (first1 != last1)
        {
          auto idx_1 = *it_idx1;

          // 最后一个未使用空间index与当前释放的空间index不一致时，新增到未使用空间的结尾
          ++first1; // 1链自增
          ++it_idx1;
        }
        break;
      }

      auto idx_1 = *it_idx1;
      auto idx_2 = *it_idx2; // >= 0
      auto id_1 = segment_2d_1[idx_1]._region_id;
      auto id_2 = segment_2d_2[idx_2]._region_id;

      // 如果1链当前region_id小于2链当前region_id, 释放1链当前占用idx空间
      if (id_1 < id_2)
      {
        ++first1; // 1链自增
        ++it_idx1;
      }
      else if (id_1 == id_2) // 1链==2链，保留1链分配内存空间并重用其数据
      {
        // hthread_printf("%ld\n", idx_2);
        segment_2d_2[idx_2].slotIndex = segment_2d_1[idx_1].slotIndex & ~(STORE_AM | LOAD_AM | MARK_INDEX); // 重用内存 // > 0
        pre_idx_node_2 = idx_2;
        pre_id_node_2 = id_2;
        ++first1; // 1链自增
        ++it_idx1;
      }
      else // 1链>2链，保留1链分配内存空间并重用其数据
      {
        // 链2当前region_id == 上一次region_id, 不非配内存
        // 而是指向上一次下标（非正整数作区分），以便之后指向上一次分配的内存idx。
        if (pre_idx_node_2 != idx_2)
        {
          if (id_2 == pre_id_node_2)
            segment_2d_2[idx_2].slotIndex = pre_idx_node_2 | MARK_INDEX;
          else // 链2当前region_id == 上一次region_id, 配内存，并且更新pre_idx和id，以便之后的引用
          {
            segment_2d_2[idx_2].slotIndex = UINT32_MAX; // INT64_MAX表示需要从空闲处分配内存。
            pre_idx_node_2 = idx_2;
            pre_id_node_2 = id_2;
          }
        }

        ++first2;
        ++it_idx2;
      }
    }

    for (; first2 != last2; ++first2, ++it_idx2)
    {
      auto idx_2 = *it_idx2;
      auto id_2 = segment_2d_2[idx_2]._region_id;

      // 链2当前region_id == 上一次region_id, 不非配内存
      // 而是指向上一次下标（非正整数作区分），以便之后指向上一次分配的内存idx。
      if (pre_idx_node_2 != idx_2)
      {
        if (id_2 == pre_id_node_2)
          segment_2d_2[idx_2].slotIndex = pre_idx_node_2 | MARK_INDEX;
        else // 链2当前region_id == 上一次region_id, 配内存，并且更新pre_idx和id，以便之后的引用
        {
          segment_2d_2[idx_2].slotIndex = UINT32_MAX; // INT64_MAX表示需要从空闲处分配内存。
          pre_idx_node_2 = idx_2;
          pre_id_node_2 = id_2;
        }
      }
    }

    for (auto s = 0; s < last2 - segment_2d_2; ++s)
    {
      if (segment_2d_2[s].slotIndex == UINT32_MAX)
      {
        trace_indexes.push_back(segment_2d_2[s]._region_id);
        segment_2d_2[s].slotIndex = trace_indexes.size() - 1; // 分配空闲的空间，负数表示数据待load, am_unused_s[(head++) & mask] > 0
      }
      else if (segment_2d_2[s].slotIndex & MARK_INDEX)
      {
        segment_2d_2[s].slotIndex = segment_2d_2[segment_2d_2[s].slotIndex & (~MARK_INDEX)].slotIndex;
      }
    }
  }

  // ext_id_begin: ext_id_index[tid]
  // ext_id_end: ext_id_index[tid + 1]
  template <typename segment_2D_CMFD, typename track_flat>
  std::vector<std::vector<unsigned>> genDataAccessTable(int ext_id_begin, int ext_id_end, std::vector<std::vector<segment_2D_CMFD>> &segments, const std::vector<track_flat> &track_2ds)
  {
    std::vector<std::vector<unsigned>> result;
    std::vector<unsigned> trace_indices;
    segment_2D_CMFD *prev_beg = nullptr, *prev_end = nullptr;
    int prev_azim = -1;

    for (int ext_id = ext_id_begin; ext_id < ext_id_end; ++ext_id)
    {
      const auto &track = track_2ds[ext_id];
      const int curr_azim = track._azim_index;

      if (curr_azim != prev_azim && prev_azim != -1)
      {
        result.push_back(trace_indices);
        trace_indices.clear();
      }
      prev_azim = curr_azim;

      // previous vs current
      auto curr_beg = segments[ext_id].data();
      auto curr_end = curr_beg + segments[ext_id].size();
      set_difference(prev_beg, prev_end, curr_beg, curr_end, trace_indices);
      prev_beg = curr_beg;
      prev_end = curr_end;
    }

    set_difference(prev_beg, prev_end, (segment_2D_CMFD *)nullptr, (segment_2D_CMFD *)nullptr, trace_indices);
    result.push_back(trace_indices);
    return result;
  }
}

#endif // MOCRTBA_GENCISBTABLE_H