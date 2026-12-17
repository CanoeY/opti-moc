#ifndef MOCCP_GENCPTABLE_H
#define MOCCP_GENCPTABLE_H

#include <vector>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <queue>
#include <stack>
#include <stdexcept>

namespace moccp
{
  constexpr unsigned LOAD_AM = (1 << (sizeof(unsigned) * 8 - 2)); // keep it negative
  constexpr unsigned STORE_AM = (1 << (sizeof(unsigned) * 8 - 3));
  constexpr unsigned MARK_INDEX = (1 << (sizeof(unsigned) * 8 - 1));

  template <typename T>
  class queue_s : protected std::queue<T>
  {
  public:
    unsigned top()
    {
      return std::queue<T>::front();
    }
    using std::queue<unsigned>::pop;
    using std::queue<unsigned>::push;
  };

  template <typename Segment2D, typename queue_t>
  void set_difference_cp(Segment2D * const seg1Begin, Segment2D * const seg1End,
                      Segment2D * const seg2Begin, Segment2D * const seg2End,
                      queue_t &unusedMemIndices)
  {
    // 保存原始数组指针，用于后续按下标访问
    Segment2D *const segments1 = seg1Begin;
    Segment2D *const segments2 = seg2Begin;

    // 构造下标数组，并按 _region_id 排序
    std::vector<unsigned> seg1Indices(seg1End - seg1Begin);
    std::iota(seg1Indices.begin(), seg1Indices.end(), 0);
    std::stable_sort(seg1Indices.begin(), seg1Indices.end(),
                     [&](unsigned a, unsigned b)
                     {
                       return segments1[a]._region_id < segments1[b]._region_id;
                     });

    std::vector<unsigned> seg2Indices(seg2End - seg2Begin);
    std::iota(seg2Indices.begin(), seg2Indices.end(), 0);
    std::stable_sort(seg2Indices.begin(), seg2Indices.end(),
                     [&](unsigned a, unsigned b)
                     {
                       return segments2[a]._region_id < segments2[b]._region_id;
                     });

    auto idx1It = seg1Indices.begin();
    auto idx2It = seg2Indices.begin();

    unsigned *prevReleasedIdx = NULL; // 避免重复释放
    unsigned prevSeg2Index = UINT32_MAX; // 避免重复分配
    auto pureIdx = [](unsigned idx)
    { return idx & ~(STORE_AM | LOAD_AM | MARK_INDEX); };

    // 主循环：当 seg1 尚未处理完时
    while (idx1It != seg1Indices.end())
    {
      // 若 seg2 已处理完，则将剩余 seg1 标记为待释放
      if (idx2It == seg2Indices.end())
      {
        while (idx1It != seg1Indices.end())
        {
          unsigned *curMemIdx = &segments1[*idx1It].slotIndex;
          // 若当前待释放内存下标与上次不同，则标记并更新 prevReleasedIdx，为了避免重复释放
          if (!prevReleasedIdx || pureIdx(*prevReleasedIdx) != pureIdx(*curMemIdx))
          {
            *curMemIdx |= STORE_AM;
            prevReleasedIdx = curMemIdx;
          }
          ++idx1It;
        }
        break;
      }

      const unsigned seg1Region = segments1[*idx1It]._region_id;
      const unsigned seg2Region = segments2[*idx2It]._region_id;

      if (seg1Region < seg2Region)
      {
        // seg1 当前区域小于 seg2，则标记 seg1 内存为待释放
        unsigned *curMemIdx = &segments1[*idx1It].slotIndex;
        if (!prevReleasedIdx || pureIdx(*prevReleasedIdx) != pureIdx(*curMemIdx))
        {
          *curMemIdx |= STORE_AM;
          prevReleasedIdx = curMemIdx;
        }
        ++idx1It;
      }
      else if (seg1Region == seg2Region)
      {
        // 由于两个链段所属的 region 相同，因此复用 seg1 分配的内存给 seg2
        segments2[*idx2It].slotIndex = pureIdx(segments1[*idx1It].slotIndex);
        prevSeg2Index = *idx2It;
        ++idx1It;
      }
      else // seg1Region > seg2Region
      {
        if (prevSeg2Index != *idx2It)
        {
          if (prevSeg2Index != UINT32_MAX && seg2Region == segments2[prevSeg2Index]._region_id)
            segments2[*idx2It].slotIndex = prevSeg2Index | MARK_INDEX; // 引用上一次分配的下标
          else
          {
            segments2[*idx2It].slotIndex = UINT32_MAX; // UINT32_MAX 表示需分配内存
            prevSeg2Index = *idx2It;
          }
        }
        ++idx2It;
      }
    }
    // 处理 seg2 剩余部分
    while (idx2It != seg2Indices.end())
    {
      unsigned seg2Region = segments2[*idx2It]._region_id;
      if (prevSeg2Index != *idx2It)
      {
        if (prevSeg2Index != UINT32_MAX && seg2Region == segments2[prevSeg2Index]._region_id)
          segments2[*idx2It].slotIndex = prevSeg2Index | MARK_INDEX; // 引用上一次分配的下标
        else
        {
          segments2[*idx2It].slotIndex = UINT32_MAX; // UINT32_MAX 表示需分配内存
          prevSeg2Index = *idx2It;
        }
      }
      ++idx2It;
    }

    // 反向遍历 seg1，将标记为待释放的内存下标加入未使用内存池
    for (auto *curSeg1 = seg1End; curSeg1 != seg1Begin;)
    {
      --curSeg1;
      unsigned memIdx = curSeg1->slotIndex;
      if (memIdx & STORE_AM)
      {
        unusedMemIndices.push(pureIdx(memIdx));
      }
    }

    // 为 seg2 中待分配内存的节点分配空闲内存，并处理标记过的引用
    for (auto *curSeg2 = seg2Begin; curSeg2 != seg2End; ++curSeg2)
    {
      if (curSeg2->slotIndex == UINT32_MAX)
      {
        curSeg2->slotIndex = unusedMemIndices.top() | LOAD_AM; // 分配空闲的空间
        unusedMemIndices.pop();
      }
      else if (curSeg2->slotIndex & MARK_INDEX)
      {
        auto refIdx = curSeg2->slotIndex & (~MARK_INDEX);
        curSeg2->slotIndex = segments2[refIdx].slotIndex & ~LOAD_AM;
      }
    }
  }

  // ext_id_begin: ext_id_index[tid]
  // ext_id_end: ext_id_index[tid + 1]
  template <typename Segment2D>
  void genDataAccessTable(int ext_id_begin, int ext_id_end, std::vector<std::vector<Segment2D>> &_segments, int max_num_2D_segment)
  {
    if (max_num_2D_segment > ~(STORE_AM | LOAD_AM | MARK_INDEX))
      throw std::runtime_error("buffer_size is too large");

    // initialize unused AM space
    std::stack<unsigned> unusedMemIndices;
    for (int i = max_num_2D_segment - 1; i >= 0; --i)
      unusedMemIndices.push(i);

    Segment2D *beg_pre = nullptr;
    Segment2D *end_pre = nullptr;

    for (auto ext_id = ext_id_begin; ext_id < ext_id_end; ++ext_id)
    {
      // previous vs current
      auto beg = _segments[ext_id].data();
      auto end = beg + _segments[ext_id].size();
      set_difference_cp(beg_pre, end_pre, beg, end, unusedMemIndices);

      beg_pre = beg;
      end_pre = end;
    }
    set_difference_cp(beg_pre, end_pre, (Segment2D *)nullptr, (Segment2D *)nullptr, unusedMemIndices);
  }

  template <typename Segment2D>
  void genDataAccessTable_DMA(int ext_id_begin, int ext_id_end, std::vector<std::vector<Segment2D>> &_segments, int max_num_2D_segment)
  {
    if (max_num_2D_segment > ~(STORE_AM | LOAD_AM | MARK_INDEX))
      throw std::runtime_error("buffer_size is too large");

    // initialize unused AM space
    queue_s<unsigned> unusedMemIndices;
    for (int i = 0; i < max_num_2D_segment; ++i)
      unusedMemIndices.push(i);

    Segment2D *beg_pre = nullptr;
    Segment2D *end_pre = nullptr;

    for (auto ext_id = ext_id_begin; ext_id < ext_id_end; ++ext_id)
    {
      // previous vs current
      auto beg = _segments[ext_id].data();
      auto end = beg + _segments[ext_id].size();
      set_difference_cp(beg_pre, end_pre, beg, end, unusedMemIndices);

      beg_pre = beg;
      end_pre = end;
    }
    set_difference_cp(beg_pre, end_pre, (Segment2D *)nullptr, (Segment2D *)nullptr, unusedMemIndices);
  }
}

#endif // MOCCP_GENCPTABLE_H