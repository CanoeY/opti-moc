#ifndef MOCCP_GENCPTABLE_TRACE_H
#define MOCCP_GENCPTABLE_TRACE_H

#include <vector>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <queue>
#include <stack>
#include <stdexcept>
#include <set>
#include <optional>
#include <limits>
#include <string>
#include <unordered_map>
#include <iostream>

namespace moccp
{
    struct CacheOperator
    {
        template <typename AccessEntry>
        void tag_load(AccessEntry *entry)
        {
            if (!entry || unusedBlockIndices.empty())
                throw std::runtime_error("AccessEntry is null or no unused block, cannot load.");
            entry->slotIndex = unusedBlockIndices.top() | LOAD_AM; // 分配槽索引并标记为加载
            unusedBlockIndices.pop();
        }

        template <typename AccessEntry>
        void tag_release(AccessEntry *entry)
        {
            if (!entry)
                throw std::runtime_error("AccessEntry is null, cannot release.");
            entry->slotIndex |= STORE_AM; // 标记为可存储
            unusedBlockIndices.push(entry->slotIndex & (~(STORE_AM | LOAD_AM )));
        }

        template <typename AccessEntry>
        void tag_attach_to(AccessEntry *entry, AccessEntry *older)
        {
            if (!entry || !older || (older->slotIndex & STORE_AM))
                throw std::runtime_error("Segment is null or not loaded, cannot attach.");
            if (entry != older && (entry->slotIndex & ~(STORE_AM | LOAD_AM)) != (older->slotIndex & ~(STORE_AM | LOAD_AM)))
                entry->slotIndex = older->slotIndex & ~LOAD_AM; // 继承槽索引，清除 LOAD_AM 标志
        }

        bool is_full() const
        {
            return unusedBlockIndices.empty();
        }

        // initialize unused AM space
        std::stack<unsigned, std::vector<unsigned>> unusedBlockIndices;

        explicit CacheOperator(unsigned maxRecordCount)
        {
            for (unsigned i = maxRecordCount; i > 0;)
            {
                --i;
                unusedBlockIndices.push(i);
            }
        }
    };
    template <typename AccessEntry>
    struct AccessReference
    {
        AccessEntry *entry{nullptr};
        unsigned long accessIndex{0};
        unsigned addressIndex{0}; // 添加 addressIndex 字段以跟踪区域 ID

        bool operator<(const AccessReference<AccessEntry> &other) const
        {
            return accessIndex < other.accessIndex;
        }

        AccessReference(AccessEntry *entry, unsigned long accessIndex, unsigned addressIndex)
            : entry(entry), accessIndex(accessIndex), addressIndex(addressIndex) {}
        AccessReference() = default;
    };

    template <typename AccessEntry>
    class AccessShedule
    {
    public:
        void access(unsigned addressIndex, AccessEntry *entry)
        {
            if (!entry)
                throw std::runtime_error("AccessEntry is null, cannot access.");

            accessIndex++;

            auto accessMapIt = addressIndexToAccessRef.find(addressIndex);
            if (accessMapIt == addressIndexToAccessRef.end()) // cold reference
            {
                // 创建新的 AccessReference 对象
                AccessReference<AccessEntry> new_accessRef(entry, accessIndex, addressIndex);

                // 如果达到最大节点数，删除最旧的
                if (op.is_full())
                {
                    if(accessRefSet.size() != maxRecordCount || addressIndexToAccessRef.size() != maxRecordCount)
                        throw std::runtime_error("AccessRefSet or AddressIndexToAccessRef size does not match maxRecordCount before eviction.");
                    auto lruAccessRefIt = accessRefSet.begin();
                    op.tag_release(lruAccessRefIt->entry); // 释放 LRU Reference 的槽
                    addressIndexToAccessRef.erase(lruAccessRefIt->addressIndex); // 从映射中删除 LRU Reference
                    accessRefSet.erase(lruAccessRefIt); // 从集合中删除 LRU Reference
                }

                op.tag_load(entry);             // 将新槽标记为加载
                accessRefSet.insert(new_accessRef); // 将新 Reference 插入集合
                addressIndexToAccessRef[addressIndex] = new_accessRef; // 将新 Reference 插入映射
            }
            else // hot reference
            {
                accessRefSet.erase(accessMapIt->second); // 从集合中删除旧的 Reference
                op.tag_attach_to(entry, accessMapIt->second.entry); // 继承槽索引
                accessMapIt->second.accessIndex = accessIndex; // 更新访问索引
                accessMapIt->second.entry = entry; // 更新 Reference 的槽
                accessRefSet.insert(accessMapIt->second); // 重新插入更新后的 Reference
            }
            if(addressIndexToAccessRef.size() != accessRefSet.size())
                throw std::runtime_error("AddressIndexToAccessRef size does not match AccessRefSet size.");
            if(addressIndexToAccessRef.size() > maxRecordCount)
                throw std::runtime_error("AddressIndexToAccessRef size exceeds maxRecordCount.");
        }
        AccessShedule(unsigned maxRecordCount) : op(maxRecordCount), maxRecordCount(maxRecordCount)
        {
        }
        ~AccessShedule()
        {
            try
            {
                for (auto &it : accessRefSet)
                    op.tag_release(it.entry);
                accessRefSet.clear();
                addressIndexToAccessRef.clear();

                if (op.unusedBlockIndices.size() != maxRecordCount)
                    throw std::runtime_error("UnusedBlockIndices size does not match maxRecordCount.");
            }
            catch (const std::runtime_error &e)
            {
                std::cerr << e.what() << std::endl;
            }
        }

    public:
        std::map<unsigned, AccessReference<AccessEntry>> addressIndexToAccessRef;
        std::set<AccessReference<AccessEntry>> accessRefSet;
        CacheOperator op;
        const unsigned maxRecordCount;
        unsigned long accessIndex{0};
    };

    template <typename Segment2D>
    void genDataAccessTable_trace(int ext_id_begin, int ext_id_end, std::vector<std::vector<Segment2D>> &_segments, int maxRecordCount)
    {
        if (maxRecordCount > ~(STORE_AM | LOAD_AM))
            throw std::runtime_error("buffer_size is too large");

        AccessShedule<Segment2D> schedule(maxRecordCount);
        for (auto ext_id = ext_id_begin; ext_id < ext_id_end; ++ext_id)
        {
            const unsigned num_segments = _segments[ext_id].size();
            for (unsigned iseg = 0; iseg < num_segments; ++iseg)
            {
                auto *curSeg = &_segments[ext_id][iseg];
                schedule.access(curSeg->_region_id, curSeg);
            }

            for (unsigned iseg = num_segments; iseg > 0;)
            {
                --iseg;
                auto *curSeg = &_segments[ext_id][iseg];
                schedule.access(curSeg->_region_id, curSeg);
            }
        }
    }
}

#endif // MOCCP_GENCPTABLE_TRACE_H