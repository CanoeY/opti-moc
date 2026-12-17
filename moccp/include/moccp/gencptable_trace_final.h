#ifndef MOCCP_GENCPTABLE_TRACE_FINAL_H
#define MOCCP_GENCPTABLE_TRACE_FINAL_H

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
#include <map>

namespace moccp
{
    template <typename AccessEntry>
    struct CacheOperatorFinal
    {
        // initialize unused AM space
        std::stack<unsigned, std::vector<unsigned>> unusedBlockIndices;
        std::queue<std::pair<unsigned long, AccessEntry *>, std::vector<std::pair<unsigned long, AccessEntry *>>> loadEntries;    // 记录所有已加载的 AccessEntry 指针
        std::map<AccessEntry *, unsigned long> loadEntryToAccessIndex; // 记录 AccessEntry 指针到访问索引的映射
        std::queue<std::pair<AccessEntry *, AccessEntry *>, std::vector<std::pair<AccessEntry *, AccessEntry *>>> relatedEntries; // 记录 AccessEntry 之间的关系

        explicit CacheOperatorFinal(unsigned maxRecordCount)
        {

            if (maxRecordCount > ~(STORE_AM | LOAD_AM))
                throw std::runtime_error("buffer_size is too large");

            for (unsigned i = maxRecordCount; i > 0;)
            {
                --i;
                unusedBlockIndices.push(i);
            }
        }

        inline unsigned slotIndex(unsigned idx) const
        { return idx & (~(STORE_AM | LOAD_AM)); };

        inline bool is_load(unsigned idx) const
        { return (idx & LOAD_AM); };

        inline bool is_store(unsigned idx) const
        { return (idx & STORE_AM); };

        inline bool is_valid(unsigned idx) const
        { return (idx != std::numeric_limits<unsigned>::max()); };

        inline unsigned mark_load(unsigned idx) const
        {
            if (!is_valid(idx) || is_load(idx))
                throw std::runtime_error("Index is invalid or already marked as load.");
            return idx | LOAD_AM;
        };

        void transferSlot(AccessEntry *from, AccessEntry *to)
        {
            if (!from || !to || !is_valid(from->slotIndex))
                throw std::runtime_error("AccessEntry is null or invalid, cannot transfer slot.");

            if (!is_valid(to->slotIndex))
                to->slotIndex = slotIndex(from->slotIndex); // 传递槽索引
            else if (slotIndex(from->slotIndex) != slotIndex(to->slotIndex))
                throw std::runtime_error("Transfer slot indices do not match.");
        }

        void tag_load(unsigned long accessIndex, AccessEntry *entry)
        {
            if (!entry || is_valid(entry->slotIndex))
                throw std::runtime_error("AccessEntry is null or already has a slot, cannot load.");
            loadEntries.push({accessIndex, entry}); // 记录加载请求，延迟分配
            loadEntries.
        }

        void tag_release(unsigned long accessIndex, AccessEntry *entry)
        {
            if (!entry || !is_valid(entry->slotIndex))
                throw std::runtime_error("AccessEntry is null or invalid, cannot release slot.");

            if (auto it = loadEntryToAccessIndex.find(entry) : it != loadEntryToAccessIndex.end())
            {
                while (!loadEntries.empty() && loadEntries.front().first <= it->second)
                {
                    // 分配槽索引
                    if (unusedBlockIndices.empty())
                        throw std::runtime_error("No unused blocks available.");
                    AccessEntry *loadingEntry = loadEntries.front();
                    loadEntries.pop();
                    loadingEntry->slotIndex = mark_load(unusedBlockIndices.top()); // 分配槽索引并标记为加载
                    unusedBlockIndices.pop();
                }

                while (!relatedEntries.empty() && relatedEntries.front().first <= it->second)
                {
                    auto [older, entry] = relatedEntries.front();
                    relatedEntries.pop();
                    transfer(older, entry);
                }
            }

            // 标记为可存储并回收槽索引
            entry->slotIndex |= STORE_AM; // 标记为可存储
            unusedBlockIndices.push(entry->slotIndex & (~(STORE_AM | LOAD_AM)));
        }

        void tag_attach_to(AccessEntry *entry, AccessEntry *older)
        {
            if (!entry || !older || (older->slotIndex & STORE_AM))
                throw std::runtime_error("Segment is null, cannot attach.");
            if (entry != older)
                relatedEntries.emplace(older, entry);
        }

        bool is_full() const
        {
            return unusedBlockIndices.empty();
        }
    };

    template <typename AccessEntry>
    struct AccessReferenceFinal
    {
        AccessEntry *entry{nullptr};
        unsigned long accessIndex{0};
        unsigned addressIndex{0}; // 添加 addressIndex 字段以跟踪区域 ID

        bool operator<(const AccessReferenceFinal<AccessEntry> &other) const
        {
            return accessIndex < other.accessIndex;
        }

        AccessReferenceFinal(AccessEntry *entry, unsigned long accessIndex, unsigned addressIndex)
            : entry(entry), accessIndex(accessIndex), addressIndex(addressIndex) {}
        AccessReferenceFinal() = default;
    };

    template <typename AccessEntry>
    class AccessScheduleFinal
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
                if (op.is_full())
                {
                    if (accessRefSet.size() != maxRecordCount || addressIndexToAccessRef.size() != maxRecordCount)
                        throw std::runtime_error("AccessRefSet or AddressIndexToAccessRef size does not match maxRecordCount before eviction.");
                    auto lruAccessRefIt = accessRefSet.begin();
                    op.tag_release(lruAccessRefIt->accessIndex, lruAccessRefIt->entry); // 释放 LRU Reference 的槽
                    addressIndexToAccessRef.erase(lruAccessRefIt->addressIndex); // 从映射中删除 LRU Reference
                    accessRefSet.erase(lruAccessRefIt);                          // 从集合中删除 LRU Reference
                }

                op.tag_load(accessIndex, entry); // 记录加载请求，延迟分配

                // 创建新的 AccessReferenceFinal 对象
                AccessReferenceFinal<AccessEntry> new_accessRef(entry, accessIndex, addressIndex);
                accessRefSet.insert(new_accessRef);                    // 将新 Reference 插入集合
                addressIndexToAccessRef[addressIndex] = new_accessRef; // 将新 Reference 插入映射
            }
            else // hot reference
            {
                // 更新访问索引
                AccessReferenceFinal<AccessEntry> &updatedRef = accessMapIt->second;
                accessRefSet.erase(updatedRef); // 从集合中删除旧 Reference
                op.tag_attach_to(entry, updatedRef.entry); // 建立关联关系
                updatedRef.accessIndex = accessIndex;
                updatedRef.entry = entry;                  // 更新 Reference 的槽
                accessRefSet.insert(updatedRef);  // 重新插入更新后的 Reference
            }
            if (addressIndexToAccessRef.size() != accessRefSet.size())
                throw std::runtime_error("AddressIndexToAccessRef size does not match AccessRefSet size.");
            if (addressIndexToAccessRef.size() > maxRecordCount)
                throw std::runtime_error("AddressIndexToAccessRef size exceeds maxRecordCount.");
        }
        AccessScheduleFinal(unsigned maxRecordCount) : op(maxRecordCount), maxRecordCount(maxRecordCount)
        {
        }
        ~AccessScheduleFinal()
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
        std::map<unsigned, AccessReferenceFinal<AccessEntry>> addressIndexToAccessRef;
        std::set<AccessReferenceFinal<AccessEntry>> accessRefSet;
        CacheOperatorFinal<AccessEntry> op;
        const unsigned maxRecordCount;
        unsigned long accessIndex{0};
    };

    template <typename Segment2D>
    void genDataAccessTable_tracefinal(int ext_id_begin, int ext_id_end, std::vector<std::vector<Segment2D>> &_segments, int maxRecordCount)
    {

        AccessScheduleFinal<Segment2D> schedule(maxRecordCount);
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

#endif // MOCCP_GENCPTABLE_TRACE_FINAL_H