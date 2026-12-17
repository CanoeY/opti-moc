#ifndef MOCRTBA_BUFFER_H
#define MOCRTBA_BUFFER_H

#include "buffer_block.h"
#include "buffer_block_padded.h"

namespace mocrtba
{
  template<typename BufferBlock>
  struct BufferBlockVector
  {
    BufferBlockVector(const BufferBlock &bufferBlock, unsigned block_count)
    : bufferBlock(bufferBlock)
    {
      block_double_count = bufferBlock.double_count();
      _bytes = alloc_blocks(block_count);
    }
    ~BufferBlockVector()
    {
      if (data != nullptr)
        free(data);
    }

    inline __attribute__((always_inline)) FP_PRECISION *block_ptr(unsigned blockID)
    {
      return &data[blockID * block_double_count];
    }

    long bytes() const { return _bytes; }

    BufferBlock bufferBlock;
private:
    inline __attribute__((always_inline)) long alloc_blocks(unsigned count)
    {
      assert(data == nullptr && count > 0);
      const long bytes = count * block_double_count * sizeof(FP_PRECISION);
      data = (FP_PRECISION *)std::aligned_alloc(CacheLineByte, bytes);
      return bytes;
    }
    long _bytes;
    unsigned block_double_count{0};
    FP_PRECISION *data{nullptr};
  };
}

#endif // mocrtba_BUFFER_H
