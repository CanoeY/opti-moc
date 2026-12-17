#ifndef MOCCP_GPUBUFFER_H
#define MOCCP_GPUBUFFER_H

#include "GPUbuffer_block.h"

namespace moccp
{
  template <typename BufferBlock>
  struct GPUBufferBlockVector
  {
    __host__ GPUBufferBlockVector(const BufferBlock &bufferBlock, unsigned block_count)
        : bufferBlock(bufferBlock)
    {
      block_double_count = bufferBlock.double_count();
      _bytes = alloc_blocks(block_count);
    }

    __host__ void free()
    {
      cudaFree(data);
      data = nullptr;
    }

    __device__ inline __attribute__((always_inline)) FP_PRECISION *block_ptr(unsigned blockID)
    {
      return &data[blockID * block_double_count];
    }

    __host__ long bytes() const { return _bytes; }

    BufferBlock bufferBlock; // unsigned

  private:
    inline __attribute__((always_inline)) long alloc_blocks(unsigned count)
    {
      assert(data == nullptr && count > 0);
      long bytes = count * block_double_count * sizeof(FP_PRECISION);
      cudaMalloc(&data, bytes);
      getLastCudaError("GPUBufferBlockVector cudaMalloc");
      return bytes;
    }
    long _bytes;
    unsigned block_double_count{0};
    FP_PRECISION *data{nullptr};
  };
}

#endif // MOCCP_BUFFER_H
