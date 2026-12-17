#ifndef CUDAHELP_CUSTOMIZED_CONTAINER_H
#define CUDAHELP_CUSTOMIZED_CONTAINER_H

#include "../helper_cuda.h"

namespace customized
{
    template <typename T>
    struct DeviceMatrix
    {
        T *data = nullptr;
        size_t rows = 0;
        size_t cols = 0;

        // ========== 新增：xt::xtensor 转 DeviceMatrix 工具函数 ===========
        __host__ DeviceMatrix(const xt::xtensor<T, 2> &host_tensor)
        {
            rows = host_tensor.shape(0);
            cols = host_tensor.shape(1);
            cudaMalloc(&data, sizeof(T) * rows * cols);
            cudaMemcpy(data, host_tensor.data(), sizeof(T) * rows * cols, cudaMemcpyHostToDevice);
        }
        __host__ void free()
        {
            cudaFree(data);
            data = nullptr;
        }

        // 访问器（operator()）
        __device__ inline T &operator()(size_t i, size_t j)
        {
            return data[i * cols + j];
        }

        __device__ inline const T &operator()(size_t i, size_t j) const
        {
            return data[i * cols + j];
        }
    };

    // ===================== 新增：扁平化的二维向量结构 =====================
    template <typename T>
    struct DeviceVecVec
    {
        T *_data{nullptr};
        size_t *offsets{nullptr}; // 偏移量
        size_t offsets_size{0};

        // 构造函数：从主机二维向量初始化
        __host__ DeviceVecVec(const std::vector<std::vector<T>> &hostVecs)
        {
            std::vector<size_t> hostOffsets(hostVecs.size() + 1, 0);
            for (size_t i = 0; i < hostVecs.size(); ++i)
                hostOffsets[i + 1] = hostOffsets[i] + hostVecs[i].size();

            offsets_size = hostOffsets.size();
            cudaMalloc(&offsets, sizeof(size_t) * hostOffsets.size());
            cudaMemcpy(offsets, hostOffsets.data(), sizeof(size_t) * hostOffsets.size(), cudaMemcpyHostToDevice);

            std::vector<T> flatData;
            flatData.reserve(hostOffsets.back());
            for (const auto &vec : hostVecs)
                flatData.insert(flatData.end(), vec.begin(), vec.end());

            cudaMalloc(&_data, sizeof(T) * flatData.size());
            cudaMemcpy(_data, flatData.data(), sizeof(T) * flatData.size(), cudaMemcpyHostToDevice);
            getLastCudaError("DeviceVecVec");
        }

        __host__ void free()
        {
            cudaFree(_data);
            _data = nullptr;
            cudaFree(offsets);
            offsets = nullptr;
        }

        __device__ size_t size() const
        {
            return offsets_size;
        }

        __device__ size_t rows() const
        {
            return offsets_size - 1;
        }

        __device__ size_t cols(size_t i) const
        {
            if (i >= rows())
                printf("error in DeviceVecVec cols\n");
            return offsets[i + 1] - offsets[i];
        }

        __device__ const T *data(size_t i) const
        {
            return _data + offsets[i];
        }
    };

}

#endif