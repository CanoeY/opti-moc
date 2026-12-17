
#ifndef MOC2DCPU_GPUMOC2DSOLVER_H
#define MOC2DCPU_GPUMOC2DSOLVER_H

#include "MOC2DSolver.h"
#ifdef __CUDACC__
#include <cuda_runtime.h> // 包含绝大多数 CUDA Runtime API
#endif
namespace moc2dcpu
{
    template <typename segment_2D, typename track_flat>
    class GPUMOC2DSolver : public MOC2DSolver<segment_2D, track_flat>
    {
    public:
        GPUMOC2DSolver(openmoc::TrackGenerator *track_generator, bool is_padded) : MOC2DSolver<segment_2D, track_flat>(track_generator, is_padded)
        {
#ifdef __CUDACC__
            int device_count = getDeviceCount();
            for (int dev = 0; dev < device_count; ++dev)
            {
                if (getMaxThreadsDimX(dev) != getMaxThreadsPerBlock(dev))
                    throw std::logic_error("! maxThreadsDimX != maxThreadsPerBlock");
                int counts = getSMCounts(dev);
                openmoc::log_printf(openmoc::NORMAL, "device %d has %d SM", dev, counts);
            }
#endif
        }
        int getDeviceCount()
        {
            int device_count = 0;
#ifdef __CUDACC__
            cudaGetDeviceCount(&device_count);
#else
            throw std::logic_error("unreachable");
#endif
            return device_count;
        }
        int getSMCounts(int deviceId)
        {
            int sm_count = 0;
#ifdef __CUDACC__
            cudaDeviceGetAttribute(&sm_count, cudaDevAttrMultiProcessorCount, deviceId);
#else
            throw std::logic_error("unreachable");
#endif

            return sm_count;
        }

        int getMaxThreadsPerBlock(int deviceId)
        {
            int maxThreadsPerBlock;
#ifdef __CUDACC__
            cudaGetDevice(&deviceId); // 获取当前使用的设备 ID
            // 获取设备的最大线程数限制
            cudaDeviceGetAttribute(&maxThreadsPerBlock, cudaDevAttrMaxThreadsPerBlock, deviceId);
#else
            throw std::logic_error("unreachable");
#endif
            return maxThreadsPerBlock;
        }

        // 获取每个维度上最大线程数的限制
        int getMaxThreadsDimX(int deviceId)
        {
            int maxThreadsDimX = 0; // X, Y, Z 维度
#ifdef __CUDACC__
            cudaGetDevice(&deviceId); // 获取当前使用的设备 ID
            cudaDeviceGetAttribute(&maxThreadsDimX, cudaDevAttrMaxBlockDimX, deviceId);
#else
            throw std::logic_error("unreachable");
#endif
            return maxThreadsDimX;
        }
    };
}

#endif
