# Moc2cpu: Optimized 2D MOC for FSR and LSR Approximations

Moc2cpu is a 2D Method of Characteristics (MOC) implementation supporting both **Flat Source Region (FSR)** and **Linear Source Region (LSR)** approximations with multiple optimization techniques.

## Requirements
- **OS**: Linux
- **Compiler**: C++17 or newer (GCC recommended)

## Build Configuration

### Compilation Options
| CMake Variable               | Default | Description                          |
|------------------------------|---------|--------------------------------------|
| `CACHELINE_BYTE`             | 64      | Cache line size (bytes)              |
| `VPU_BYTE`                   | 64      | Vector processing unit width (bytes). **Must equal CACHELINE_BYTE** |
| `USE_ONLYVACUUMBC`           | OFF      | Use vacuum BC for performance measurement |
| `TOTAL_CACHE_KB`             | 5120    | Total cache per core (KB). Set to 0 to disable tiling |
| `TILING_GROUP_SIZE_LOWER_BOUND` | 40    | Minimum tile size for energy groups  |

```bash
mkdir build && cd build && cmake -DUSE_ONLYVACUUMBC=ON -DTOTAL_CACHE_KB=5120 -DTILING_GROUP_SIZE_LOWER_BOUND=40 .. && make

export CUDA_LAUNCH_BLOCKING=1  # 强制内核同步执行
./assemble2D_singleNode -algo atomic-gpu-persistent -assum FSR -nx 2 -ny 2 -bc vacuum -groups 2
./assemble2D_singleNode -algo atomic-gpu-maxthread -assum FSR -nx 2 -ny 2 -bc vacuum -groups 2
./assemble2D_singleNode -algo atomic-gpu-polargroup -assum FSR -nx 2 -ny 2 -bc vacuum -groups 2
./assemble2D_singleNode -algo cp-gpu -assum FSR -nx 2 -ny 2 -bc vacuum -groups 2
```

## Implementations

### Solver Classes
| Base Class          | Approximation | Description          |
|---------------------|---------------|----------------------|
| `MOC2DSolver*.h`    | FSR           | Flat Source Region   |
| `MOC2DLSSolver*.h`  | LSR           | Linear Source Region |


### Optimization Techniques
| Base Filename                       | Algorithm              | Submodule   |
|------------------------------|------------------------|-------------|
| `MOC2DSolver_Atomic`         | Mutex (FSR)            | `mocatomic` |
| `MOC2DLSSolver_Atomic`       | Mutex (LSR)            | `mocatomic` |
| `MOC2DSolver_CP`           | CP-Tiling (FSR)        | `moccp`   |
| `MOC2DLSSolver_CP`         | CP-Tiling (LSR)        | `moccp`   |
| `MOC2DSolver_RTBA`           | RTBA (FSR)             | `mocrtba`   |
| `MOC2DLSSolver_RTBA`         | RTBA (LSR)             | `mocrtba`   |
| `MOC2DSolver_TLS`            | TLS (FSR)     | `moctls`    |
| `MOC2DLSSolver_TLS`          | TLS (LSR)     | `moctls`    |

## Performance Testing
### Usage

Navigate to moc2dcpu/tests/assembly2D and run:

```bash
./assemble2D_singleNode [options]
```

#### Key Options
Parameter	Values	Description
- -nx	2/4/6	(Assemblies in X-direction)
- -ny	2/4/6	(Assemblies in Y-direction)
- -groups	1-320	(Energy groups to test)
- -assum	FSR/LSR	(Region Source assumption)
- -algo	cp/rtba/atomic/tls	(Optimization algorithm)
- -padding (padding or not)
- -bc vacuum (Use -bc vacuum for sweep performance measurement)

### Benchmark Examples

## Figure 8 and Table 3: Parallel Algorithm Performance Analysis

**Performance Comparison of different ESS-based parallel 2D MOC sweep algorithms**  
Run these commands to generate data for performance plots:

```bash
# Configuration parameters
asmb_num=2    # 2=2x2, 4=4x4, 6=6x6 assemblies
assum=FSR     # FSR/LSR approximation

# ESS-Mutex baseline
for group in {1..320}; do
  ./assemble2D_singleNode -algo atomic -assum $assum -nx $asmb_num -ny $asmb_num -bc vacuum -groups $group
done

# ESS-CP-Tiling (requires cache config)
# In CMake, set TOTAL_CACHE_KB to the combined size of L2 and L3 caches.
# Define TILING_GROUP_SIZE_LOWER_BOUND based on peak-performance tests (see mocsimd/README.md, e.g. 40 for AMD EPYC 9654).
# To disable tiling, set TOTAL_CACHE_KB=0.
# Tiling is only enabled when using the CP technique.
for group in {1..320}; do
  ./assemble2D_singleNode -algo cp -assum $assum -bc vacuum -padding -groups $group -nx $asmb_num -ny $asmb_num
done

# ESS-TLS implementation
for group in {1..320}; do
  ./assemble2D_singleNode -algo tls -assum $assum -bc vacuum -groups $group -nx $asmb_num -ny $asmb_num
done

# ESS-RTBA optimization
for group in {1..320}; do
  ./assemble2D_singleNode -algo rtba -assum $assum -bc vacuum -padding -groups $group -nx $asmb_num -ny $asmb_num
done

```
Each test prints a “[ RESULT ]” line containing two fields: "GFLOPS" (the measured sweep performance in gigaflops) and "Number of energy groups". Figure 8 lines is about Performance vs. Energy Groups. It also reports "Per-thread cache pool capacity", which you can compare to the hardware L2+L3 capacity per core (5 MB on a dual-socket EPYC 9654). The “optimal” point (red line) in Figure 8 occurs where the per-thread cache pool matches the hardware cache. 

Additionally, the output shows "Time per intersection", i.e. the average time (ns) to sweep per energy group per segment.Table 3: Summary Statistics Records the maximum and median values of: GFLOPS (and its percentage of the theoretical peak); Sweep speed (time per intersection); Speedup relative to the baseline (Mutex-based) implementation.

Finally, Figure 12a analyzes the overhead of Access Schedule Table Generation, highlighting two key timing metrics tagged "[RESULT]": "Transport Sweep" (Total Sweep Time for all iterations), and "Generating Pool Access Table Time". The performance ratio (Overhead_Ratio) is calculated as (Table Generation Time) / (Sweep Time Per Iteration). The figure plots this ratio against the number of energy groups, demonstrating its variation.

## Figure 9: Radial Track Spacing Impact on ESS-CP-Tiling Performance

**Performance of ESS-CP-Tiling for 2D MOC sweeps with different radial track spacings  and 4x4 assemblies**  
Run these commands to generate data for performance plots:

```bash
assum=FSR  # FSR/LSR approximation

# ESS-CP-Tiling, Default radial track spacing (0.02)
# In CMake, set TOTAL_CACHE_KB to the combined size of L2 and L3 caches.
# Define TILING_GROUP_SIZE_LOWER_BOUND based on peak-performance tests (see mocsimd/README.md, e.g. 40 for AMD EPYC 9654).
for group in {1..320}; do
  ./assemble2D_singleNode -algo cp -assum $assum -bc vacuum -padding -groups $group -nx 4 -ny 4
done

# ESS-CP-Tiling, Radial track spacing (0.04)
for group in {1..320}; do
  ./assemble2D_singleNode -algo cp -assum $assum -bc vacuum -padding -groups $group -nx 4 -ny 4 -azim_spacing 0.04
done

# ESS-CP-Tiling, Radial track spacing (0.08)
for group in {1..320}; do
  ./assemble2D_singleNode -algo cp -assum $assum -bc vacuum -padding -groups $group -nx 4 -ny 4 -azim_spacing 0.08
done
```
Each test prints a “[ RESULT ]” line containing two fields: "GFLOPS" (measured sweep performance in gigaflops), and "Number of energy groups". Figure 9 then plots "Number of energy groups" (x-axis) against "GFLOPS" (y-axis) for every tested configuration.


**Notes**:  
- Tiling Requirement: For CP-Tiling, set TOTAL_CACHE_KB to your CPU's (L2 + L3) cache size per core in KB
- Vector Alignment: Always keep VPU_BYTE = CACHELINE_BYTE
- Boundary Conditions: Use -bc vacuum for sweep performance measurement
- Output shows performance scaling vs. energy group count for different configurations.