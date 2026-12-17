# Mocsimd: Vectorized MOC Kernel Computation for FSR and LSR Approximations

Mocsimd is a header-only C++ library for accelerating 2D/3D Method of Characteristics (MOC) kernel computations using **vectorization**, supporting both Flat Source Region (FSR) and Linear Source Region (LSR) approximations. It provides two optimized implementations:

## Requirements
- **OS**: Linux
- **Compiler**: C++17 or newer standard support (GCC recommended)

## Versions

### 1. General Vectorization  
**File:** `tallyscalarflux.h`  
- Works without assumptions about memory alignment or energy group counts.  
- Suitable for general use cases.  

### 2. Cache-Optimized Vectorization  
**File:** `tallyscalarflux-VE.h`  
- Enhances performance via **cache-line alignment** and **data padding**.  
- Ideal for high-performance scenarios requiring strict memory optimization.  

Both versions enable inline computation and are designed for integration into MOC-based neutron transport simulations.

---

## Performance Tests

### Overview  
Benchmarks measure peak performance of vectorized MOC kernels on specific platforms under ideal conditions (theoretical upper bound).  
- Tests cover **1-320 energy groups** (common usage range).  
- Outputs performance trends for **2D/3D FSR/LSR** across both versions.  
- Results may vary due to system noise; **run multiple trials and use the maximum value**.  

### Compilation  
The build system auto-detects the highest SIMD instruction set and enables `-O3`, `FMA`, and `-fopenmp` optimizations.  

**Key Configuration**:  
- `VPU_BYTE`: Vector processing unit width (bytes).  
- `CACHELINE_BYTE`: Cache line size (bytes).  
- **Current implementation requires `VPU_BYTE = CACHELINE_BYTE`** (default: 64 for both).  

```bash
mkdir build && cd build && cmake .. -DVPU_BYTE=64 -DCACHELINE_BYTE=64 && make
```

#### Generated Executables (in **optimoc-1.6/mocsimd/tests/perftest/**):

| Executable      | Geometry | Version  |
|-----------------|----------|----------|
| `test2D`        | 2D       | General (Version 1)  |
| `test2D_VE`     | 2D       | Padding (Version 2) |
| `test3D`        | 3D       | General (Version 1) |
| `test3D_VE`     | 3D       | Padding (Version 2) |

### Usage
Navigate to mocsimd/tests/perftest/ and run Executables above.

- Add **-islinear** flag for LSR tests, omiting for FSR assumption.

- Use **-end_group N** to set the maximum energy group (e.g., **320**).


## Figure 7 and Table 2: Peak Performance Analysis

**Test Ideal Configuration for Dual Socket AMD EPYC9654 Platform**  
Run these commands to generate data for performance plots:

```bash
# 2D FSR (1-320 energy groups)
./test2D_VE -end_group 320  

# 2D LSR (1-320 energy groups)
./test2D_VE -end_group 320 -islinear  

# 3D FSR (1-320 energy groups)
./test3D_VE -end_group 320  

# 3D LSR (1-320 energy groups)
./test3D_VE -end_group 320 -islinear  
```

Each benchmark test outputs two key datasets:  `Energy-Groups`: Sequential list of tested energy group counts (1-320) ； `GFLOPS`: Corresponding computational performance in gigaflops. Figure 7: Line plot of "Energy-Groups" vs. "GFLOPS" for all configurations. Table 2: Records maximum value from GFLOPS list (peak performance).

**Notes**:  
- Ensure `VPU_BYTE` and `CACHELINE_BYTE` are set to match your platform's specifications.  
- For reproducible results, run tests in a controlled environment to minimize system noise.  