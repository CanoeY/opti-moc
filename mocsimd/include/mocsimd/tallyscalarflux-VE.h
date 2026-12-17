#ifndef MOCSIMD_TALLYSCALARFLUX_VE_H
#define MOCSIMD_TALLYSCALARFLUX_VE_H

#include "exponentials.h"

namespace mocsimd
{
  // --- SIMD FLAT SOURCE 3D ---
  // _num_groups 必须被 CacheLineByte 整除
  // 关于能群循环Byte计数： 3*8 + 4 = 28
  // source, sigmaT, scalar_flux, track_flux 都是长度为 _num_groups 的数组
  inline __attribute__((always_inline)) void tallyScalarFlux3D_VE(int _num_groups,
                                                                  FP_PRECISION length,
                                                                  const FP_PRECISION weight,
                                                                  const FP_PRECISION *__restrict__ source,
                                                                  const FP_PRECISION *__restrict__ sigmaT,
                                                                  FP_PRECISION *__restrict__ scalar_flux,
                                                                  float *__restrict__ track_flux)
  {
    static_assert(VPUByte == CacheLineByte, "VPUByte must be equal to CacheLineByte");
    constexpr int vec_length = CacheLineByte / sizeof(FP_PRECISION);
    const int _num_vector_lengths = _num_groups / vec_length;

    /* Loop over each energy group vector length */
    for (int v = 0; v < _num_vector_lengths; v++)
    {
      const int offset = v * vec_length;

      FP_PRECISION tau_tmp[vec_length] __attribute__((aligned(CacheLineByte)));

/* Loop over energy groups within this vector */
#pragma omp simd aligned(sigmaT : CacheLineByte) safelen(vec_length)
      for (int e = offset; e < offset + vec_length; e++)
        tau_tmp[e - offset] = sigmaT[e] * length;

#ifdef PREFETCH_ENABLED
      __builtin_prefetch(sigmaT + offset + vec_length, 0, 3); // 0: read
#endif

#pragma omp simd aligned(source, scalar_flux : CacheLineByte) safelen(vec_length)
      for (int e = offset; e < offset + vec_length; e++)
      {
        FP_PRECISION tau = tau_tmp[e - offset];
        /* Compute the exponential */
        FP_PRECISION exponential;
        expF1_fractional(tau, &exponential);

        /* Compute attenuation and tally the contribution to the scalar flux */
        FP_PRECISION delta_psi = (tau * track_flux[e] - length * source[e]) *
                           exponential;
        track_flux[e] -= delta_psi;
        scalar_flux[e] += delta_psi * weight;
      }

#ifdef PREFETCH_ENABLED
      __builtin_prefetch(source + offset + vec_length, 0, 3);      // 0: read
      __builtin_prefetch(scalar_flux + offset + vec_length, 1, 3); // 1: write
#endif
    }
  }
  // --- SIMD FLAT SOURCE 2D ---
  // _num_groups 必须被 CacheLineByte 整除
  // 关于能群循环Byte计数： 3*8 + 4 = 28
  // source, sigmaT, fsr_flux, track_flux 都是长度为 _num_groups 的数组
  inline __attribute__((always_inline)) void tallyScalarFlux2D_VE(int _num_groups,
                                                                  int group_stride,
                                                                  int _num_polar,
                                                                  FP_PRECISION length,
                                                                  const FP_PRECISION *__restrict__ wgt,
                                                                  const FP_PRECISION *__restrict__ inv_sin_theta,
                                                                  const FP_PRECISION *__restrict__ source,
                                                                  const FP_PRECISION *__restrict__ sigmaT,
                                                                  FP_PRECISION *__restrict__ fsr_flux,
                                                                  float *__restrict__ track_flux)
  {
    static_assert(VPUByte == CacheLineByte, "VPUByte must be equal to CacheLineByte");
    constexpr int vec_length = CacheLineByte / sizeof(FP_PRECISION);
    const int _num_vector_lengths = _num_groups / vec_length;

    for (int p = 0; p < _num_polar / 2; ++p)
    {
      const FP_PRECISION inv_sin_theta_p = inv_sin_theta[p];
      const FP_PRECISION wgt_p = wgt[p];
      float *__restrict__ track_flux_p = &track_flux[p * group_stride];

      /* Loop over each energy group vector length */
      for (int v = 0; v < _num_vector_lengths; v++)
      {
        const int offset = v * vec_length;
        FP_PRECISION tau_tmp[vec_length] __attribute__((aligned(CacheLineByte)));
/* Loop over energy groups within this vector */
#pragma omp simd aligned(sigmaT : CacheLineByte) safelen(vec_length)
        for (int e = offset; e < offset + vec_length; e++)
          tau_tmp[e - offset] = sigmaT[e] * length;

#ifdef PREFETCH_ENABLED
        __builtin_prefetch(sigmaT + offset + vec_length, 0, 3); // 0: read
#endif

#pragma omp simd aligned(source, fsr_flux : CacheLineByte) safelen(vec_length)
        for (int e = offset; e < offset + vec_length; e++)
        {
          FP_PRECISION tau = tau_tmp[e - offset];
          /* Compute the exponential */
          FP_PRECISION exp_F1;
          expF1_fractional(tau * inv_sin_theta_p, &exp_F1);

          exp_F1 *= inv_sin_theta_p;

          /* Compute attenuation of the track angular flux */
          FP_PRECISION delta_psi = (tau * track_flux_p[e] - length * source[e]) * exp_F1;

          track_flux_p[e] -= delta_psi;

          fsr_flux[e] += delta_psi * wgt_p;
        }

#ifdef PREFETCH_ENABLED
        __builtin_prefetch(source + offset + vec_length, 0, 3);       // 0: read
        __builtin_prefetch(fsr_flux + offset + vec_length, 1, 3);     // 1: write
#endif
      }
    }
  }
  inline __attribute__((always_inline)) void tallyScalarFlux2D_VE(int _num_groups,
                                                                  int _num_polar,
                                                                  FP_PRECISION length,
                                                                  const FP_PRECISION *__restrict__ wgt,
                                                                  const FP_PRECISION *__restrict__ inv_sin_theta,
                                                                  const FP_PRECISION *__restrict__ source,
                                                                  const FP_PRECISION *__restrict__ sigmaT,
                                                                  FP_PRECISION *__restrict__ fsr_flux,
                                                                  float *__restrict__ track_flux)
  {
    tallyScalarFlux2D_VE(_num_groups, _num_groups, _num_polar, length, wgt, inv_sin_theta, source, sigmaT, fsr_flux, track_flux);
  }
  // --- SIMD LINEAR SOURCE 2D ---
  // _num_groups 必须被 CacheLineByte 整除
  // 关于能群循环Byte计数： 7*8 + 4 = 60
  // source, sigmaT, fsr_flux, fsr_flux_x, fsr_flux_y, track_flux 都是长度为 _num_groups 的数组
  inline __attribute__((always_inline)) void tallyLSScalarFlux2D_VE(int num_groups,
                                                                    int group_stride,
                                                                    int _num_polar,
                                                                    FP_PRECISION length,
                                                                    const FP_PRECISION *__restrict__ wgt,
                                                                    const FP_PRECISION *__restrict__ direction, //[2]
                                                                    const FP_PRECISION *__restrict__ position,
                                                                    const FP_PRECISION *__restrict__ inv_sin_theta,
                                                                    const FP_PRECISION *__restrict__ sigma_t,
                                                                    const FP_PRECISION *__restrict__ reduced_sources,
                                                                    const FP_PRECISION *__restrict__ reduced_sources_xyz_0,
                                                                    const FP_PRECISION *__restrict__ reduced_sources_xyz_1,
                                                                    FP_PRECISION *__restrict__ fsr_flux,
                                                                    FP_PRECISION *__restrict__ fsr_flux_x,
                                                                    FP_PRECISION *__restrict__ fsr_flux_y,
                                                                    float *__restrict__ track_flux)
  {
    static_assert(VPUByte == CacheLineByte, "VPUByte must be equal to CacheLineByte");

    /* Compute the segment midpoint (with factor 2 for LS) */
    FP_PRECISION center[2];
    for (int i = 0; i < 2; i++)
      center[i] = 2 * position[i] + length * direction[i];

    FP_PRECISION src_flat[num_groups]
        __attribute__((aligned(CacheLineByte)));
    FP_PRECISION src_linear[num_groups]
        __attribute__((aligned(CacheLineByte)));

    constexpr int vec_length = CacheLineByte / sizeof(FP_PRECISION);
    const int _num_vector_lengths = num_groups / vec_length;

    for (int v = 0; v < _num_vector_lengths; v++)
    {
      const int offset = v * vec_length;
#pragma omp simd aligned(reduced_sources, reduced_sources_xyz_0, reduced_sources_xyz_1 : CacheLineByte) safelen(vec_length)
      for (int e = offset; e < offset + vec_length; e++)
      {
        src_flat[e] = reduced_sources[e] + reduced_sources_xyz_0[e] * center[0] + reduced_sources_xyz_1[e] * center[1];
        src_linear[e] = direction[0] * reduced_sources_xyz_0[e] + direction[1] * reduced_sources_xyz_1[e];
      }
    }

    for (int p = 0; p < _num_polar / 2; ++p)
    {
      const FP_PRECISION inv_sin_theta_p = inv_sin_theta[p];
      float *__restrict__ track_flux_p = &track_flux[p * group_stride];
      const FP_PRECISION wgt_p = wgt[p];

      for (int v = 0; v < _num_vector_lengths; v++)
      {
        const int offset = v * vec_length;
        FP_PRECISION tau_tmp[vec_length] __attribute__((aligned(CacheLineByte)));

/* Loop over energy groups within this vector */
#pragma omp simd aligned(sigma_t : CacheLineByte) safelen(vec_length)
        for (int e = offset; e < offset + vec_length; e++)
          tau_tmp[e - offset] = sigma_t[e] * length;

#ifdef PREFETCH_ENABLED
        __builtin_prefetch(sigma_t + offset + vec_length, 0, 3); // 0: read
#endif

#pragma omp simd aligned(reduced_sources, reduced_sources_xyz_0, reduced_sources_xyz_1, fsr_flux, fsr_flux_x, fsr_flux_y : CacheLineByte) safelen(vec_length)
        for (int e = offset; e < offset + vec_length; e++)
        {
          FP_PRECISION tau = tau_tmp[e - offset];
          /* Compute exponentials */
          FP_PRECISION exp_F1;
          FP_PRECISION exp_F2;
          FP_PRECISION exp_H;

          // /* Limit range of tau to avoid numerical errors */
          // FP_PRECISION tau_ = std::max(FP_PRECISION(1e-8), tau * inv_sin_theta_p);
          FP_PRECISION tau_ = tau * inv_sin_theta_p;

          /* Compute exponentials from a common exponential */
          FP_PRECISION exp_G;
          expG_fractional(tau_, &exp_G);
          exp_F1 = 1.f - tau_ * exp_G;
          exp_F1 *= inv_sin_theta_p;

          exp_G *= inv_sin_theta_p;
          exp_F2 = 2.f * exp_G - exp_F1;

          exp_H = exp_F1 - exp_G;

          FP_PRECISION track_flux_pe = track_flux_p[e];
          exp_H *= wgt_p * tau * length * track_flux_pe;

          /* Compute the change in flux across the segment */
          FP_PRECISION delta_psi = (tau * track_flux_pe - length * src_flat[e]) * exp_F1 - length * length * src_linear[e] * exp_F2;
          track_flux_p[e] = track_flux_pe - delta_psi;
          delta_psi *= wgt_p;

          fsr_flux[e] += delta_psi;
          fsr_flux_x[e] += exp_H * direction[0] +
                           delta_psi * position[0];
          fsr_flux_y[e] += exp_H * direction[1] +
                           delta_psi * position[1];
        }

#ifdef PREFETCH_ENABLED
        __builtin_prefetch(reduced_sources + offset + vec_length, 0, 3);       // 0: read
        __builtin_prefetch(reduced_sources_xyz_0 + offset + vec_length, 0, 3); // 0: read
        __builtin_prefetch(reduced_sources_xyz_1 + offset + vec_length, 0, 3); // 0: read
        __builtin_prefetch(fsr_flux + offset + vec_length, 1, 3);              // 1: write
        __builtin_prefetch(fsr_flux_x + offset + vec_length, 1, 3);            // 1: write
        __builtin_prefetch(fsr_flux_y + offset + vec_length, 1, 3);            // 1: write
#endif
      }
    }
  }

  inline __attribute__((always_inline)) void tallyLSScalarFlux2D_VE(int num_groups,
                                                                    int _num_polar,
                                                                    FP_PRECISION length,
                                                                    const FP_PRECISION *__restrict__ wgt,
                                                                    const FP_PRECISION *__restrict__ direction, //[2]
                                                                    const FP_PRECISION *__restrict__ position,
                                                                    const FP_PRECISION *__restrict__ inv_sin_theta,
                                                                    const FP_PRECISION *__restrict__ sigma_t,
                                                                    const FP_PRECISION *__restrict__ reduced_sources,
                                                                    const FP_PRECISION *__restrict__ reduced_sources_xyz_0,
                                                                    const FP_PRECISION *__restrict__ reduced_sources_xyz_1,
                                                                    FP_PRECISION *__restrict__ fsr_flux,
                                                                    FP_PRECISION *__restrict__ fsr_flux_x,
                                                                    FP_PRECISION *__restrict__ fsr_flux_y,
                                                                    float *__restrict__ track_flux)
  {
    tallyLSScalarFlux2D_VE(num_groups, num_groups, _num_polar, length, wgt, direction, position, inv_sin_theta, sigma_t, reduced_sources, reduced_sources_xyz_0, reduced_sources_xyz_1, fsr_flux, fsr_flux_x, fsr_flux_y, track_flux);
  }

  // --- SIMD LINEAR SOURCE 3D ---
  // _num_groups 必须被 CacheLineByte 整除
  // 关于能群循环Byte计数： 9*8 + 4 = 76
  // source, sigmaT, fsr_flux, fsr_flux_x, fsr_flux_y, fsr_flux_z, track_flux 都是长度为 _num_groups 的数组
  inline __attribute__((always_inline)) void tallyLSScalarFlux3D_VE(int num_groups,
                                                                    FP_PRECISION length,
                                                                    const FP_PRECISION wgt,
                                                                    const FP_PRECISION *__restrict__ direction, // [3]
                                                                    const FP_PRECISION *__restrict__ position,
                                                                    const FP_PRECISION *__restrict__ sigma_t,
                                                                    const FP_PRECISION *__restrict__ reduced_sources,
                                                                    const FP_PRECISION *__restrict__ reduced_sources_xyz_0,
                                                                    const FP_PRECISION *__restrict__ reduced_sources_xyz_1,
                                                                    const FP_PRECISION *__restrict__ reduced_sources_xyz_2,
                                                                    FP_PRECISION *__restrict__ fsr_flux,
                                                                    FP_PRECISION *__restrict__ fsr_flux_x,
                                                                    FP_PRECISION *__restrict__ fsr_flux_y,
                                                                    FP_PRECISION *__restrict__ fsr_flux_z,
                                                                    float *__restrict__ track_flux)
  {
    static_assert(VPUByte == CacheLineByte, "VPUByte must be equal to CacheLineByte");
    /* Compute the segment midpoint (with factor 2 for LS) */
    FP_PRECISION center_x2[3];
    for (int i = 0; i < 3; i++)
      center_x2[i] = 2 * position[i] + length * direction[i];

    constexpr int vec_length = CacheLineByte / sizeof(FP_PRECISION);
    const int _num_vector_lengths = num_groups / vec_length;

    /* Loop over each energy group vector length */
    for (int v = 0; v < _num_vector_lengths; v++)
    {
      const int offset = v * vec_length;
      FP_PRECISION tau_tmp[vec_length] __attribute__((aligned(CacheLineByte)));

/* Loop over energy groups within this vector */
#pragma omp simd aligned(sigma_t : CacheLineByte) safelen(vec_length)
      for (int e = offset; e < offset + vec_length; e++)
        tau_tmp[e - offset] = length * sigma_t[e];

#ifdef PREFETCH_ENABLED
      __builtin_prefetch(sigma_t + offset + vec_length, 0, 3); // 0: read
#endif

#pragma omp simd aligned(reduced_sources, reduced_sources_xyz_0, reduced_sources_xyz_1, reduced_sources_xyz_2, fsr_flux, fsr_flux_x, fsr_flux_y, fsr_flux_z : CacheLineByte) safelen(vec_length)
      for (int e = offset; e < offset + vec_length; e++)
      {
        FP_PRECISION tau = tau_tmp[e - offset];

        FP_PRECISION exp_G;
        // expG_fractional(std::max(FP_PRECISION(1e-8), tau), &exp_G);
        expG_fractional(tau, &exp_G);

        /* Compute exponential F1, F2 and H from G */
        FP_PRECISION exp_F1 = 1.f - tau * exp_G;
        FP_PRECISION exp_F2 = 2.f * exp_G - exp_F1;
        FP_PRECISION exp_H = exp_F1 - exp_G;
        exp_H *= length * track_flux[e] * tau;

        FP_PRECISION src_flat = reduced_sources[e] + reduced_sources_xyz_0[e] * center_x2[0] + reduced_sources_xyz_1[e] * center_x2[1] + reduced_sources_xyz_2[e] * center_x2[2];
        FP_PRECISION src_linear = reduced_sources_xyz_0[e] * direction[0] + reduced_sources_xyz_1[e] * direction[1] + reduced_sources_xyz_2[e] * direction[2];

        /* Compute the change in flux across the segment */
        FP_PRECISION delta_psi = (tau * track_flux[e] - length * src_flat) * exp_F1 - src_linear * length * length * exp_F2;

        track_flux[e] -= delta_psi;

        /* Increment the fsr scalar flux and scalar flux moments */
        fsr_flux[e] += delta_psi * wgt;
        fsr_flux_x[e] += (exp_H * direction[0] + delta_psi * position[0]) * wgt;
        fsr_flux_y[e] += (exp_H * direction[1] + delta_psi * position[1]) * wgt;
        fsr_flux_z[e] += (exp_H * direction[2] + delta_psi * position[2]) * wgt;
      }
#ifdef PREFETCH_ENABLED
      __builtin_prefetch(reduced_sources + offset + vec_length, 0, 3);       // 0: read
      __builtin_prefetch(reduced_sources_xyz_0 + offset + vec_length, 0, 3); // 0: read
      __builtin_prefetch(reduced_sources_xyz_1 + offset + vec_length, 0, 3); // 0: read
      __builtin_prefetch(fsr_flux + offset + vec_length, 1, 3);              // 1: write
      __builtin_prefetch(fsr_flux_x + offset + vec_length, 1, 3);            // 1: write
      __builtin_prefetch(fsr_flux_y + offset + vec_length, 1, 3);            // 1: write
      __builtin_prefetch(fsr_flux_z + offset + vec_length, 1, 3);            // 1: write
#endif
    }
  }

} // namespace mocsimd

#endif // MOCSIMD_TALLYSCALARFLUX_VE_H