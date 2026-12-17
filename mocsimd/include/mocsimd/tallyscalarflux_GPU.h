#ifndef MOCSIMD_TALLYSCALARFLUX_GPU_H
#define MOCSIMD_TALLYSCALARFLUX_GPU_H

#include "exponentials.h"
#include <cstdio>

namespace mocsimd
{

  __device__ inline __attribute__((always_inline)) void tallyScalarFlux2D_GPU(int e,
                                                                              int p,
                                                                              int group_stride,
                                                                              FP_PRECISION length,
                                                                              const FP_PRECISION *__restrict__ wgt,
                                                                              const FP_PRECISION *__restrict__ inv_sin_theta,
                                                                              const FP_PRECISION *__restrict__ source,
                                                                              const FP_PRECISION *__restrict__ sigmaT,
                                                                              FP_PRECISION &fsr_flux_e,
                                                                              float *__restrict__ track_flux)
  {
    const FP_PRECISION inv_sin_theta_p = inv_sin_theta[p];
    const FP_PRECISION wgt_p = wgt[p];
    float *__restrict__ track_flux_p = &track_flux[p * group_stride];

    FP_PRECISION tau = sigmaT[e] * length;

    /* Compute the exponential */
    FP_PRECISION exp_F1;
    expF1_fractional(tau * inv_sin_theta_p, &exp_F1);

    exp_F1 *= inv_sin_theta_p;

    /* Compute attenuation of the track angular flux */
    FP_PRECISION delta_psi = (tau * track_flux_p[e] - length * source[e]) * exp_F1;

    track_flux_p[e] -= delta_psi;

    atomicAdd_block(&fsr_flux_e, delta_psi * wgt_p);
  }

  __device__ inline __attribute__((always_inline)) void tallyScalarFlux2D_GPU_polar_serial(int e,
                                                                                           int group_stride,
                                                                                           int _num_polar_2,
                                                                                           FP_PRECISION length,
                                                                                           const FP_PRECISION *__restrict__ wgt,
                                                                                           const FP_PRECISION *__restrict__ inv_sin_theta,
                                                                                           const FP_PRECISION *__restrict__ source,
                                                                                           const FP_PRECISION *__restrict__ sigmaT,
                                                                                           FP_PRECISION  &fsr_flux_e,
                                                                                           float *__restrict__ track_flux)
  {
    for (int p = 0; p < _num_polar_2; ++p)
    {
      const FP_PRECISION inv_sin_theta_p = inv_sin_theta[p];
      const FP_PRECISION wgt_p = wgt[p];
      float *__restrict__ track_flux_p = &track_flux[p * group_stride];

      FP_PRECISION tau = sigmaT[e] * length;

      /* Compute the exponential */
      FP_PRECISION exp_F1;
      expF1_fractional(tau * inv_sin_theta_p, &exp_F1);

      exp_F1 *= inv_sin_theta_p;

      /* Compute attenuation of the track angular flux */
      FP_PRECISION delta_psi = (tau * track_flux_p[e] - length * source[e]) * exp_F1;

      track_flux_p[e] -= delta_psi;

      fsr_flux_e += delta_psi * wgt_p;
    }
  }
} // namespace mocsimd

#endif // MOCSIMD_TALLYSCALARFLUX_H
