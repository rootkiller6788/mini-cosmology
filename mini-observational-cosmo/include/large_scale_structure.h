#ifndef LARGE_SCALE_STRUCTURE_H
#define LARGE_SCALE_STRUCTURE_H

#include "cosmology.h"

/* ============================================================================
 * Large-Scale Structure of the Universe
 * ============================================================================
 *
 * L1: Galaxy correlation function, power spectrum
 * L2: Baryon Acoustic Oscillations (BAO) as standard ruler
 * L3: Limber approximation, angular power spectrum
 * L4: Linear growth, Kaiser effect, redshift-space distortions
 * L5: Halo model, HOD, bias models
 * L6: BAO fitting, Alcock-Paczynski test
 * L7: Galaxy survey forecasts (DESI, Euclid, Vera Rubin)
 *
 * Reference: Peacock, "Cosmological Physics" (1999)
 *            Dodelson & Schmidt (2020) Ch. 8-11
 *            Eisenstein & Hu, ApJ 496, 605 (1998)
 *            Cole+ (2dFGRS), MNRAS 362, 505 (2005)
 * ============================================================================ */

/* --- L1: Matter Power Spectrum --- */

/**
 * Linear matter power spectrum P(k) [Mpc^3/h^3].
 *
 * P(k, z) = A_s * (k/k_pivot)^{n_s - 1} * T^2(k) * D^2(z)
 *
 * where T(k) is the transfer function (BBKS or Eisenstein-Hu).
 *
 * L1: The power spectrum is the Fourier transform of the 2-point
 * correlation function. It encodes the statistical properties of
 * the density field at all scales.
 *
 * P(k) ~ k^{n_s} at large scales (primordial)
 * P(k) ~ k^{n_s-4} * ln^2(k) at small scales (processed by CDM)
 */
double lss_linear_power_spectrum(const CosmoParams *p, double k, double z);

/**
 * BBKS transfer function (Bardeen, Bond, Kaiser, Szalay 1986).
 *
 * T(q) = ln(1+2.34q)/(2.34q) * [1 + 3.89q + (16.1q)^2
 *                                + (5.46q)^3 + (6.71q)^4]^{-1/4}
 *
 * where q = k/(Gamma * h), Gamma = Omega_m * h
 *
 * L4: Transfer function — how primordial fluctuations are modified
 * by physical processes (radiation pressure, Silk damping, free streaming).
 */
double lss_transfer_function_bbks(double k, const CosmoParams *p);

/**
 * Eisenstein-Hu transfer function with BAO wiggles.
 *
 * Includes the effect of baryons on the transfer function, producing
 * the characteristic acoustic oscillations at k ~ 0.05-0.3 h/Mpc.
 *
 * Reference: Eisenstein & Hu, ApJ 496, 605 (1998)
 */
double lss_transfer_function_eh(double k, const CosmoParams *p);

/* --- L1: Two-point Correlation Function --- */

/**
 * Galaxy two-point correlation function xi(r) [dimensionless].
 *
 * xi(r) = (1/2pi^2) * integral_0^inf P(k) * [sin(kr)/(kr)] * k^2 dk
 *
 * L1: Measures excess probability dP = n^2*[1+xi(r)]*dV1*dV2 of
 * finding two galaxies separated by distance r.
 *
 * Observed: xi(r) ~ (r/r0)^{-gamma} with r0 ~ 5 h^{-1} Mpc, gamma ~ 1.8
 */
double lss_correlation_function(const CosmoParams *p, double r_mpch, double z);

/**
 * Angular correlation function w(theta).
 *
 * w(theta) = Limber projection of xi(r) along the line of sight.
 *
 * L3: Angular clustering is the 2D projection of 3D clustering.
 * Limber (1953) approximation for small angles.
 */
double lss_angular_correlation(const CosmoParams *p,
                                double theta_arcmin, double z_mean);

/* --- L2: Baryon Acoustic Oscillations --- */

/**
 * BAO characteristic scale: sound horizon at drag epoch.
 *
 * r_d = integral_{z_drag}^{inf} c_s(z) / H(z) dz
 *
 * where c_s(z) ≈ c/sqrt(3*(1+3*rho_b/(4*rho_gamma))) is
 * the sound speed in the photon-baryon plasma.
 *
 * L2: Standard ruler — r_d ~ 147 Mpc (comoving) is imprinted
 * in the galaxy distribution, providing a fixed length scale
 * at all redshifts.
 *
 * Reference: Eisenstein+ (SDSS), ApJ 633, 560 (2005)
 */
double lss_sound_horizon_drag(const CosmoParams *p);

/**
 * BAO distance constraints: alpha_perp and alpha_par.
 *
 * alpha_perp = D_M(z) / r_d * (r_d_fid / D_M_fid(z))
 * alpha_par  = D_H(z) / r_d * (r_d_fid / D_H_fid(z))
 *
 * where D_M(z) = transverse comoving distance, D_H(z) = c/H(z).
 *
 * BAO measurements constrain the combination:
 *   D_V(z) = [z*D_M^2(z)*D_H(z)]^{1/3}
 */
double lss_bao_dv(const CosmoParams *p, double z);

/**
 * Alcock-Paczynski (AP) test:
 *
 * If the wrong cosmology is assumed to convert redshifts and angles
 * to distances, an isotropic feature (like BAO) will appear anisotropic.
 *
 * AP parameter: F_AP(z) = (1+z)*D_A(z)*H(z)/c
 * In the true cosmology, F_AP = 1.
 *
 * Reference: Alcock & Paczynski, Nature 281, 358 (1979)
 */
double lss_alcock_paczynski_F(const CosmoParams *p, double z);

/* --- L4: Redshift-Space Distortions --- */

/**
 * Kaiser effect: linear RSD enhancement of power spectrum.
 *
 * P_s(k, mu) = (b + f*mu^2)^2 * P_r(k)
 *
 * where b = galaxy bias, f = growth rate, mu = k_parallel/k.
 *
 * L4: Peculiar velocities compress structure along the line of sight,
 * boosting the power spectrum in redshift space.
 *
 * Reference: Kaiser, MNRAS 227, 1 (1987)
 */
double lss_rsd_power_multipole(const CosmoParams *p, double k,
                                double z, double bias, int ell);

/* --- L2: Galaxy Bias --- */

/**
 * Linear galaxy bias: b = delta_g / delta_m
 *
 * Galaxies are biased tracers of the dark matter density field.
 * More massive halos are more strongly clustered (higher bias).
 *
 * b(M, z) = 1 + (nu^2 - 1) / delta_c  (Press-Schechter peak-background split)
 *
 * where nu = delta_c / sigma(M,z) is the peak height.
 *
 * Reference: Kaiser, ApJ 284, L9 (1984)
 *            Mo & White, MNRAS 282, 347 (1996)
 */
double lss_galaxy_bias_linear(const CosmoParams *p, double M_min_solar, double z);

/**
 * Scale-dependent bias from peak-background split.
 *
 * b(k) = b_0 + b_1 * k^2 + ... (higher-derivative bias)
 *
 * L5: On small scales, bias becomes scale-dependent due to
 * nonlinear evolution and exclusion effects.
 */
double lss_galaxy_bias_scale_dependent(const CosmoParams *p,
                                        double k, double M_min_solar, double z);

/* --- L3: Limber Approximation --- */

/**
 * Limber equation: project 3D power spectrum to 2D angular power spectrum.
 *
 * C_l = integral dz H(z)/c * [W(z)/chi(z)]^2 * P(l/chi(z), z)
 *
 * where W(z) is a radial selection function (window).
 *
 * Valid for l >> 1 (small angular scales).
 *
 * Reference: Limber, ApJ 117, 134 (1953)
 *            Kaiser, ApJ 388, 272 (1992)
 */
double lss_limber_Cl(const CosmoParams *p, int l,
                      double (*window)(double z, void *params),
                      void *window_params);

/**
 * Schechter luminosity function.
 *
 * phi(L) dL = phi_star * (L/L_star)^alpha * exp(-L/L_star) * dL/L_star
 *
 * L6: Canonical form of galaxy luminosity function. The exponential
 * cutoff at L >> L_star and power-law at L << L_star.
 *
 * Reference: Schechter, ApJ 203, 297 (1976)
 */
double lss_schechter_lf(double L, double phi_star, double L_star, double alpha);

/**
 * Halo mass function (Press-Schechter or Sheth-Tormen).
 *
 * dn/dM dM = (rho_bar/M) * f(nu) * d ln sigma^{-1}/dM dM
 *
 * where nu = delta_c / sigma(M).
 *
 * L5: Number density of dark matter halos as function of mass.
 *
 * Reference: Press & Schechter, ApJ 187, 425 (1974)
 *            Sheth & Tormen, MNRAS 308, 119 (1999)
 */
double lss_halo_mass_function(const CosmoParams *p, double M_solar, double z);

#endif /* LARGE_SCALE_STRUCTURE_H */
