#ifndef DISTANCE_MEASURES_H
#define DISTANCE_MEASURES_H

#include "cosmology.h"

/* ============================================================================
 * Distance Measures in Observational Cosmology
 * ============================================================================
 *
 * L1: Distance ladder rungs (parallax, Cepheids, SNe Ia, Tully-Fisher)
 * L2: Standard candles and standard rulers
 * L4: Etherington reciprocity theorem
 * L5: K-correction, evolution correction
 * L6: Hubble diagram construction
 *
 * This module implements the cosmic distance ladder — the chain of
 * distance indicators that calibrate cosmological distances from
 * parallax (~pc) to SNe Ia (~Gpc).
 *
 * Reference: Rowan-Robinson, "The Cosmological Distance Ladder" (1985)
 *            Riess et al., ApJ 876, 85 (2019) — H0 tension
 *            Freedman et al., ApJ 882, 34 (2019)
 * ============================================================================ */

/* --- L1: Distance Ladder Rungs --- */

/**
 * Trigonometric parallax distance.
 *
 * d [pc] = 1 / p [arcsec]
 *
 * L1: The first rung of the distance ladder. Hipparcos and Gaia measure
 * parallax angles to ~10 microarcsec precision, calibrating Cepheids.
 */
double dm_parallax_distance(double parallax_mas);

/**
 * Cepheid period-luminosity relation (Leavitt law).
 *
 * M_V = alpha * (log10(P) - 1) + beta
 * where P is the pulsation period in days.
 *
 * L2: Standard candle — Cepheids with known periods have known luminosity,
 * allowing distance measurement to ~20 Mpc.
 *
 * Reference: Leavitt (1908), Leavitt & Pickering (1912)
 */
double dm_cepheid_absolute_magnitude(double period_days, double alpha, double beta);

/**
 * Cepheid distance from apparent magnitude m and absolute magnitude M.
 *
 * d [pc] = 10^{(m - M + 5) / 5}
 *
 * L4: Distance modulus relation.
 */
double dm_cepheid_distance(double apparent_mag, double absolute_mag);

/**
 * Tully-Fisher relation for spiral galaxies.
 *
 * L ∝ V_max^alpha,  alpha ~ 3-4
 * M_B = -20.0 - 7.5 * (log10(W) - 2.5)  (I-band calibration)
 *
 * L2: Standard candle — galaxy rotation speed correlates with luminosity.
 *
 * Reference: Tully & Fisher, A&A 54, 661 (1977)
 */
double dm_tully_fisher_absolute_magnitude(double line_width_kms, double a, double b);

/**
 * Type Ia Supernova as standardizable candle.
 *
 * SNe Ia are calibrated using the light curve width-luminosity relation
 * (Phillips relation). After stretch and color correction, they have
 * intrinsic scatter ~0.15 mag.
 *
 * mu = m_B^* - M_B + alpha*x1 - beta*c
 *
 * where x1 = stretch, c = color, alpha, beta are nuisance parameters.
 *
 * L5: The key probe of cosmic acceleration.
 *
 * Reference: Phillips, ApJ 413, L105 (1993)
 *            Perlmutter+ (1999), Riess+ (1998), Schmidt+ (1998)
 */
double dm_snia_distance_modulus(double mB_star, double M_B,
                                 double x1, double c,
                                 double alpha, double beta);

/**
 * Standard siren: gravitational wave distance measurement.
 *
 * From GW inspiral (chirp), dL can be measured directly without
 * distance ladder calibration if the source redshift is obtained
 * from an EM counterpart.
 *
 * dL = 5c/(96*pi^2*f^2*dot_f) * (G*M_chirp/c^3)^{5/3}
 *
 * L7 Application: Multi-messenger cosmology with GW170817.
 *
 * Reference: Schutz, Nature 323, 310 (1986)
 *            Abbott+ (LIGO/Virgo), Nature 551, 85 (2017)
 */
double dm_standard_siren_distance(double chirp_mass_solar,
                                   double f_gw_Hz, double fdot_gw);

/* --- L4: Etherington Reciprocity --- */

/**
 * Etherington reciprocity theorem (1933):
 *
 *   dL = (1+z)^2 * dA
 *
 * This is a purely geometric result following from conservation of
 * phase-space density (Liouville's theorem) and the fact that light
 * travels on null geodesics. It holds in ANY metric theory of gravity.
 *
 * This function verifies the relation numerically for a given cosmology.
 *
 * Return value: |dL - (1+z)^2*dA| / dL (fractional deviation)
 * Should be < 1e-14 for self-consistent cosmology.
 */
double dm_etherington_test(const CosmoParams *p, double z);

/* --- L5: K-correction and Evolutionary Corrections --- */

/**
 * K-correction: accounts for the shift of the spectral energy distribution
 * due to cosmological redshift when observing through a fixed filter bandpass.
 *
 * K(z) = -2.5 * (1 + alpha_nu) * log10(1+z)
 *
 * where F_nu ∝ nu^{alpha_nu} is the intrinsic spectral shape.
 *
 * L5: Required for converting observed to absolute magnitudes at z>0.
 *
 * Reference: Humason, Mayall & Sandage (1956), Oke & Sandage (1968)
 */
double dm_k_correction(double z, double alpha_nu);

/**
 * Evolution correction e(z): accounts for luminosity evolution of the
 * source population (e.g., galaxies were brighter in the past).
 *
 * e(z) = e_fold * z  (linear approximation)
 *
 * L5: Separating cosmology from astrophysics in magnitude-redshift relation.
 */
double dm_evolution_correction(double z, double e_fold);

/* --- L6: Hubble Diagram --- */

/**
 * Construct a Hubble diagram: mu(z) for a set of standard candles.
 *
 * The Hubble diagram at low z: cz = H0 * d, proving expansion.
 * At high z: deviation from linearity reveals cosmic acceleration.
 *
 * This function computes the theoretical distance modulus for an array
 * of redshifts and stores results.
 *
 * Reference: Hubble, PNAS 15, 168 (1929); Riess+ 1998; Perlmutter+ 1999
 */
void dm_hubble_diagram(const CosmoParams *p,
                        const double *z_array, int n_z,
                        double *mu_theory);

/**
 * Fit H0 from low-redshift Hubble diagram.
 *
 * At z << 1: mu(z) ≈ 5*log10(cz/H0) + 25
 * → H0 ≈ cz / 10^{0.2*(mu - 25)}
 *
 * Returns best-fit H0 via least-squares.
 */
double dm_fit_h0_from_hubble_diagram(const double *z_array,
                                      const double *mu_obs,
                                      int n_data);

/**
 * Magnitude limit volume calculation for a survey.
 *
 * V_max(m_lim, L_min) = integral_0^{z_max(m_lim, L_min)} dV/dz dz
 *
 * Used for computing luminosity functions via the 1/V_max method.
 *
 * Reference: Schmidt (1968), Felten (1976)
 */
double dm_vmax_volume(const CosmoParams *p, double m_lim,
                       double M_min, double z_max);

/**
 * Lookback time in conformal time units.
 *
 * eta(z) = integral_z^inf dz' / H(z')  (conformal time)
 *
 * L3: Conformal time — the comoving distance light travels since Big Bang.
 */
double dm_conformal_time(const CosmoParams *p, double z);

/**
 * Particle horizon at redshift z [Mpc].
 *
 * The maximum comoving distance from which light could have reached
 * an observer at redshift z since the Big Bang.
 */
double dm_particle_horizon(const CosmoParams *p, double z);

/**
 * Event horizon at redshift z [Mpc].
 *
 * The maximum comoving distance light emitted at redshift z will ever
 * reach an observer at z=0.
 */
double dm_event_horizon(const CosmoParams *p, double z);

#endif /* DISTANCE_MEASURES_H */
