/**
 * @file lss_statistics.h
 * @brief Statistical Descriptors: Counts-in-Cells, Peak Statistics,
 *        Excursion Set Theory, Higher-Order Clustering
 *
 * Reference: Peacock (1999) Ch. 16; BBKS (1986) ApJ 304, 15;
 *            Peebles (1980); Bernardeau+ (2002) Phys. Rep. 367, 1
 */

#ifndef LSS_STATISTICS_H
#define LSS_STATISTICS_H

#include "lss_core.h"

/* === L1: Counts-in-Cells === */
double lss_cell_variance(const CosmologicalParameters *cp, double V, double A_s);
double lss_cell_variance_gaussian(const CosmologicalParameters *cp, double V, double A_s);
double lss_bar_xi_volume(const CosmologicalParameters *cp, double R, double z, double A_s);

/* === L2/L4: Peak Statistics (BBKS 1986) ===
 *
 * Spectral moments:
 *   sigma_j^2 = (1/2pi^2) integral dk k^{2+2j} P(k) |W(kR)|^2
 * Characteristic scales:
 *   R_* = sqrt(3) * sigma_1 / sigma_2
 *   gamma = sigma_1^2 / (sigma_0 * sigma_2)
 * Peak density N_pk(nu) [Mpc^{-3}]
 */
double lss_spectral_moment(const CosmologicalParameters *cp, double R, int j, double A_s);
double lss_bbks_Rstar(const CosmologicalParameters *cp, double R, double A_s);
double lss_bbks_gamma(const CosmologicalParameters *cp, double R, double A_s);
double lss_peak_density(const CosmologicalParameters *cp, double R, double nu, double A_s);
double lss_peak_density_asymptotic(double Rstar, double nu);
double lss_peak_density_integrand(double x, double nu, double gamma);

/* === L3: Excursion Set / First-Crossing ===
 *
 * f(S) dS = (delta_c / sqrt(2pi S^3)) exp(-delta_c^2/(2S)) dS  (constant barrier)
 * B(S) = sqrt(a)*delta_c*[1 + beta*(S/(a*delta_c^2))^q]  (moving barrier)
 */
double lss_first_crossing_const(double S, double delta_c);
double lss_first_crossing_moving(double S, double delta_c, double a, double beta, double q);
double lss_fcrossing_to_massfunc(const CosmologicalParameters *cp,
                                  double M, double S, double A_s,
                                  double delta_c, double a, double beta, double q);

/* === L1: Higher-Order Cumulants ===
 *
 * S_3 = 34/7 + d ln sigma^2 / d ln R  (skewness)
 * S_4 from Bernardeau (1994)          (kurtosis)
 */
double lss_skewness_S3(const CosmologicalParameters *cp, double R, double A_s);
double lss_kurtosis_S4(const CosmologicalParameters *cp, double R, double A_s);
double lss_lognormal_sigma(double sigma_linear);
double lss_void_probability_poisson(double mean_count);

#endif /* LSS_STATISTICS_H */
