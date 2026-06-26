/**
 * @file lss_correlation.h
 * @brief Two-Point Correlation Functions, Power Spectrum Relations,
 *        and Redshift-Space Distortions
 *
 * Reference: Peacock (1999), Dodelson & Schmidt (2020) Ch. 11
 *            Kaiser (1987) MNRAS 227, 1
 */

#ifndef LSS_CORRELATION_H
#define LSS_CORRELATION_H

#include "lss_core.h"
#include "lss_halo.h"

/* === L1: Two-Point Correlation Function xi(r) ===
 *
 * xi(r) = (1/2pi^2) * integral dk k^2 P(k) * sin(kr)/(kr)
 * Power-law: xi(r) = (r/r0)^{-gamma}
 */

double lss_correlation_xi(const CosmologicalParameters *cp,
                          double r, double z, double A_s);
double lss_xi_powerlaw(double r, double r0, double gamma);
double lss_wp_projected(const CosmologicalParameters *cp,
                        double rp, double pi_max, double z, double A_s);
double lss_angular_correlation(const CosmologicalParameters *cp,
                                double theta, double z_mean,
                                double sigma_z, double A_s);

/* === L2: Comoving Distances ===
 *
 * chi(z) = (c/H0) * integral dz'/E(z')
 * dVc/(dz dOmega) = chi^2 * (c/H0) / E(z)
 */

double lss_comoving_distance(const CosmologicalParameters *cp, double z);
double lss_comoving_volume_element(const CosmologicalParameters *cp, double z);
double lss_angular_diameter_distance(const CosmologicalParameters *cp, double z);
double lss_luminosity_distance(const CosmologicalParameters *cp, double z);

/* === L3: Galaxy Power Spectrum and Bias ===
 *
 * P_gg(k) = b^2 * P_mm(k)
 * P_gm(k) = b * r_cc * P_mm(k)
 */

double lss_galaxy_power_spectrum(const CosmologicalParameters *cp,
                                  double k, double z, double A_s, double b);
double lss_cross_power_spectrum(const CosmologicalParameters *cp,
                                 double k, double z, double A_s,
                                 double b, double r_cc);
double lss_effective_bias(const CosmologicalParameters *cp,
                          double z, double A_s,
                          double M_min, double sigma_logM,
                          double M0, double M1, double alpha);

/* === L4: Redshift-Space Distortions - Kaiser Effect ===
 *
 * P_s(k,mu) = (1+beta*mu^2)^2 * P_r(k)
 * P_0 = (1 + 2beta/3 + beta^2/5) * P_r  (monopole)
 * P_2 = (4beta/3 + 4beta^2/7) * P_r     (quadrupole)
 * P_4 = (8beta^2/35) * P_r              (hexadecapole)
 */

double lss_rsd_power_spectrum(const CosmologicalParameters *cp,
                               double k, double mu, double z,
                               double A_s, double beta);
double lss_rsd_monopole(const CosmologicalParameters *cp,
                         double k, double z, double A_s, double beta);
double lss_rsd_quadrupole(const CosmologicalParameters *cp,
                           double k, double z, double A_s, double beta);
double lss_rsd_hexadecapole(const CosmologicalParameters *cp,
                             double k, double z, double A_s, double beta);

/* === L8: Nonlinear RSD (Dispersion Models) ===
 *
 * Gaussian: P_s * exp(-k^2*mu^2*sigma_v^2/2)
 * Lorentzian: P_s / (1 + k^2*mu^2*sigma_v^2/2)
 */

double lss_rsd_dispersion_model(const CosmologicalParameters *cp,
                                 double k, double mu, double z,
                                 double A_s, double beta, double sigma_v);
double lss_rsd_lorentzian_model(const CosmologicalParameters *cp,
                                 double k, double mu, double z,
                                 double A_s, double beta, double sigma_v);

typedef struct {
    double r;
    double z;
    double xi;
    double wp;
    double P_gg;
    double P_0;
    double P_2;
    double P_4;
} CorrelationResult;

CorrelationResult lss_correlation_full(const CosmologicalParameters *cp,
                                        double r, double z, double A_s,
                                        double bias, double beta, double sigma_v);

#endif /* LSS_CORRELATION_H */