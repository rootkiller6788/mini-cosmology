/**
 * @file lss_halo.h
 * @brief Halo Model: Mass Functions, Bias, and Halo Properties
 *
 * Reference: Mo, van den Bosch & White (2010) "Galaxy Formation", Ch. 7
 *            Press & Schechter (1974) ApJ 187, 425
 *            Sheth & Tormen (1999) MNRAS 308, 119
 *            Tinker+ (2008) ApJ 688, 709
 *
 * The halo model describes the abundance, clustering, and internal
 * structure of dark matter halos in a semi-analytic framework.
 *
 * Knowledge coverage:
 *   L1: Halo mass M, virial radius r_vir, concentration c, mass function dn/dM
 *   L2: Press-Schechter formalism, excursion set theory
 *   L3: Gaussian random fields, barrier crossing
 *   L4: Spherical collapse model, ellipsoidal collapse
 *   L6: Halo mass function, halo bias
 *   L7: Halo Occupation Distribution (HOD) basics
 */

#ifndef LSS_HALO_H
#define LSS_HALO_H

#include "lss_core.h"

/* =========================================================================
 * L1: Virial Overdensity and Halo Radius
 * =========================================================================
 *
 * For Lambda-CDM, the virial overdensity (Bryan & Norman 1998):
 *   Delta_vir = 18*pi^2 + 82*x - 39*x^2
 *   where x = Omega_m(z) - 1
 *
 * Virial radius from halo mass:
 *   M = (4*pi/3) * r_vir^3 * rho_crit(z) * Delta_vir(z) * Omega_m(z)
 */

/** Virial overdensity relative to mean matter density.
 *  Bryan & Norman (1998) fitting formula for Lambda-CDM.
 *  @param Omega_m_z  Omega_m at redshift z
 *  @return Delta_vir
 */
double lss_virial_overdensity(double Omega_m_z);

/** Virial radius for a halo of mass M at redshift z.
 *  r_vir = [3M / (4*pi * Delta_vir * rho_crit(z) * Omega_m(z))]^{1/3}
 *  @param cp   Cosmological parameters
 *  @param M    Halo mass [M_sun h^{-1}]
 *  @param z    Redshift
 *  @return r_vir [Mpc h^{-1}]
 */
double lss_virial_radius(const CosmologicalParameters *cp, double M, double z);

/** Critical density at redshift z: rho_crit(z) = 3H^2(z)/(8*pi*G).
 *  Returns [M_sun h^2 Mpc^{-3}].
 */
double lss_critical_density(const CosmologicalParameters *cp, double z);

/** Mean matter density: bar_rho_m(z) = Omega_m * rho_crit(0) * (1+z)^3. */
double lss_mean_matter_density(const CosmologicalParameters *cp, double z);

/* =========================================================================
 * L3: Mass Variance sigma(M)
 * =========================================================================
 *
 * sigma^2(M) = (1/2*pi^2) * integral_0^inf dk k^2 P(k) |W_tilde(kR)|^2
 *
 * R = [3M / (4*pi*bar_rho_m)]^{1/3}  (Lagrangian radius)
 *
 * W_tilde(x) = 3*(sin x - x*cos x) / x^3  (Fourier-space top-hat)
 */

/** Top-hat window function in Fourier space. x = k*R. */
double lss_tophat_window(double x);

/** Gaussian window: W_G(kR) = exp(-k^2*R^2 / 2). */
double lss_gaussian_window(double kR);

/** RMS mass fluctuation sigma(M) via numerical integration.
 *  @param cp   Cosmological parameters
 *  @param M    Mass [M_sun h^{-1}]
 *  @param A_s  Primordial amplitude
 *  @return sigma(M)
 */
double lss_sigma_M(const CosmologicalParameters *cp, double M, double A_s);

/** sigma_8 computed by integration over P(k). */
double lss_sigma_8_measured(const CosmologicalParameters *cp, double A_s);

/** Logarithmic derivative d ln(sigma) / d ln(M).
 *  Computed via central finite difference.
 */
double lss_dlnsigma_dlnM(const CosmologicalParameters *cp, double M, double A_s);

/* =========================================================================
 * L4/L6: Halo Mass Functions
 * =========================================================================
 *
 * Press-Schechter (1974):
 *   dn/dM = sqrt(2/pi) * (bar_rho_m/M^2) * (delta_c/sigma) *
 *           |d ln sigma / d ln M| * exp(-delta_c^2 / (2*sigma^2))
 *
 * Critical overdensity delta_c = 1.686 (EdS); weakly cosmology-dependent.
 *
 * Sheth-Tormen (1999) fitting function for ellipsoidal collapse:
 *   nu*f(nu) = A * sqrt(2*a*nu/pi) * [1 + (a*nu)^{-p}] * exp(-a*nu/2)
 *   where nu = (delta_c/sigma)^2
 *
 * Tinker+ (2008): N-body calibrated with redshift-dependent parameters.
 */

/** Press-Schechter halo mass function dn/dM [h^4 M_sun^{-1} Mpc^{-3}]. */
double lss_mass_function_PS(const CosmologicalParameters *cp,
                            double M, double z, double A_s);

/** Sheth-Tormen (1999) ellipsoidal collapse mass function. */
double lss_mass_function_ST(const CosmologicalParameters *cp,
                            double M, double z, double A_s);

/** Tinker+ (2008) mass function with simulation-calibrated parameters.
 *  @param Delta  Overdensity convention (200, 500, 2500)
 */
double lss_mass_function_Tinker(const CosmologicalParameters *cp,
                                 double M, double z, double A_s, double Delta);

/** Press-Schechter multiplicity function f(sigma). */
double lss_multiplicity_PS(double nu);

/** Sheth-Tormen multiplicity function nu*f(nu). */
double lss_multiplicity_ST(double nu);

/* =========================================================================
 * L2/L6: Halo Bias
 * =========================================================================
 *
 * Linear halo bias relates halo overdensity to matter overdensity:
 *   delta_h(x) = b(M) * delta_m(x)
 *
 * Press-Schechter (peak-background split):
 *   b_PS = 1 + (nu^2 - 1) / delta_c
 *
 * Sheth-Tormen (1999) ellipsoidal collapse bias:
 *   b_ST = 1 + (a*nu - 1)/delta_c + 2*p/(delta_c*(1 + (a*nu)^p))
 *
 * Tinker+ (2010): N-body calibrated.
 */

/** Press-Schechter linear halo bias b(M). */
double lss_bias_PS(const CosmologicalParameters *cp, double M, double A_s);

/** Sheth-Tormen (1999) linear halo bias. */
double lss_bias_ST(const CosmologicalParameters *cp, double M, double A_s);

/** Tinker+ (2010) N-body calibrated bias.
 *  @param Delta  Overdensity convention
 */
double lss_bias_Tinker(const CosmologicalParameters *cp,
                       double M, double z, double A_s, double Delta);

/* =========================================================================
 * L3: Halo Concentration-Mass Relation
 * =========================================================================
 *
 * c(M) = r_vir / r_s  determines the NFW profile shape.
 *
 * Duffy+ (2008) calibration from N-body:
 *   c = A * (M / M_piv)^B * (1+z)^C
 */

/** Duffy+ (2008) concentration-mass relation for relaxed halos. */
double lss_concentration_Duffy(const CosmologicalParameters *cp,
                                double M, double z);

/** Characteristic density of NFW profile:
 *  rho_s = M / [4*pi * r_s^3 * (ln(1+c) - c/(1+c))]
 *  where r_s = r_vir / c.
 */
double lss_nfw_rho_s(const CosmologicalParameters *cp,
                     double M, double z);

/* =========================================================================
 * L7: Halo Occupation Distribution (HOD)
 * =========================================================================
 *
 * Mean number of galaxies in a halo:
 *   <N>(M) = <N_cen>(M) + <N_sat>(M)
 */

/** Mean central galaxy occupation (erf step function). */
double lss_hod_Ncen(double M, double M_min, double sigma_logM);

/** Mean satellite occupation (power law). */
double lss_hod_Nsat(double M, double M0, double M1, double alpha);

typedef struct {
    double M;
    double z;
    double r_vir;
    double c;
    double sigma_M;
    double b_PS;
    double b_ST;
    double dn_dM_PS;
    double dn_dM_ST;
    double rho_s;
} HaloProperties;

HaloProperties lss_halo_properties_full(const CosmologicalParameters *cp,
                                         double M, double z, double A_s);

#endif /* LSS_HALO_H */
