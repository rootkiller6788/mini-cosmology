#ifndef LENSING_H
#define LENSING_H

#include "cosmology.h"

/* ============================================================================
 * Gravitational Lensing in Cosmology
 * ============================================================================
 *
 * L1: Lens equation, Einstein radius, convergence, shear
 * L2: Strong vs weak lensing regimes
 * L3: Lens potential, deflection angle from Fermat''s principle
 * L4: Einstein''s deflection formula, multiple image theorem
 * L5: Singular isothermal sphere (SIS), NFW profile lens models
 * L6: Einstein ring, Einstein cross, cosmic telescope
 * L7: Weak lensing as probe of dark matter and dark energy
 *
 * Reference: Schneider, Ehlers & Falco, "Gravitational Lenses" (1992)
 *            Bartelmann & Schneider, Phys. Rep. 340, 291 (2001)
 *            Narayan & Bartelmann, "Lectures on Gravitational Lensing" (1996)
 * ============================================================================ */

/* --- L1: Lens Geometry --- */

/**
 * Lens system geometry.
 *
 * A lens at redshift z_L deflects light from a source at z_S.
 * Observations: angular positions theta (image), beta (source),
 * Einstein radius theta_E.
 */
typedef struct {
    double z_lens;          /**< Lens redshift */
    double z_source;        /**< Source redshift */
    double D_l;             /**< Angular diameter distance to lens [Mpc] */
    double D_s;             /**< Angular diameter distance to source [Mpc] */
    double D_ls;            /**< Angular diameter distance lens→source [Mpc] */
    double sigma_v;         /**< Velocity dispersion for SIS model [km/s] */
    double mass;            /**< Lens mass [M_sun] */
} LensSystem;

/** Initialize lens system from cosmology + redshifts */
LensSystem lens_init(const CosmoParams *p, double z_lens, double z_source);

/* --- L4: Einstein Deflection --- */

/**
 * Einstein deflection angle (point mass).
 *
 * alpha_hat = 4*G*M / (c^2 * xi)
 *
 * where xi is the impact parameter (physical distance at lens plane).
 *
 * L4: General Relativity prediction — light deflection is twice the
 * Newtonian expectation. Confirmed by Eddington (1919).
 *
 * Reference: Einstein, Science 84, 506 (1936)
 */
double lens_deflection_point_mass(double M_sun, double xi_Mpc);

/**
 * Einstein radius for point mass lens.
 *
 * theta_E = sqrt( (4*G*M/c^2) * (D_ls / (D_l * D_s)) )
 *
 * L6: Classic Einstein ring — when source, lens, observer are aligned,
 * the image is a ring of angular radius theta_E.
 */
double lens_einstein_radius_point_mass(double M_sun,
                                        double D_l, double D_s, double D_ls);

/**
 * Einstein radius for Singular Isothermal Sphere (SIS).
 *
 * theta_E = 4*pi * (sigma_v/c)^2 * D_ls / D_s
 *
 * SIS: rho(r) = sigma_v^2 / (2*pi*G*r^2)
 * Good model for early-type galaxy lenses.
 *
 * L6: Galaxy-scale strong lensing → multiple images, arcs, Einstein rings.
 */
double lens_einstein_radius_sis(double sigma_v_kms,
                                 double D_l, double D_s, double D_ls);

/* --- L2: Lens Equation --- */

/**
 * Lens equation for axisymmetric lenses.
 *
 * beta = theta - alpha(theta) * D_ls / D_s
 *
 * where beta = source position, theta = image position.
 *
 * For SIS: alpha(theta) = theta_E * sign(theta)
 *
 * L2: Multiple imaging occurs when lens equation has multiple solutions.
 * Odd number of images theorem (Burke 1981).
 */

/**
 * Solve lens equation for SIS, returning image positions.
 *
 * For |beta| < theta_E: two images at theta = beta ± theta_E
 * For |beta| > theta_E: one image at theta = beta + theta_E (beta>0)
 *
 * Returns number of images (1 or 2).
 */
int lens_solve_sis(double beta_arcsec, double theta_E_arcsec,
                    double *image1, double *image2);

/* --- L3: Convergence and Shear --- */

/**
 * Critical surface mass density.
 *
 * Sigma_crit = c^2/(4*pi*G) * D_s/(D_l*D_ls)
 *
 * L3: When the projected surface density exceeds Sigma_crit,
 * multiple imaging is possible (sufficient condition for strong lensing).
 *
 * Sigma_crit [M_sun/Mpc^2]
 */
double lens_sigma_crit(double D_l, double D_s, double D_ls);

/**
 * Convergence kappa(theta) = Sigma(theta) / Sigma_crit
 *
 * Dimensionless surface mass density. kappa > 1 → strong lensing region.
 *
 * kappa measures isotropic focusing: images appear magnified but
 * shape is preserved (up to isotropic scaling).
 */
double lens_convergence(double Sigma, double Sigma_crit);

/**
 * Shear gamma(theta) — anisotropic distortion.
 *
 * Complex shear: gamma = gamma1 + i*gamma2
 * gamma1: stretching along x vs y
 * gamma2: stretching along diagonals
 *
 * L3: Shear maps trace the projected matter distribution.
 * Observation: galaxy ellipticities are noisy tracers of shear.
 */
void lens_shear_components(double gamma1, double gamma2,
                            double *magnitude, double *position_angle);

/**
 * Reduced shear g = gamma / (1 - kappa)
 *
 * Observable quantity: e_obs = (e_int + g) / (1 + g* * e_int)
 * In weak lensing (kappa << 1, gamma << 1): e_obs ≈ e_int + gamma
 */
void lens_reduced_shear(double kappa, double gamma1, double gamma2,
                         double *g1, double *g2);

/**
 * Magnification mu = 1 / [(1-kappa)^2 - |gamma|^2]
 *
 * L4: Flux magnification. mu → ∞ at critical curves (caustics).
 */
double lens_magnification(double kappa, double gamma_mag);

/* --- L7: Weak Lensing Observables --- */

/**
 * Cosmic shear two-point correlation functions xi_+/-(theta).
 *
 * xi_+/-(theta) = (1/2pi) * integral C_l^EE ± C_l^BB * J_{0/4}(l*theta) * l dl
 *
 * L7: Weak lensing by large-scale structure (cosmic shear) is one of
 * the most powerful probes of dark energy (shapes vs. redshift).
 *
 * Reference: Kaiser (1992), Kilbinger, Rep. Prog. Phys. 78, 086901 (2015)
 */
double lens_shear_correlation_xiplus(const CosmoParams *p,
                                      double theta_arcmin);

/**
 * Aperture mass statistic M_ap(theta).
 *
 * Variance of aperture mass <M_ap^2(theta)> as function of scale
 * probes the matter power spectrum convolved with a compensated filter.
 *
 * Reference: Schneider, MNRAS 283, 837 (1996)
 */
double lens_aperture_mass_variance(const CosmoParams *p,
                                    double theta_arcmin);

/**
 * Galaxy-galaxy lensing: tangential shear around lens galaxies.
 *
 * gamma_t(R) = Delta_Sigma(R) / Sigma_crit = [Sigma_bar(<R) - Sigma(R)] / Sigma_crit
 *
 * L7: Constrains galaxy-dark matter connection (halo masses).
 *
 * Reference: Brainerd+ 1996, Mandelbaum+ 2006
 */
double lens_galaxy_galaxy_shear(const CosmoParams *p,
                                 double R_projected_Mpc,
                                 double M_halo_solar);

/**
 * Time delay between lensed images (SIS model).
 *
 * Delta_t = (1+z_l)/c * D_l*D_s/D_ls * 0.5 * (theta_1^2 - theta_2^2)
 *
 * Returns time delay in days.
 */
double lens_time_delay_sis(const LensSystem *ls,
                            double beta_arcsec, double theta_E_arcsec);

/**
 * NFW convergence at projected radius R.
 *
 * kappa(R) for Navarro-Frenk-White profile.
 *
 * Reference: Bartelmann, A&A 313, 697 (1996)
 */
double lens_nfw_convergence(double R_projected, double M_200,
                             double c_200, double Sigma_crit);

#endif /* LENSING_H */
