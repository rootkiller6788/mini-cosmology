/**
 * @file cosmology_params.h
 * @brief Cosmological parameter handling - density evolution, equations of state,
 *        component-by-component analysis of the cosmic energy budget.
 *
 * Reference: Dodelson & Schmidt, Modern Cosmology (2020), Ch. 2-3
 *            Weinberg, Cosmology (2008), Ch. 3
 *            Planck Collaboration, A&A 641, A6 (2020)
 *
 * Knowledge Map:
 *   L1 - Definitions: density parameters, EoS, CPL, Omega(z)
 *   L2 - Core Concepts: energy budget, dark components, sum rule
 *   L3 - Math Struct: parameter space geometry, degeneracy directions
 *   L4 - Fundamental Laws: conservation eq. per component
 *   L5 - Methods: parameter conversion, error propagation
 *   L7 - Applications: Planck chains, MCMC parameter fitting
 */

#ifndef COSMOLOGY_PARAMS_H
#define COSMOLOGY_PARAMS_H

#include "friedmann.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ========================================================================
 * SECTION 1 - Parameter Set Structures
 * ======================================================================== */

/**
 * @struct CosmologyParameterSet
 * @brief Extended cosmological parameter set beyond the basic six.
 *
 * This structure separates parameters into physical (derived from
 * fundamental theory) and nuisance (observational) parameters,
 * following the scheme used by Planck and DES collaboration analyses.
 */
typedef struct {
    /* Primary parameters (sampled in MCMC) */
    double omega_b_h2;      /* Physical baryon density Omega_b * h^2 */
    double omega_c_h2;      /* Physical CDM density Omega_c * h^2 */
    double theta_s;         /* CMB acoustic angular scale (100*theta_MC) */
    double tau_reio;        /* Thomson optical depth to reionization */
    double ln10As;          /* Log of primordial scalar amplitude (10^10 As) */
    double n_s;             /* Scalar spectral index */

    /* Derived parameters */
    double Omega_b;         /* Baryon density parameter */
    double Omega_c;         /* CDM density parameter */
    double Omega_m;         /* Total matter = Omega_b + Omega_c */
    double Omega_L;         /* Dark energy density parameter */
    double sigma_8;         /* RMS fluctuation amplitude at 8 Mpc/h */
    double S8;              /* sigma_8 * sqrt(Omega_m/0.3) */
    double H0;              /* Hubble constant [km/s/Mpc] */
    double age_gyr;         /* Age of the universe [Gyr] */

    /* Reionization parameters */
    double z_reio;          /* Reionization redshift (mid-point) */
    double dz_reio;         /* Reionization width */

    /* Consistency flags */
    int flat_prior;         /* 1 if Omega_k = 0 enforced */
    int neutrino_mass;      /* Sum of neutrino masses [eV] */
} CosmologyParameterSet;

/**
 * @struct CosmologyPriors
 * @brief Prior ranges for cosmological parameters.
 *
 * These define the allowed parameter space for MCMC or grid searches.
 * Ranges are based on physically motivated bounds from BBN, CMB, and
 * large-scale structure.
 */
typedef struct {
    double omega_b_h2_min, omega_b_h2_max;
    double omega_c_h2_min, omega_c_h2_max;
    double theta_s_min, theta_s_max;
    double tau_reio_min, tau_reio_max;
    double ln10As_min, ln10As_max;
    double n_s_min, n_s_max;
    double H0_min, H0_max;
    double w0_min, w0_max;
    double wa_min, wa_max;
} CosmologyPriors;

/**
 * @struct ComponentDensityEvolution
 * @brief Evolution of a single cosmic component with redshift.
 *
 * Tracks how the density, density parameter, and contribution
 * to the total energy budget change over cosmic time.
 */
typedef struct {
    FriedmannComponent component;  /* Which component */
    double w;                      /* Equation of state parameter */
    int w_dynamical;               /* 1 if w evolves (CPL), 0 if constant */
    double w0, wa;                 /* CPL parameters if dynamical */
    double rho_z0;                 /* Density at z=0 [kg/m^3] */
    double Omega_z0;               /* Density parameter at z=0 */
    double z_eq_radiation;         /* z where this component = radiation */
    double z_eq_matter;            /* z where this component = matter */
    double z_domination_start;     /* z where this component starts dominating */
    double z_domination_end;       /* z where this component stops dominating */
} ComponentDensityEvolution;

/* ========================================================================
 * SECTION 2 - Parameter Conversion Functions (L5 Methods)
 * ======================================================================== */

/**
 * @brief Convert physical density omega_b*h^2 to Omega_b given H0.
 *
 * Omega_b = (omega_b_h2) / h^2
 * where h = H0 / 100.
 */
double cosmology_omega_from_physical(double omega_h2, double H0);

/**
 * @brief Convert Omega_b to physical density omega_b*h^2.
 *
 * omega_b_h2 = Omega_b * h^2
 */
double cosmology_physical_from_omega(double Omega, double H0);

/**
 * @brief Compute h from H0: h = H0/100.
 */
double cosmology_h_from_H0(double H0);

/**
 * @brief Compute H0 from h: H0 = 100*h.
 */
double cosmology_H0_from_h(double h);

/**
 * @brief Convert parameter set between (omega_b_h2, omega_c_h2) and
 *        (Omega_b, Omega_c) representations.
 */
void cosmology_convert_parameter_set(CosmologyParameterSet *params,
                                      int to_omega_direction);

/* ========================================================================
 * SECTION 3 - Density Evolution Functions
 * ======================================================================== */

/**
 * @brief Matter density at redshift z:
 *   rho_m(z) = rho_crit,0 * Omega_m * (1+z)^3
 *
 * Matter is pressureless dust: w=0, scaling as volume dilution.
 */
double cosmology_density_matter(const FriedmannParams *params, double z);

/**
 * @brief Radiation density at redshift z:
 *   rho_r(z) = rho_crit,0 * Omega_r * (1+z)^4
 *
 * The extra factor of (1+z) comes from photon energy redshifting.
 * w=1/3, scaling as a^{-4}.
 */
double cosmology_density_radiation(const FriedmannParams *params, double z);

/**
 * @brief Dark energy density at redshift z (CPL parameterisation):
 *   rho_DE(z) = rho_crit,0 * Omega_L * (1+z)^{3*(1+w0+wa)}
 *             * exp(-3*wa*z/(1+z))
 *
 * For cosmological constant: w0 = -1, wa = 0 -> rho_DE = const.
 * For w0 != -1: the density evolves.
 */
double cosmology_density_dark_energy(const FriedmannParams *params, double z);

/**
 * @brief Curvature effective density at redshift z:
 *   rho_k(z) = - (3*k*c^2) / (8*pi*G*a^2)
 *            = rho_crit,0 * Omega_k * (1+z)^2
 *
 * Curvature scales as a^{-2} because it's a geometric effect,
 * not a physical energy density.
 */
double cosmology_density_curvature(const FriedmannParams *params, double z);

/**
 * @brief Total energy density at redshift z:
 *   rho_tot(z) = rho_m(z) + rho_r(z) + rho_DE(z) + rho_k(z)
 */
double cosmology_density_total(const FriedmannParams *params, double z);

/**
 * @brief Baryon density at redshift z (from Omega_b*h^2):
 *   rho_b(z) = rho_crit,0 * Omega_b * (1+z)^3
 *
 * Omega_b is typically ~0.049 (Planck 2018), much less than Omega_c.
 */
double cosmology_density_baryon(const FriedmannParams *params,
                                 double Omega_b_h2, double z);

/**
 * @brief Cold dark matter density at redshift z.
 *
 * Omega_c = Omega_m - Omega_b (if Omega_b is known separately).
 */
double cosmology_density_cdm(const FriedmannParams *params,
                              double Omega_b, double z);

/* ========================================================================
 * SECTION 4 - Density Parameter Evolution Omega_i(z)
 * ======================================================================== */

/**
 * @brief Omega_m(z) = rho_m(z) / rho_crit(z).
 *
 * Omega_m(z) = Omega_m*(1+z)^3 / E^2(z)
 *
 * At high z (radiation domination): Omega_m(z) -> 0
 * At z=0: Omega_m(0) = Omega_m
 */
double cosmology_omega_m_z(const FriedmannParams *params, double z);

/**
 * @brief Omega_r(z) = rho_r(z) / rho_crit(z).
 *
 * Omega_r(z) = Omega_r*(1+z)^4 / E^2(z)
 */
double cosmology_omega_r_z(const FriedmannParams *params, double z);

/**
 * @brief Omega_L(z) = rho_L(z) / rho_crit(z).
 *
 * Omega_L(z) = Omega_L / E^2(z)  (for w=-1)
 * For dynamical DE, includes the CPL integral.
 */
double cosmology_omega_L_z(const FriedmannParams *params, double z);

/**
 * @brief Omega_k(z) = rho_k(z) / rho_crit(z).
 *
 * Omega_k(z) = Omega_k*(1+z)^2 / E^2(z)
 */
double cosmology_omega_k_z(const FriedmannParams *params, double z);

/**
 * @brief Check if Omega_k(z) crosses zero (universe changes curvature
 *        domination regime).
 */
int cosmology_curvature_sign_change(const FriedmannParams *params,
                                     double *z_cross);

/* ========================================================================
 * SECTION 5 - Equation of State Functions
 * ======================================================================== */

/**
 * @brief Equation of state w_i for component i.
 *
 * Returns the standard value for fixed-w components
 * (0 for matter, 1/3 for radiation, -1 for Lambda, -1/3 for curvature).
 */
double cosmology_eos_component(FriedmannComponent component);

/**
 * @brief CPL dark energy equation of state at scale factor a:
 *   w(a) = w0 + wa*(1 - a)
 *
 * In terms of redshift: w(z) = w0 + wa*z/(1+z)
 */
double cosmology_eos_cpl_z(double w0, double wa, double z);

/**
 * @brief Effective equation of state w_eff from density parameters:
 *   w_eff = (sum w_i Omega_i) / (sum Omega_i)
 *
 * This is evaluated at a given redshift (the Omega_i are at that z).
 */
double cosmology_effective_eos_from_omegas(double Omega_m_z, double Omega_r_z,
                                            double Omega_L_z, double Omega_k_z,
                                            double w_de);

/**
 * @brief Dark energy density integral for CPL parameterisation:
 *   f(z) = (1+z)^{3*(1+w0+wa)} * exp(-3*wa*z/(1+z))
 *
 * This factor multiplies Omega_L in the Friedmann E^2(z).
 */
double cosmology_de_density_integral(double w0, double wa, double z);

/* ========================================================================
 * SECTION 6 - Thermodynamic & Thermal History
 * ======================================================================== */

/**
 * @brief Photon number density today:
 *   n_gamma,0 = 2*zeta(3)*kB^3*T0^3 / (pi^2*hbar^3*c^3)
 *             ~ 410 photons/cm^3
 */
double cosmology_photon_number_density(double T_cmb);

/**
 * @brief Photon entropy density:
 *   s_gamma = (4/3)*a*T^3 = (2*pi^2/45)*kB^4*T^3/(hbar^3*c^3)
 */
double cosmology_photon_entropy_density(double T_cmb);

/**
 * @brief Baryon-to-photon ratio eta = n_b / n_gamma.
 *
 * Measured from BBN and CMB: eta ~ 6.1e-10.
 * This tiny number is why there is matter today despite
 * the matter-antimatter asymmetry being small.
 *
 * @param Omega_b_h2  Physical baryon density
 * @param T_cmb0      CMB temperature today [K]
 * @return            eta = n_b/n_gamma
 */
double cosmology_baryon_photon_ratio_eta(double Omega_b_h2, double T_cmb0);

/**
 * @brief Energy density of a single relativistic neutrino species:
 *   rho_nu = (7/8) * (4/11)^{4/3} * rho_gamma  (per species)
 */
double cosmology_neutrino_energy_density_one_species(double T_cmb);

/**
 * @brief Total radiation density including N_eff neutrino species.
 *
 * After e+e- annihilation, neutrinos decouple and are at T_nu = (4/11)^{1/3}*T_gamma.
 * The total radiation density is:
 *   rho_r = rho_gamma * [1 + N_eff * (7/8) * (4/11)^{4/3}]
 *
 * Standard Model: N_eff = 3.044 (slightly > 3 due to partial neutrino reheating
 * during e+e- annihilation).
 */
double cosmology_radiation_density_total(double T_cmb, double N_eff);

/* ========================================================================
 * SECTION 7 - Parameter Validation & Consistency
 * ======================================================================== */

/**
 * @brief Compute the sum of Omega parameters and check flatness.
 *
 * Returns the deviation from unity: delta = sum_i Omega_i - 1.
 * For a flat universe, |delta| < 1e-6.
 */
double cosmology_omega_sum_deviation(const FriedmannParams *params);

/**
 * @brief Check if parameter set satisfies BBN constraints
 *        on the baryon-to-photon ratio.
 *
 * BBN + CMB give: omega_b_h2 = 0.0224 +/- 0.0001 (Planck 2018).
 */
int cosmology_check_bbn_consistency(double Omega_b_h2);

/**
 * @brief Check if the universe is flat within tolerance.
 *
 * Returns 1 if |sum Omega_i - 1| < tolerance, 0 otherwise.
 */
int cosmology_is_flat(const FriedmannParams *params, double tolerance);

/**
 * @brief Compute the age of the universe at redshift z:
 *   t(z) = integral_z^inf dz' / [(1+z')*H(z')]
 *
 * This is the integral form of the lookback time relation.
 * At z=0, t(0) is the current age of the universe.
 *
 * @param params  Cosmological parameters
 * @param z       Redshift (0 for current age)
 * @return        Cosmic time at redshift z [Gyr]
 */
double cosmology_age_at_redshift(const FriedmannParams *params, double z, int n_steps);

/**
 * @brief Compute the conformal time at redshift z:
 *   eta(z) = integral_z^inf dz' / H(z')
 *
 * Conformal time is the comoving distance light travels since the
 * Big Bang, which equals the particle horizon in comoving units.
 */
double cosmology_conformal_time_at_z(const FriedmannParams *params, double z);

/**
 * @brief Initialize default priors for MCMC analysis.
 *
 * Sets physically motivated prior ranges used by Planck and DES.
 */
void cosmology_priors_set_default(CosmologyPriors *priors);

/**
 * @brief Check if a parameter set is within the specified priors.
 *
 * @return 1 if all parameters are within bounds, 0 otherwise.
 */
int cosmology_params_within_priors(const CosmologyParameterSet *params,
                                    const CosmologyPriors *priors);

/* ========================================================================
 * SECTION 8 - Derived Quantities
 * ======================================================================== */

/**
 * @brief Compute sigma_8 from the primordial amplitude As.
 *
 * sigma_8 = As * integral of the power spectrum over 8 Mpc/h scale.
 *
 * This is a simplified version using the Eisenstein & Hu (1998)
 * transfer function approximation.
 *
 * @param params  Friedmann parameters
 * @param As      Primordial scalar amplitude (NOT ln10As)
 * @param n_s     Scalar spectral index
 * @return        sigma_8
 */
double cosmology_sigma8_approximate(const FriedmannParams *params,
                                     double As, double n_s);

/**
 * @brief Compute the S8 parameter:
 *   S8 = sigma_8 * sqrt(Omega_m / 0.3)
 *
 * S8 is the parameter combination best constrained by weak lensing surveys
 * (KiDS, DES, HSC) and is the focus of the "S8 tension" between early-universe
 * (CMB) and late-universe (weak lensing) probes.
 */
double cosmology_s8_from_sigma8(double sigma_8, double Omega_m);

/**
 * @brief Reionization optical depth:
 *   tau = integral_0^{z_max} n_e(z)*sigma_T*c*dz/[(1+z)*H(z)]
 *
 * Simplified tanh model for the reionization history:
 *   x_e(z) = 1 + (f_He - 1)/2 * [1 + tanh((z_reio - z)/dz_reio)]
 *
 * where x_e is the free electron fraction and f_He accounts for
 * helium ionization.
 *
 * @param params    Cosmological parameters
 * @param z_reio    Reionization mid-point redshift
 * @param dz_reio   Reionization width
 * @param omega_b   Physical baryon density omega_b = Omega_b*h^2
 * @return          Optical depth tau
 */
double cosmology_reionization_tau_approximate(const FriedmannParams *params,
                                               double z_reio, double dz_reio,
                                               double omega_b);

/* ========================================================================
 * SECTION 9 - Observational Parameter Interfaces
 * ======================================================================== */

/**
 * @brief Print a formatted parameter table suitable for paper/publication.
 *
 * Output format follows Planck/DES convention:
 *   Parameter    | Best-fit    | +1sigma    | -1sigma
 *
 * @param params   Parameter set
 * @param output   Output buffer
 * @param outsize  Buffer size (>= 2048 recommended)
 * @return         Characters written
 */
int cosmology_params_print_table(const CosmologyParameterSet *params,
                                  char *output, size_t outsize);

/**
 * @brief Load Planck 2018 TTTEEE+lowE+lensing+BAO best-fit parameters
 *        into a CosmologyParameterSet.
 */
void cosmology_params_load_planck2018(CosmologyParameterSet *params);

/**
 * @brief Compute derived parameters (Omega_b, Omega_c, sigma_8, S8)
 *        from primary MCMC parameters.
 *
 * This function fills in all derived fields of the parameter set
 * from the primary sampled parameters.
 */
int cosmology_derive_parameters(CosmologyParameterSet *params);

#ifdef __cplusplus
}
#endif

#endif /* COSMOLOGY_PARAMS_H */