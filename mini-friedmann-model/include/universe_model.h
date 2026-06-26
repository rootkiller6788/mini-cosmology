/**
 * @file universe_model.h
 * @brief Universe model evolution - numerical integration of Friedmann ODEs,
 *        growth of structure, and model comparison.
 *
 * Reference: Dodelson & Schmidt (2020), Ch. 3, 7, 8
 *            Liddle & Lyth, Cosmological Inflation & Large-Scale Structure (2000)
 *            Press & Schechter, ApJ 187, 425 (1974)
 *
 * Knowledge Map:
 *   L1 - Definitions: scale factor evolution, growth factor
 *   L2 - Core Concepts: structure formation, dark matter halos
 *   L3 - Math Struct: ODE systems, Press-Schechter formalism
 *   L4 - Fundamental Laws: Friedmann ODE, growth equation
 *   L5 - Methods: RK4, adaptive integration, root finding
 *   L6 - Canonical: LCDM evolution, EdS growth
 *   L7 - Applications: halo mass function, power spectrum
 *   L8 - Advanced: non-linear growth, halo model
 */

#ifndef UNIVERSE_MODEL_H
#define UNIVERSE_MODEL_H

#include "friedmann.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ========================================================================
 * SECTION 1 - ODE System Definitions
 * ======================================================================== */

/**
 * @struct FriedmannODESystem
 * @brief State vector for the Friedmann ODE system.
 *
 * The system is:
 *   da/dt = a_dot
 *   d(a_dot)/dt = a * [-H0^2/2 * (Om/a^3 + 2*Or/a^4 - 2*OL)]
 *
 * This is a first-order system equivalent to the second Friedmann
 * equation, with H(z) evaluated from the first Friedmann equation.
 */
typedef struct {
    double a;           /* Scale factor */
    double a_dot;       /* da/dt [1/s] */
    double t;           /* Cosmic time [s] */
} FriedmannODESystem;

/**
 * @struct GrowthODESystem
 * @brief State vector for the linear growth ODE.
 *
 * Growth equation (in terms of scale factor a):
 *   D'' + (3/a + E'/E)*D' - (3*Omega_m/(2*a^5*E^2))*D = 0
 *
 * where ' denotes d/da, E = H/H0.
 *
 * Converted to first-order system:
 *   dD/da = D_prime
 *   d(D_prime)/da = -(3/a + E'/E)*D_prime + (3*Omega_m/(2*a^5*E^2))*D
 */
typedef struct {
    double D;           /* Growth factor */
    double D_prime;     /* dD/da */
    double a;           /* Scale factor (independent variable) */
} GrowthODESystem;

/**
 * @struct UniverseEvolution
 * @brief Complete evolution history of the universe.
 *
 * Stores the scale factor, Hubble parameter, densities, and
 * growth factor at each stored time step.
 */
typedef struct {
    int n_steps;                  /* Number of time steps */
    double *a_history;            /* Scale factor history [n_steps] */
    double *t_history;            /* Cosmic time history [Gyr] */
    double *H_history;            /* Hubble parameter history [km/s/Mpc] */
    double *rho_history;          /* Total density history [kg/m^3] */
    double *Omega_m_history;      /* Omega_m(z) history */
    double *Omega_L_history;      /* Omega_L(z) history */
    double *growth_D_history;     /* Growth factor D(a) history */
    double *growth_f_history;     /* Growth rate f(a) history */
    double t0;                    /* Current age [Gyr] */
    double a_initial;             /* Initial scale factor */
    double a_final;               /* Final scale factor */
} UniverseEvolution;

/* ========================================================================
 * SECTION 2 - Integration Methods (L5 Computational)
 * ======================================================================== */

/**
 * @brief Single RK4 step for the Friedmann ODE system.
 *
 * Classic 4th-order Runge-Kutta method.  Local truncation error ~ O(dt^5).
 *
 * @param state   Current state (a, a_dot, t)
 * @param params  Cosmological parameters
 * @param dt      Time step [s]
 * @param next    Output: state at t+dt
 */
void universe_rk4_step_friedmann(const FriedmannODESystem *state,
                                  const FriedmannParams *params,
                                  double dt,
                                  FriedmannODESystem *next);

/**
 * @brief Adaptive RK45 (Dormand-Prince) step for the Friedmann ODE.
 *
 * Uses 5th-order and 4th-order embedded methods to estimate the
 * local truncation error and adjust the step size.
 *
 * @param state    Current state
 * @param params   Cosmological parameters
 * @param dt_try   Suggested time step [s]
 * @param dt_next  Output: recommended next time step
 * @param next     Output: state at t+dt (5th-order)
 * @param error    Output: estimated local error
 * @return         0 on success
 */
int universe_rk45_step_friedmann(const FriedmannODESystem *state,
                                  const FriedmannParams *params,
                                  double dt_try, double *dt_next,
                                  FriedmannODESystem *next, double *error);

/**
 * @brief Full numerical integration of the Friedmann ODEs.
 *
 * Integrates from a_initial to a_final, storing the evolution
 * history at n_steps equally spaced intervals in log(a).
 *
 * @param params       Cosmological parameters
 * @param a_initial    Starting scale factor (e.g., 1e-8 for near Big Bang)
 * @param a_final      Ending scale factor (e.g., 1 for today, >1 for future)
 * @param n_steps      Number of history points to store
 * @param evolution    Output: evolution history (caller must free with
 *                     universe_evolution_free)
 * @param method       Integration method
 * @return             0 on success
 */
int universe_integrate_history(const FriedmannParams *params,
                                double a_initial, double a_final,
                                int n_steps,
                                UniverseEvolution *evolution,
                                FriedmannIntegrationMethod method);

/**
 * @brief Free memory allocated by universe_integrate_history.
 */
void universe_evolution_free(UniverseEvolution *evolution);

/* ========================================================================
 * SECTION 3 - Analytic Solutions (L6 Canonical Systems)
 * ======================================================================== */

/**
 * @brief Analytic scale factor for Einstein-de Sitter universe:
 *   a(t) = (t/t0)^{2/3}, t0 = 2/(3*H0)
 *
 * This is the exact solution for Om=1, flat, matter-only.
 */
double universe_scale_factor_eds(double t_cosmic, double H0);

/**
 * @brief Analytic scale factor for de Sitter universe:
 *   a(t) = exp(H0*t)
 *
 * Pure Lambda, exponential expansion.  No Big Bang (a > 0 for all t).
 */
double universe_scale_factor_desitter(double t_cosmic, double H0);

/**
 * @brief Analytic scale factor for radiation-only universe:
 *   a(t) = (t/t0)^{1/2}
 *
 * H(t) = 1/(2t), t0 = 1/(2*H0)
 */
double universe_scale_factor_radiation(double t_cosmic, double H0);

/**
 * @brief Analytic scale factor for Milne (empty) universe:
 *   a(t) = t/t0, H(t) = 1/t
 *
 * Linear expansion, Ok=1.  t0 = 1/H0.
 */
double universe_scale_factor_milne(double t_cosmic, double H0);

/**
 * @brief Analytic age for EdS universe:
 *   t0 = 2/(3*H0)
 *
 * This provides a lower bound on the universe age (adding Lambda
 * increases the age).
 */
double universe_age_eds(double H0_si);

/**
 * @brief Analytic age for empty universe:
 *   t0 = 1/H0
 */
double universe_age_empty(double H0_si);

/**
 * @brief Analytic age for flat LCDM (approximate):
 *   t0 ~ (2/(3*H0)) * (1/sqrt(Omega_L)) *
 *         arcsinh(sqrt(Omega_L/Omega_m))
 *
 * This is the exact analytic expression for flat LCDM with w=-1.
 * (Weinberg 2008, Eq. 1.5.43)
 */
double universe_age_flat_lcdm_analytic(const FriedmannParams *params);

/* ========================================================================
 * SECTION 4 - Scale Factor Evolution (L4 + L6)
 * ======================================================================== */

/**
 * @brief Compute the scale factor at cosmic time t by numerical root finding.
 *
 * Solves a(t) = a_target by integrating the Friedmann ODE and using
 * bisection to find the matching time.
 *
 * @param params    Cosmological parameters
 * @param t_target  Target cosmic time [Gyr]
 * @return          Scale factor a(t_target)
 */
double universe_scale_factor_at_time(const FriedmannParams *params,
                                      double t_target);

/**
 * @brief Compute cosmic time at scale factor a (inverse of above).
 *
 * @param params  Cosmological parameters
 * @param a       Scale factor
 * @return        Cosmic time [Gyr]
 */
double universe_time_at_scalefactor(const FriedmannParams *params, double a);

/**
 * @brief The derivative da/dt at scale factor a:
 *   da/dt = a * H(a)
 *
 * where H(a) is evaluated from the first Friedmann equation.
 */
double universe_dadt(const FriedmannParams *params, double a);

/**
 * @brief The second derivative d2a/dt2 at scale factor a:
 *   d2a/dt2 = a * [H0^2 * OL - H0^2*Om/(2*a^3)]
 */
double universe_d2adt2(const FriedmannParams *params, double a);

/* ========================================================================
 * SECTION 5 - Structure Growth (L7 Applications, L8 Advanced)
 * ======================================================================== */

/**
 * @brief Linear growth factor D(a) for a given cosmology.
 *
 * Normalized to D(a=1) = 1.
 *
 * The growth factor describes how small density perturbations
 * delta = delta_rho/rho grow in the linear regime:
 *   delta(a) = delta_initial * D(a)
 *
 * For EdS: D(a) = a  (growth proportional to scale factor)
 * For LCDM: growth is suppressed at late times by Lambda.
 *
 * Integration is performed numerically from a small initial a
 * (deep in matter domination) to the target a.
 */
double universe_growth_factor(const FriedmannParams *params,
                               double a, int n_steps);

/**
 * @brief Growth rate: f(a) = d ln D / d ln a.
 *
 * The growth rate parametrises the velocity divergence in linear
 * perturbation theory.  It is measured through redshift-space
 * distortions (RSD) in galaxy surveys.
 *
 * Approximate fitting formula (Lahav et al. 1991):
 *   f(a) ~ Omega_m(a)^0.6
 *
 * Exact: computed from the numerical solution of the growth ODE.
 */
double universe_growth_rate(const FriedmannParams *params,
                             double a, int n_steps);

/**
 * @brief The f*sigma_8 observable:
 *   f_sigma_8(a) = f(a) * sigma_8 * D(a)
 *
 * This is the key observable from RSD measurements.
 * It combines the growth rate f and the amplitude sigma_8.
 * LCDM prediction at z=0: f*sigma_8 ~ 0.42
 *
 * @param params   Cosmology
 * @param a        Scale factor
 * @param sigma_8  Present-day sigma_8
 * @param n_steps  Integration steps
 * @return         f(a) * sigma_8(a)
 */
double universe_fsigma8(const FriedmannParams *params,
                         double a, double sigma_8, int n_steps);

/**
 * @brief Growth index gamma:
 *   f(a) = Omega_m(a)^gamma
 *
 * In GR: gamma ~ 0.55 (approximately constant).
 * Deviations from gamma=0.55 are a signature of modified gravity.
 *
 * @param params  Cosmology
 * @param a       Scale factor
 * @return        Fitted growth index gamma at scale factor a
 */
double universe_growth_index(const FriedmannParams *params,
                              double a, int n_steps);

/**
 * @brief Linear matter power spectrum normalization at z=0.
 *
 * Uses the Eisenstein & Hu (1998) transfer function approximation.
 *
 * P(k) = A_s * (k/k_pivot)^{n_s} * T^2(k) * D^2(a=1)
 *
 * where T(k) is the transfer function, k_pivot = 0.05 Mpc^{-1}.
 *
 * @param params   Cosmological parameters
 * @param k        Wavenumber [h/Mpc]
 * @param As       Primordial amplitude
 * @param n_s      Scalar spectral index
 * @return         P(k) [(Mpc/h)^3]
 */
double universe_matter_power_spectrum(const FriedmannParams *params,
                                       double k, double As, double n_s);

/**
 * @brief Eisenstein & Hu (1998) transfer function.
 *
 * Accurate to ~1% for standard LCDM cosmologies.
 * Includes baryon acoustic oscillations (BAO wiggles).
 *
 * @param k        Wavenumber [h/Mpc]
 * @param Om_h2    Physical matter density
 * @param Ob_h2    Physical baryon density
 * @param T_cmb0   CMB temperature [K]
 * @return         T(k)
 */
double universe_eisenstein_hu_transfer(double k, double Om_h2,
                                        double Ob_h2, double T_cmb0);

/* ========================================================================
 * SECTION 6 - Halo Mass Function (L8 Advanced)
 * ======================================================================== */

/**
 * @brief Press-Schechter halo mass function.
 *
 * The comoving number density of dark matter halos per unit mass:
 *   dn/dM = sqrt(2/pi) * (rho_m/M) * (delta_c/sigma) *
 *           |d ln sigma / d ln M| * exp(-delta_c^2/(2*sigma^2))
 *
 * where:
 *   rho_m = present-day mean matter density
 *   delta_c = 1.686 (critical overdensity for collapse)
 *   sigma(M) = RMS fluctuation in spheres of mass M
 *
 * @param params      Cosmological parameters
 * @param M           Halo mass [Msun/h]
 * @param z           Redshift
 * @param sigma_8     Normalization at 8 Mpc/h
 * @return            dn/dM [(Mpc/h)^{-3} (Msun/h)^{-1}]
 */
double universe_press_schechter_mass_function(const FriedmannParams *params,
                                               double M, double z,
                                               double sigma_8);

/**
 * @brief Critical overdensity for collapse delta_c.
 *
 * For EdS: delta_c = 1.686 (constant).
 * For LCDM: delta_c has weak cosmology dependence (Kitayama & Suto 1996).
 *
 * @param params   Cosmology
 * @param z        Redshift
 * @return         delta_c(z)
 */
double universe_critical_overdensity(const FriedmannParams *params, double z);

/**
 * @brief RMS mass fluctuation sigma(M).
 *
 * Computed from the power spectrum using a top-hat window function:
 *   sigma^2(M) = integral k^2*P(k)*W^2(kR)/(2*pi^2) dk / (2*pi^2)
 *
 * where R = (3M/(4*pi*rho_m))^{1/3} is the Lagrangian radius.
 *
 * @param params    Cosmology
 * @param M         Mass scale [Msun/h]
 * @param sigma_8   Normalization
 * @param n_s       Spectral index
 * @return          sigma(M)
 */
double universe_sigma_mass(const FriedmannParams *params,
                            double M, double sigma_8, double n_s);

/* ========================================================================
 * SECTION 7 - Cosmic History & Epochs
 * ======================================================================== */

/**
 * @brief Check if the universe is currently accelerating.
 *
 * Returns 1 if addot > 0 at z=0, 0 otherwise.
 * For LCDM (Om=0.3, OL=0.7): addot > 0 (accelerating).
 * For EdS: addot < 0 (decelerating).
 */
int universe_is_accelerating_now(const FriedmannParams *params);

/**
 * @brief Compute the redshift of maximum angular diameter distance.
 *
 * D_A(z) peaks at z ~ 1.6 in LCDM because of the competition
 * between (1+z) in the denominator and the growth of chi(z).
 *
 * @param params  Cosmology
 * @return        z where D_A is maximum, or -1 if none
 */
double universe_da_max_redshift(const FriedmannParams *params);

/**
 * @brief Future evolution: will the universe recollapse?
 *
 * Checks if there exists a finite a_max such that H(a_max) = 0
 * and addot(a_max) < 0.
 *
 * For closed matter-only (Om > 1, OL = 0): Yes (Big Crunch).
 * For LCDM: No (eternal expansion -> de Sitter).
 *
 * @param params  Cosmology
 * @return        1 if recollapse, 0 otherwise
 */
int universe_will_recollapse(const FriedmannParams *params);

/**
 * @brief Maximum scale factor if the universe recollapses.
 *
 * @param params  Cosmology
 * @return        a_max, or -1 if no recollapse
 */
double universe_amax_recollapse(const FriedmannParams *params);

/**
 * @brief Time until Big Crunch (if applicable).
 *
 * @param params  Cosmology
 * @return        Time until Big Crunch [Gyr], or -1 if none
 */
double universe_time_to_recollapse(const FriedmannParams *params);

/* ========================================================================
 * SECTION 8 - Model Comparison
 * ======================================================================== */

/**
 * @brief Bayesian Information Criterion (BIC) for model comparison:
 *   BIC = chi^2 + k * ln(N)
 *
 * where k = number of free parameters, N = number of data points.
 * Lower BIC -> preferred model.
 *
 * Delta_BIC > 6 -> strong evidence against the model with higher BIC.
 */
double universe_bic(double chi2, int n_params, int n_data);

/**
 * @brief Akaike Information Criterion (AIC):
 *   AIC = chi^2 + 2*k
 */
double universe_aic(double chi2, int n_params);

/**
 * @brief Compare two cosmological models using BIC.
 *
 * Fills a comparison string describing which model is preferred.
 *
 * @param name1, name2  Model names
 * @param bic1, bic2    BIC values
 * @param output        Output string buffer
 * @param outsize       Buffer size
 * @return              >0 if model 1 preferred, <0 if model 2, 0 if tie
 */
int universe_model_comparison(const char *name1, const char *name2,
                               double bic1, double bic2,
                               char *output, size_t outsize);

/* ========================================================================
 * SECTION 9 - Utility & Visualization
 * ======================================================================== */

/**
 * @brief Print a timeline of cosmic history.
 *
 * Outputs a formatted table of cosmic epochs:
 *   Planck epoch, inflation, reheating, BBN, recombination,
 *   dark ages, reionization, galaxy formation, dark energy domination.
 *
 * @param params   Cosmological parameters
 * @param output   Output buffer (>= 4096 recommended)
 * @param outsize  Buffer size
 * @return         Characters written
 */
int universe_cosmic_timeline(const FriedmannParams *params,
                              char *output, size_t outsize);

/**
 * @brief Compute the temperature of the universe at scale factor a:
 *   T(a) = T0 / a  (for photons)
 *
 * For a = 1e-9 (GUT scale): T ~ 2.7e9 K ~ 2.3e5 GeV
 * For a = 1e-3 (BBN): T ~ 2700 K ~ 0.23 eV
 * For a = 9e-4 (recombination): T ~ 3000 K
 */
double universe_temperature_at_scalefactor(const FriedmannParams *params,
                                            double a);

/**
 * @brief Determine the dominant component at redshift z.
 *
 * @param params  Cosmology
 * @param z       Redshift
 * @return        The dominant FriedmannComponent
 */
FriedmannComponent universe_dominant_component(const FriedmannParams *params,
                                                double z);

/**
 * @brief Check if the universe is flat enough for all practical purposes.
 *
 * Returns 1 if |Omega_k| < 0.01, motivated by Planck constraint
 * Omega_k = 0.001 +/- 0.002.
 */
int universe_is_effectively_flat(const FriedmannParams *params);

#ifdef __cplusplus
}
#endif

#endif /* UNIVERSE_MODEL_H */