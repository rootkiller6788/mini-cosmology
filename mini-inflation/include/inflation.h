/**
 * @file inflation.h
 * @brief Core definitions for cosmic inflation physics
 *
 * Covers slow-roll inflation formalism, inflaton dynamics,
 * and cosmological perturbation theory.
 *
 * References:
 *   - Baumann, "Inflation and String Theory" (2015)
 *   - Liddle & Lyth, "Cosmological Inflation and Large-Scale Structure" (2000)
 *   - Dodelson & Schmidt, "Modern Cosmology" (2020)
 *
 * Knowledge Levels: L1 (Definitions), L2 (Core Concepts), L4 (Fundamental Laws)
 *
 * @note All internal computations use reduced Planck units (M_pl = 1).
 *       Conversion factors provided for physical units.
 */

#ifndef INFLATION_H
#define INFLATION_H

#include <stdint.h>
#include <stddef.h>
#include <math.h>

/* M_PI is not in ISO C99; define if missing */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L1: Physical Constants and Units
 * ============================================================================ */

/** Reduced Planck mass in GeV (M_pl = 1/sqrt(8πG_N)) */
#define M_PL_REDUCED_GEV  2.435e18

/** Reduced Planck mass squared in GeV² */
#define M_PL2_GEV         5.929e36

/** Speed of light in m/s */
#define C_LIGHT_MPS       2.99792458e8

/** Hubble constant today in km/s/Mpc (Planck 2018) */
#define H0_KM_S_MPC       67.4

/** CMB pivot scale in Mpc^{-1} (Planck convention) */
#define K_PIVOT_MPC       0.05

/** Conversion: 1 Mpc in meters */
#define MPC_TO_M          3.085677581e22

/** Conversion: 1 GeV in seconds^{-1} (natural units, ħ=1) */
#define GEV_TO_INV_SEC    1.519267e24

/**
 * @brief Fundamental constants of cosmology (L1 Definitions)
 *
 * Encodes the complete set of constants needed for inflationary calculations.
 */
typedef struct {
    double M_pl;         /**< Reduced Planck mass (GeV) */
    double M_pl2;        /**< M_pl^2 (GeV^2) */
    double G;            /**< Newton's constant (GeV^{-2}) */
    double T_cmb0;       /**< CMB temperature today (K) */
    double H0;           /**< Hubble constant today (km/s/Mpc) */
    double Omega_r0;     /**< Radiation density parameter today */
    double Omega_m0;     /**< Matter density parameter today */
    double Omega_L0;     /**< Dark energy density parameter today */
    double k_pivot;      /**< Pivot scale (Mpc^{-1}) */
} CosmoConstants;

/**
 * @brief Initialize cosmological constants to Planck 2018 best-fit values.
 *
 * @param c        Pointer to CosmoConstants struct to initialize.
 *
 * Source: Planck 2018 TT,TE,EE+lowE+lensing (A&A 641, A6, 2020)
 */
void cosmo_constants_init(CosmoConstants *c);

/* ============================================================================
 * L1: Slow-Roll Parameters
 * ============================================================================ */

/**
 * @brief Slow-roll parameter epsilon (first Hubble slow-roll)
 *
 * @f[
 *   \epsilon_H \equiv -\frac{\dot{H}}{H^2}
 * @f]
 *
 * In terms of the inflaton potential (slow-roll approximation):
 * @f[
 *   \epsilon_V \approx \frac{M_{pl}^2}{2} \left(\frac{V'}{V}\right)^2
 * @f]
 *
 * @param V          Potential value V(φ)
 * @param dV_dphi    Potential derivative dV/dφ
 * @param M_pl       Reduced Planck mass (use 1.0 for Planck units)
 * @return           Slow-roll epsilon ε_V
 *
 * Reference: Baumann §5.2, Liddle & Lyth §5.3
 */
double slow_roll_epsilon(double V, double dV_dphi, double M_pl);

/**
 * @brief Slow-roll parameter eta (second Hubble slow-roll)
 *
 * @f[
 *   \eta_H \equiv -\frac{\ddot{H}}{2H\dot{H}} = \epsilon_H - \frac{1}{2}\frac{d\ln\epsilon_H}{dN}
 * @f]
 *
 * In slow-roll approximation:
 * @f[
 *   \eta_V \approx M_{pl}^2 \frac{V''}{V}
 * @f]
 *
 * @param V           Potential value V(φ)
 * @param d2V_dphi2   Second derivative d²V/dφ²
 * @param M_pl        Reduced Planck mass
 * @return            Slow-roll eta η_V
 */
double slow_roll_eta(double V, double d2V_dphi2, double M_pl);

/**
 * @brief Second-order slow-roll parameter xi^2
 *
 * @f[
 *   \xi_V^2 \equiv M_{pl}^4 \frac{V' V'''}{V^2}
 * @f]
 *
 * Needed for running of the spectral index α_s.
 *
 * @param V           V(φ)
 * @param dV_dphi     V'(φ)
 * @param d3V_dphi3   V'''(φ)
 * @param M_pl        Reduced Planck mass
 * @return            ξ²
 *
 * Reference: Liddle & Lyth §7.5
 */
double slow_roll_xi2(double V, double dV_dphi, double d3V_dphi3, double M_pl);

/**
 * @brief Third-order slow-roll parameter omega^3
 *
 * @f[
 *   \omega_V^3 \equiv M_{pl}^6 \frac{V'^2 V^{(4)}}{V^3}
 * @f]
 *
 * @param V              V(φ)
 * @param dV_dphi        V'(φ)
 * @param d4V_dphi4      V''''(φ)
 * @param M_pl           Reduced Planck mass
 * @return               ω³
 */
double slow_roll_omega3(double V, double dV_dphi, double d4V_dphi4, double M_pl);

/**
 * @brief Hubble slow-roll parameter epsilon_H from H(φ) data
 *
 * @f[
 *   \epsilon_H(\phi) \equiv \frac{M_{pl}^2}{2} \left(\frac{H'}{H}\right)^2
 * @f]
 *
 * This is exact (not slow-roll approximated) when H(φ) is known.
 *
 * @param H         Hubble parameter at φ
 * @param dH_dphi   dH/dφ
 * @param M_pl      Reduced Planck mass
 * @return          ε_H (exact Hubble slow-roll)
 *
 * Reference: Baumann §5.2.2
 */
double hubble_slow_roll_epsilon(double H, double dH_dphi, double M_pl);

/**
 * @brief Inflation end condition: ε = 1
 *
 * Finds the field value φ_end where ε(φ) = 1 using bisection.
 * Inflation ends when the universe stops accelerating (ä = 0 ⇔ ε_H = 1).
 *
 * @param phi_start     Starting field value (must have ε < 1)
 * @param phi_min       Lower bound for search
 * @param V_func        Potential function V(φ)
 * @param dV_func       Derivative V'(φ)
 * @param M_pl          Reduced Planck mass
 * @param tol           Convergence tolerance
 * @param max_iter      Maximum iterations
 * @return              φ_end where ε(φ_end) = 1
 *
 * Algorithm: Bisection on h(φ) = ε(φ) - 1
 */
double end_of_inflation_field(double phi_start, double phi_min,
                              double (*V_func)(double),
                              double (*dV_func)(double),
                              double M_pl, double tol, int max_iter);

/* ============================================================================
 * L1: Inflation State and Parameters
 * ============================================================================ */

/**
 * @brief Complete inflation parameter set (L1 Definition)
 *
 * Contains all parameters describing a single-field slow-roll inflation model.
 */
typedef struct {
    double phi;           /**< Inflaton field value (in M_pl units) */
    double phi_dot;       /**< Inflaton field velocity dφ/dt */
    double H;             /**< Hubble parameter */
    double a;             /**< Scale factor (normalized to a_end=1) */
    double epsilon;       /**< Slow-roll ε */
    double eta;           /**< Slow-roll η */
    double xi2;           /**< Slow-roll ξ² */
    double V;             /**< Potential energy density */
    double rho;           /**< Total energy density */
    double p;             /**< Pressure */
    double w;             /**< Equation of state w = p/ρ */
    double N;             /**< Number of e-folds from start */
    double N_end;         /**< Total e-folds to end of inflation */
    double N_star;        /**< E-folds at horizon crossing of pivot scale */
    int    ended;         /**< Flag: has inflation ended? */
} InflationState;

/**
 * @brief Initialize inflation state at a given field value.
 *
 * Sets up initial conditions assuming slow-roll: φ̇ ≈ -V'/(3H), H² ≈ V/(3M_pl²).
 *
 * @param state       State to initialize
 * @param phi0        Initial field value
 * @param V_func      Potential V(φ)
 * @param dV_func     Derivative V'(φ)
 * @param M_pl        Reduced Planck mass
 */
void inflation_state_init(InflationState *state, double phi0,
                          double (*V_func)(double),
                          double (*dV_func)(double),
                          double M_pl);

/**
 * @brief Compute the equation of state parameter w for the inflaton.
 *
 * @f[
 *   w = \frac{p}{\rho} = \frac{\frac{1}{2}\dot{\phi}^2 - V}{\frac{1}{2}\dot{\phi}^2 + V}
 * @f]
 *
 * @param phi_dot   Field velocity
 * @param V         Potential energy
 * @return          w, in [-1, 1]. w ≈ -1 during slow-roll.
 */
double inflaton_eos(double phi_dot, double V);

/* ============================================================================
 * L2: Number of E-folds
 * ============================================================================ */

/**
 * @brief Number of e-folds in slow-roll approximation.
 *
 * @f[
 *   N(\phi) \approx \frac{1}{M_{pl}^2} \int_{\phi_{end}}^{\phi} \frac{V}{V'} d\phi'
 * @f]
 *
 * Integrates from φ_end (end of inflation) backward to φ.
 * Uses Simpson's rule for numerical integration.
 *
 * @param phi         Current field value (> φ_end)
 * @param phi_end     Field value at end of inflation
 * @param V_func      Potential V(φ)
 * @param dV_func     Derivative V'(φ)
 * @param M_pl        Reduced Planck mass
 * @param n_steps     Number of integration steps
 * @return            N(φ), number of e-folds from φ to φ_end
 *
 * Algorithm: Simpson's composite rule (L5 Computational Method)
 * Reference: Liddle & Lyth §5.4
 */
double e_folds_slow_roll(double phi, double phi_end,
                         double (*V_func)(double),
                         double (*dV_func)(double),
                         double M_pl, int n_steps);

/**
 * @brief E-folds between two field values using trapezoidal integration.
 *
 * @param phi_i       Initial field value
 * @param phi_f       Final field value
 * @param V_func      Potential V(φ)
 * @param dV_func     Derivative V'(φ)
 * @param M_pl        Reduced Planck mass
 * @param n_steps     Number of integration steps
 * @return            ΔN between φ_i and φ_f
 */
double e_folds_delta(double phi_i, double phi_f,
                     double (*V_func)(double),
                     double (*dV_func)(double),
                     double M_pl, int n_steps);

/**
 * @brief Analytic e-folds for quadratic potential V = ½m²φ².
 *
 * @f[
 *   N = \frac{\phi^2}{4M_{pl}^2} - \frac{1}{2}
 * @f]
 *
 * @param phi     Field value (M_pl)
 * @param M_pl    Reduced Planck mass
 * @return        N(φ)
 *
 * Reference: Liddle & Lyth (2000), Eq. 5.45
 */
double e_folds_quadratic_analytic(double phi, double M_pl);

/**
 * @brief Analytic e-folds for quartic potential V = λφ⁴/4.
 *
 * @f[
 *   N = \frac{\phi^2}{8M_{pl}^2} - \frac{1}{2}
 * @f]
 *
 * @param phi     Field value (M_pl)
 * @param M_pl    Reduced Planck mass
 * @return        N(φ)
 */
double e_folds_quartic_analytic(double phi, double M_pl);

/**
 * @brief Field value given N e-folds before end (quadratic potential).
 *
 * Inverse of e_folds_quadratic_analytic.
 *
 * @param N       Number of e-folds (N* ≈ 50-60)
 * @param M_pl    Reduced Planck mass
 * @return        φ(N e-folds before end)
 */
double field_from_efolds_quadratic(double N, double M_pl);

/**
 * @brief Field value given N e-folds before end (quartic potential).
 *
 * @param N       Number of e-folds
 * @param M_pl    Reduced Planck mass
 * @return        φ(N)
 */
double field_from_efolds_quartic(double N, double M_pl);

/* ============================================================================
 * L4: Friedmann Equations with Scalar Field
 * ============================================================================ */

/**
 * @brief Hubble parameter from energy density (Friedmann I).
 *
 * @f[
 *   H^2 = \frac{\rho}{3M_{pl}^2}
 * @f]
 *
 * For a spatially flat FLRW universe dominated by the inflaton.
 *
 * @param rho    Total energy density
 * @param M_pl   Reduced Planck mass
 * @return       Hubble parameter H
 */
double friedmann_hubble(double rho, double M_pl);

/**
 * @brief Acceleration equation (Friedmann II) for inflaton.
 *
 * @f[
 *   \frac{\ddot{a}}{a} = -\frac{1}{6M_{pl}^2}(\rho + 3p) = H^2(1 - \epsilon_H)
 * @f]
 *
 * @param rho      Energy density
 * @param p        Pressure
 * @param M_pl     Reduced Planck mass
 * @return         ä/a (can be positive during inflation!)
 */
double friedmann_acceleration(double rho, double p, double M_pl);

/**
 * @brief Klein-Gordon equation RHS for numerical integration.
 *
 * @f[
 *   \ddot{\phi} + 3H\dot{\phi} + V'(\phi) = 0
 * @f]
 *
 * Returns d²φ/dt² given (φ, φ̇, H).
 *
 * @param phi_dot       Field velocity φ̇
 * @param dV_dphi       Potential derivative V'
 * @param H             Hubble parameter
 * @return              φ̈
 */
double klein_gordon_acceleration(double phi_dot, double dV_dphi, double H);

/**
 * @brief Single RK4 step for the inflaton background system.
 *
 * Evolves (φ, φ̇) one timestep dt using the coupled ODEs:
 *   dφ/dt = φ̇
 *   dφ̇/dt = -3H φ̇ - V'
 * with H = sqrt(½φ̇² + V) / (√3 M_pl).
 *
 * @param phi         [in/out] Field value
 * @param phi_dot     [in/out] Field velocity
 * @param dt          Time step
 * @param V_func      Potential V(φ)
 * @param dV_func     Derivative V'(φ)
 * @param M_pl        Reduced Planck mass
 *
 * Algorithm: Classical RK4 (L5 Computational Method)
 */
void inflaton_rk4_step(double *phi, double *phi_dot, double dt,
                       double (*V_func)(double),
                       double (*dV_func)(double),
                       double M_pl);

/* ============================================================================
 * L2: Horizon and Causality
 * ============================================================================ */

/**
 * @brief Comoving Hubble radius (inverse).
 *
 * @f[
 *   (aH)^{-1} = \frac{1}{aH}
 * @f]
 *
 * Horizon shrinks during inflation (solving the horizon problem).
 *
 * @param a      Scale factor
 * @param H      Hubble parameter
 * @return       (aH)⁻¹
 */
double comoving_hubble_radius(double a, double H);

/**
 * @brief Check if a mode k exits the horizon.
 *
 * A mode exits (freezes out) when k < aH, i.e., its wavelength exceeds
 * the Hubble radius.
 *
 * @param k      Comoving wavenumber
 * @param a      Scale factor
 * @param H      Hubble parameter
 * @return       1 if k has exited horizon, 0 otherwise
 */
int horizon_exited(double k, double a, double H);

/**
 * @brief Horizon problem: ratio of comoving scales at CMB vs now.
 *
 * Without inflation, causally disconnected patches at last scattering
 * would subtend ~1° on the sky. Inflation solves this by making the
 * comoving Hubble radius shrink.
 *
 * @param a_end        Scale factor at end of inflation
 * @param a_begin      Scale factor at start of inflation
 * @param H_begin      H at start of inflation
 * @param H_end        H at end of inflation
 * @return             Ratio of comoving Hubble radii (should be ≫ 1)
 */
double horizon_problem_ratio(double a_end, double a_begin,
                             double H_begin, double H_end);

/* ============================================================================
 * L5: Hamilton-Jacobi Formalism
 * ============================================================================ */

/**
 * @brief Compute V(φ) from H(φ) via Hamilton-Jacobi equation.
 *
 * @f[
 *   V(\phi) = 3M_{pl}^2 H^2(\phi) - 2M_{pl}^4 [H'(\phi)]^2
 * @f]
 */
double potential_from_hubble(double H, double dH_dphi, double M_pl);

/**
 * @brief Compute V'(φ) from H(φ) via Hamilton-Jacobi.
 */
double potential_derivative_from_hubble(double H, double dH_dphi,
                                        double d2H_dphi2, double M_pl);

/**
 * @brief Number of e-folds from H(φ):
 * @f[
 *   N(\phi) = (1/M_{pl}^2) \int_{\phi_{end}}^{\phi} H/H' d\phi'
 * @f]
 */
double e_folds_from_hubble(double phi, double phi_end,
                           double (*H_func)(double),
                           double (*dH_func)(double),
                           double M_pl, int n_steps);

/* ============================================================================
 * L8-L9: Stochastic and Eternal Inflation
 * ============================================================================ */

/** Check if eternal inflation condition is met. */
int is_eternal_inflation(double H, double dV_dphi);

/** Eternal inflation via power spectrum amplitude (P_R > 1). */
int eternal_from_power_spectrum(double As);

/** Classicality parameter for quantum-to-classical transition. */
double classicality_parameter(double k, double tau);

/** Squeezing parameter for inflationary perturbations. */
double squeezing_parameter(double k, double tau);

/* ============================================================================
 * L3: Mukhanov-Sasaki Equation
 * ============================================================================ */

/**
 * @brief RHS of Mukhanov-Sasaki equation for curvature perturbation modes.
 *
 * @f[
 *   v_k'' + \left(k^2 - \frac{z''}{z}\right) v_k = 0
 * @f]
 *
 * where v_k = z ζ_k, z = a φ̇ / H, and primes denote d/dτ (conformal time).
 *
 * @param k         Comoving wavenumber
 * @param zpp_over_z   z''/z effective potential term
 * @param v         Mode function value
 * @param dv        Mode function derivative
 * @param d2v       [out] Second derivative v_k''
 *
 * Reference: Baumann §7.3, Mukhanov, Feldman & Brandenberger (1992)
 */
void mukhanov_sasaki_rhs(double k, double zpp_over_z,
                         double v, double dv, double *d2v);

/**
 * @brief Compute z''/z for Mukhanov-Sasaki equation.
 *
 * @f[
 *   \frac{z''}{z} = \frac{a''}{a} + \frac{\phi''}{\phi'}\frac{a'}{a}
 *                   + \left(\frac{\phi''}{\phi'}\right)^2 + \frac{\phi'''}{\phi'}
 * @f]
 *
 * where z(τ) = a φ̇ / H.
 *
 * @param a         Scale factor
 * @param d2a       a'' (second conformal time derivative)
 * @param phi_prime φ' (dφ/dτ)
 * @return          z''/z
 */
double compute_zpp_over_z(double a, double d2a, double phi_prime);

#ifdef __cplusplus
}
#endif

#endif /* INFLATION_H */
