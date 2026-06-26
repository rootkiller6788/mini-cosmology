/**
 * @file inflation.h
 * @brief Cosmic inflation -- the leading paradigm for the universe's earliest moments.
 *
 * Reference: Liddle & Lyth, Cosmological Inflation & Large-Scale Structure (2000)
 *            Baumann, TASI Lectures on Inflation (arXiv:0907.5424)
 *            Planck Collaboration, A&A 641, A10 (2020)
 *
 * Knowledge Map:
 *   L1 - Definitions: slow-roll parameters, e-folds, inflaton potential
 *   L2 - Core Concepts: exponential expansion, horizon solution, reheating
 *   L3 - Math Struct: scalar field dynamics in FLRW, phase space
 *   L4 - Fundamental Laws: Klein-Gordon eq in expanding background,
 *                         Friedmann eq with scalar field dominance
 *   L5 - Methods: slow-roll approximation, numerical integration
 *   L6 - Canonical: quadratic, Starobinsky, hilltop potentials
 *   L7 - Applications: CMB constraints on n_s, r; Planck 2018 bounds
 *   L8 - Advanced: multi-field inflation, non-Gaussianity
 *   L9 - Research Frontiers: primordial B-modes, LiteBIRD, CMB-S4
 */

#ifndef INFLATION_H
#define INFLATION_H

#include "friedmann.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ========================================================================
 * SECTION 1 - Inflation Data Structures
 * ======================================================================== */

/**
 * @enum InflationPotentialType
 * @brief Canonical single-field inflation potentials.
 */
typedef enum {
    INFLATION_POTENTIAL_QUADRATIC,
    INFLATION_POTENTIAL_QUARTIC,
    INFLATION_POTENTIAL_STAROBINSKY,
    INFLATION_POTENTIAL_HILLTOP,
    INFLATION_POTENTIAL_NATURAL,
    INFLATION_POTENTIAL_POWER_LAW,
    INFLATION_POTENTIAL_CUSTOM
} InflationPotentialType;

/**
 * @struct InflationParams
 * @brief Parameters describing an inflationary model.
 */
typedef struct {
    InflationPotentialType pot_type;
    double V0;
    double mass;
    double lambda;
    double mu;
    double p;
    double f;
    double phi_initial;
    double phi_end;
    double phi_star;
} InflationParams;

/**
 * @struct InflationObservables
 * @brief Cosmological observables from inflation.
 */
typedef struct {
    double n_s;
    double alpha_s;
    double beta_s;
    double r;
    double n_t;
    double A_s;
    double A_t;
    double N_star;
    double delta_phi;
} InflationObservables;

/* ========================================================================
 * SECTION 2 - Slow-Roll Parameters (L1 Definitions, L4 Fundamental Laws)
 * ======================================================================== */

/**
 * @brief Evaluate the inflaton potential V(phi) for a given model type.
 * @param params   Inflation model parameters
 * @param phi      Field value [Mpl]
 * @return         V(phi) [Mpl^4]
 */
double inflation_potential(const InflationParams *params, double phi);

/**
 * @brief First derivative of the potential: dV/dphi [Mpl^3].
 */
double inflation_potential_derivative(const InflationParams *params, double phi);

/**
 * @brief Second derivative of the potential: d^2V/dphi^2 [Mpl^2].
 */
double inflation_potential_second_derivative(const InflationParams *params,
                                              double phi);

/**
 * @brief First slow-roll parameter epsilon_V:
 *   epsilon_V = (M_pl^2 / (16*pi)) * (V' / V)^2
 */
double inflation_slowroll_epsilon(const InflationParams *params, double phi);

/**
 * @brief Second slow-roll parameter eta_V:
 *   eta_V = (M_pl^2 / (8*pi)) * (V'' / V)
 */
double inflation_slowroll_eta(const InflationParams *params, double phi);

/**
 * @brief Third slow-roll parameter xi_V^2.
 */
double inflation_slowroll_xi2(const InflationParams *params, double phi);

/* ========================================================================
 * SECTION 3 - Number of e-folds (L3 Mathematical Structures)
 * ======================================================================== */

/**
 * @brief Number of e-folds from phi_start to phi_end:
 *   N = int (1/M_pl^2) * (V/V') dphi  (slow-roll approximation)
 */
double inflation_efolds(const InflationParams *params,
                         double phi_start, double phi_end, int n_steps);

/**
 * @brief Find phi_star such that N(phi_star, phi_end) = N_target.
 */
double inflation_phi_star_from_efolds(const InflationParams *params,
                                       double N_target, double phi_end,
                                       int n_steps);

/**
 * @brief Estimate N_star given reheating temperature.
 */
double inflation_efolds_from_reheating(double r, double V_star_over_V_end,
                                        double T_reh_GeV);

/* ========================================================================
 * SECTION 4 - Inflationary Observables (L7 Applications, L9 Frontiers)
 * ======================================================================== */

/**
 * @brief Compute all inflation observables at a given field value.
 */
int inflation_compute_observables(const InflationParams *params,
                                   double phi,
                                   InflationObservables *observables);

/**
 * @brief Scalar spectral index: n_s = 1 - 6*epsilon + 2*eta.
 */
double inflation_scalar_spectral_index(const InflationParams *params, double phi);

/**
 * @brief Tensor-to-scalar ratio: r = 16*epsilon.
 */
double inflation_tensor_scalar_ratio(const InflationParams *params, double phi);

/**
 * @brief Scalar power spectrum amplitude:
 *   A_s = V / (24*pi^2 * M_pl^4 * epsilon)
 */
double inflation_scalar_amplitude(const InflationParams *params, double phi);

/**
 * @brief Running of spectral index: alpha_s = dn_s/dlnk.
 */
double inflation_running_spectral_index(const InflationParams *params,
                                         double phi);

/**
 * @brief Tensor spectral index: n_t = -2*epsilon (consistency relation).
 */
double inflation_tensor_spectral_index(const InflationParams *params, double phi);

/* ========================================================================
 * SECTION 5 - Initialization
 * ======================================================================== */

void inflation_params_init(InflationParams *params,
                            InflationPotentialType pot_type);

void inflation_set_quadratic(InflationParams *params, double mass_Mpl);

void inflation_set_starobinsky(InflationParams *params, double V0);

void inflation_set_hilltop(InflationParams *params,
                            double V0, double mu_Mpl, double p);

/* ========================================================================
 * SECTION 6 - Lyth Bound & Field Excursion (L9 Research Frontiers)
 * ======================================================================== */

/**
 * @brief Lyth bound: Delta_phi/Mpl approx sqrt(r/0.01).
 */
double inflation_lyth_bound(double r);

/**
 * @brief Compute actual field excursion: |phi_star - phi_end|/Mpl.
 */
double inflation_field_excursion(const InflationParams *params);

/* ========================================================================
 * SECTION 7 - Horizon & Flatness Problems (L2 Core Concepts)
 * ======================================================================== */

/**
 * @brief Comoving Hubble radius after N e-folds of inflation.
 */
double inflation_comoving_hubble_radius(double N, double aH_initial);

/**
 * @brief E-folds required to solve horizon problem.
 */
double inflation_horizon_efolds_required(double H0, double T_reh_GeV);

/**
 * @brief Reheating temperature from inflaton decay.
 */
double inflation_reheating_temperature(double Gamma_phi_GeV, double g_star);

#ifdef __cplusplus
}
#endif

#endif /* INFLATION_H */
