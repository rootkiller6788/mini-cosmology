/**
 * @file inflation_observables.h
 * @brief CMB and LSS observable predictions from inflation (L7 Applications)
 *
 * Connects inflationary model parameters to observable quantities:
 * CMB temperature anisotropies, B-mode polarization, and large-scale structure.
 *
 * References:
 *   - Planck 2018 Results X: Constraints on Inflation (A&A 641, A10, 2020)
 *   - BICEP/Keck Collaboration, PRL 127, 151301 (2021)
 *   - CMB-S4 Science Book (2016)
 */

#ifndef INFLATION_OBSERVABLES_H
#define INFLATION_OBSERVABLES_H

#include "inflation_perturbations.h"
#include "inflation_potentials.h"
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L1: CMB Constraint Bounds
 * ============================================================================ */

/**
 * @brief CMB observational constraint set (L1 Definition).
 *
 * Encodes current and projected constraints on inflationary observables.
 */
typedef struct {
    double ns_mean;          /**< n_s central value */
    double ns_sigma;         /**< n_s 1σ uncertainty */
    double r_upper;          /**< r 95% CL upper limit */
    double lnAs_mean;        /**< ln(10^10 A_s) central value */
    double lnAs_sigma;       /**< ln(10^10 A_s) 1σ uncertainty */
    double alpha_s_mean;     /**< α_s central value */
    double alpha_s_sigma;    /**< α_s 1σ uncertainty */
    double fNL_local_sigma;  /**< σ(f_NL^local) */
    const char *source;      /**< Data source reference */
} CMBConstraints;

/**
 * @brief Initialize constraints to Planck 2018 TT,TE,EE+lowE+lensing.
 *
 * Values:
 *   n_s = 0.9649 ± 0.0042
 *   r < 0.056 (95% CL, TT,TE,EE+lowE+lensing+BK15)
 *   ln(10^10 A_s) = 3.044 ± 0.014
 *   α_s = -0.0045 ± 0.0067
 */
void cmb_constraints_planck2018(CMBConstraints *cmb);

/**
 * @brief Initialize constraints to Planck+BICEP/Keck 2021.
 *
 * Values:
 *   n_s = 0.9649 ± 0.0042
 *   r < 0.036 (95% CL, BK18+Planck)
 */
void cmb_constraints_bk18(CMBConstraints *cmb);

/**
 * @brief Projected CMB-S4 sensitivity.
 *
 * Values: σ(n_s) ≈ 0.002, σ(r) ≈ 0.0005 (σ, not upper limit!)
 */
void cmb_constraints_s4_projection(CMBConstraints *cmb);

/* ============================================================================
 * L7: Model-Observation Comparison
 * ============================================================================ */

/**
 * @brief Check if a model is compatible with Planck 2018 at 1σ.
 *
 * Returns 1 if |n_s - n_s^obs| < σ and r < r_upper.
 *
 * @param ps     Predicted power spectrum
 * @param cmb    Observational constraints
 * @return       1 if compatible, 0 otherwise
 */
int is_planck_compatible_1sigma(const PowerSpectrum *ps, const CMBConstraints *cmb);

/**
 * @brief Compute χ² for n_s given Planck constraints.
 *
 * @f[
 *   \chi^2 = \frac{(n_s - n_s^{\rm obs})^2}{\sigma_{n_s}^2}
 * @f]
 *
 * @param ns     Predicted n_s
 * @param cmb    Observational constraints
 * @return       χ² (1 dof)
 */
double chi2_ns(double ns, const CMBConstraints *cmb);

/**
 * @brief Check if predicted r exceeds the 95% CL upper bound.
 *
 * @param r       Predicted r
 * @param cmb     Observational constraints
 * @return        1 if r exceeds bound (model excluded), 0 otherwise
 */
int r_exceeds_bound(double r, const CMBConstraints *cmb);

/* ============================================================================
 * L7: n_s–r Trajectory Computation
 * ============================================================================ */

/**
 * @brief Compute the (n_s, r) trajectory for a potential as N varies.
 *
 * Evaluates n_s(N) and r(N) for N ∈ [N_min, N_max] in N_pts steps.
 * This is the standard way to visualize model predictions in the n_s-r plane.
 *
 * @param pot          Potential descriptor
 * @param N_min        Minimum e-folds (e.g., 50)
 * @param N_max        Maximum e-folds (e.g., 60)
 * @param N_pts        Number of points
 * @param M_pl         Reduced Planck mass
 * @param ns_out       [out] Array of n_s values (length N_pts)
 * @param r_out        [out] Array of r values (length N_pts)
 * @param phi_out      [out] Array of φ(N) values
 *
 * Algorithm:
 *   1. For each N, find φ such that N(φ, φ_end) = N_target
 *   2. Compute ε(φ), η(φ) → n_s, r
 *
 * Reference: Planck 2018 Inflation, Fig. 7
 */
void compute_ns_r_trajectory(const InflatonPotential *pot,
                             double N_min, double N_max, int N_pts,
                             double M_pl,
                             double *ns_out, double *r_out, double *phi_out);

/* ============================================================================
 * L7: Reheating and CMB
 * ============================================================================ */

/**
 * @brief Perturbative reheating temperature.
 *
 * @f[
 *   T_{\rm RH} \approx 0.2 \left(\frac{200}{g_*}\right)^{1/4}
 *                    \sqrt{\Gamma_\phi M_{pl}}
 * @f]
 *
 * where Γ_φ is the inflaton decay width and g_* is the number of
 * relativistic degrees of freedom at T_RH.
 *
 * @param Gamma_phi   Inflaton decay width (GeV)
 * @param g_star      Effective relativistic d.o.f. (SM: g_* ≈ 106.75)
 * @param M_pl        Reduced Planck mass (GeV)
 * @return            T_RH in GeV
 *
 * Reference: Kolb & Turner, "The Early Universe" (1990), Ch. 8
 */
double reheating_temperature(double Gamma_phi, double g_star, double M_pl);

/**
 * @brief Maximum possible reheating temperature (instantaneous decay).
 *
 * @f[
 *   T_{\rm max} \approx \left(\frac{30}{\pi^2 g_*}\right)^{1/4} \rho_{\rm end}^{1/4}
 * @f]
 *
 * @param rho_end    Energy density at end of inflation (GeV⁴)
 * @param g_star     Relativistic degrees of freedom
 * @return           T_max in GeV
 */
double reheating_temperature_max(double rho_end, double g_star);

/**
 * @brief E-folds of reheating from w_reh.
 *
 * @f[
 *   N_{\rm reh} = \frac{1}{1 - 3\bar{w}_{\rm reh}}
 *                 \ln\left(\frac{\rho_{\rm end}}{\rho_{\rm reh}}\right)
 * @f]
 *
 * @param rho_end     Energy density at end of inflation
 * @param rho_reh     Energy density at reheating
 * @param w_bar_reh   Average equation of state during reheating
 * @return            N_reh
 */
double reheating_efolds(double rho_end, double rho_reh, double w_bar_reh);

/**
 * @brief Compute N_* (e-folds at pivot) including reheating uncertainty.
 *
 * @f[
 *   N_* \approx 57 + \frac{1}{4}\ln\left(\frac{r}{0.1}\right)
 *                + \frac{1}{4}\ln\left(\frac{\rho_*^{1/4}}{10^{16}\,\rm GeV}\right)
 *                - \frac{1}{12}\ln\left(\frac{g_{*\rm reh}}{200}\right)
 *                - \frac{1-3\bar{w}_{\rm reh}}{12}N_{\rm reh}
 * @f]
 *
 * @param r            Tensor-to-scalar ratio
 * @param rho_star14   ρ_*^{1/4} (energy scale of inflation) in GeV
 * @param g_star_reh   g_* at reheating
 * @param w_bar_reh    EOS during reheating
 * @param N_reh        E-folds of reheating
 * @return             N_* (≈ 50-60 for typical models)
 */
double pivot_efolds_with_reheating(double r, double rho_star14,
                                   double g_star_reh, double w_bar_reh,
                                   double N_reh);

/* ============================================================================
 * L7: Gravitational Wave Predictions
 * ============================================================================ */

/**
 * @brief Present-day gravitational wave energy density from inflation.
 *
 * @f[
 *   \Omega_{\rm GW}(k) h^2 = \frac{\Omega_r h^2}{24}
 *                             \mathcal{P}_T(k)
 *                             \left[\frac{g_*(T_k)}{g_{*0}}\right]
 *                             \left[\frac{g_{*s0}}{g_{*s}(T_k)}\right]^{4/3}
 * @f]
 *
 * @param PT_k       Tensor power spectrum P_T(k)
 * @param Omega_r_h2 Radiation density today × h² (≈ 4.2e-5)
 * @return           Ω_GW(k) h²
 */
double gw_energy_density_today(double PT_k, double Omega_r_h2);

/**
 * @brief Frequency of GW mode that re-entered horizon today.
 *
 * @f[
 *   f \approx \frac{k}{2\pi a_0} \approx 1.5\times 10^{-15}
 *         \left(\frac{k}{0.05\,\rm Mpc^{-1}}\right)\,\rm Hz
 * @f]
 *
 * @param k      Comoving wavenumber (Mpc^{-1})
 * @return       f in Hz
 */
double gw_frequency_from_k(double k);

/* ============================================================================
 * L8: Isocurvature Constraints
 * ============================================================================ */

/**
 * @brief CDM isocurvature fraction β_iso.
 *
 * @f[
 *   \beta_{\rm iso}(k) = \frac{\mathcal{P}_{\mathcal{S}}(k)}
 *                              {\mathcal{P}_{\mathcal{R}}(k)
 *                               + \mathcal{P}_{\mathcal{S}}(k)}
 * @f]
 *
 * @param P_R      Scalar adiabatic power
 * @param P_S      Isocurvature power
 * @return         β_iso ∈ [0, 1]
 */
double isocurvature_fraction(double P_R, double P_S);

/* ============================================================================
 * L2: Decay Widths and Detailed Reheating
 * ============================================================================ */

double decay_width_to_fermions(double y, double m_phi);
double decay_width_to_bosons(double mu, double m_phi);
double decay_width_to_gauge_bosons(double g, double m_phi, double M);
double total_decay_width(const double *widths, int n_channels);
double reheating_temperature_exact(double Gamma_phi, double g_star, double M_pl);
double reheating_temperature_from_rho(double rho_reh, double g_star);
double reheating_temperature_from_efolds(double N_reh, double w_bar_reh,
                                         double rho_end, double g_star);
double effective_inflaton_mass(double d2V_at_min);

/* ============================================================================
 * L5+L8: Preheating — Mathieu Resonance
 * ============================================================================ */

double mathieu_q_parameter(double g, double Phi, double m_phi);
double mathieu_A_parameter(double k, double m_phi, double q);
int in_resonance_band(double A, double q);
double floquet_exponent(double A, double q);
double preheating_oscillation_count(double q, double mu_eff,
                                    double chi_init, double chi_final);
double thermalization_rate(double alpha, double T);
int is_thermalized(double alpha, double T, double M_pl);
double thermalization_min_temperature(double alpha, double M_pl);

/* ============================================================================
 * L7: Full N_* Computation
 * ============================================================================ */

double compute_N_star_full(double V_star, double epsilon_star,
                           double rho_end, double G_phi,
                           double g_star_reh, double w_bar_reh, double M_pl);
double infer_N_star_from_ns(double ns_measured,
                            double (*ns_predicted_N)(double N),
                            double N_guess, double tol, int max_iter);

/**
 * @brief Planck constraint on uncorrelated CDM isocurvature.
 *
 * Returns 1 if β_iso(0.05 Mpc⁻¹) is compatible with Planck < 0.038 (95% CL).
 *
 * @param beta_iso    Isocurvature fraction at pivot
 * @return            1 if compatible, 0 if excluded
 */
int isocurvature_planck_compatible(double beta_iso);

#ifdef __cplusplus
}
#endif

#endif /* INFLATION_OBSERVABLES_H */
