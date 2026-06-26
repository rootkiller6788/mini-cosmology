/**
 * @file inflation_observables.c
 * @brief CMB and LSS observable predictions, model constraint checking.
 *
 * Connects inflationary theory to cosmological observations:
 * CMB temperature/polarization (Planck, BICEP/Keck), large-scale structure,
 * and future CMB-S4 projections. Enables direct model-observation comparison.
 *
 * Knowledge coverage: L7 (Applications), L8 (Advanced constraints)
 */

#include "inflation_observables.h"
#include "inflation_potentials.h"
#include "inflation.h"
#include <math.h>
#include <stdio.h>

/* ============================================================================
 * L7: CMB Constraint Initialization — Planck 2018
 *
 * Planck 2018 TT,TE,EE+lowE+lensing (A&A 641, A10, 2020)
 * Combined with BICEP/Keck 2015 for r constraint.
 * ============================================================================ */

void cmb_constraints_planck2018(CMBConstraints *cmb)
{
    if (!cmb) return;
    cmb->ns_mean        = 0.9649;
    cmb->ns_sigma       = 0.0042;
    cmb->r_upper        = 0.056;    /* 95% CL, TT,TE,EE+lowE+lensing+BK15 */
    cmb->lnAs_mean      = 3.044;
    cmb->lnAs_sigma     = 0.014;
    cmb->alpha_s_mean   = -0.0045;
    cmb->alpha_s_sigma  = 0.0067;
    cmb->fNL_local_sigma = 5.1;     /* Planck 2018: f_NL^local = -0.9 ± 5.1 */
    cmb->source         = "Planck 2018 (A&A 641, A10)";
}

void cmb_constraints_bk18(CMBConstraints *cmb)
{
    if (!cmb) return;
    /* BICEP/Keck 2018 + Planck 2018 */
    cmb->ns_mean        = 0.9649;
    cmb->ns_sigma       = 0.0042;
    cmb->r_upper        = 0.036;    /* 95% CL, BK18 + Planck */
    cmb->lnAs_mean      = 3.044;
    cmb->lnAs_sigma     = 0.014;
    cmb->alpha_s_mean   = -0.0045;
    cmb->alpha_s_sigma  = 0.0067;
    cmb->fNL_local_sigma = 5.1;
    cmb->source         = "BICEP/Keck 2021 (PRL 127, 151301) + Planck 2018";
}

void cmb_constraints_s4_projection(CMBConstraints *cmb)
{
    if (!cmb) return;
    /* CMB-S4 Science Book projections (arXiv:1610.02743) */
    cmb->ns_mean        = 0.9649;
    cmb->ns_sigma       = 0.002;    /* factor ~2 improvement over Planck */
    cmb->r_upper        = 0.001;    /* σ(r) ≈ 5×10⁻⁴, 95% CL ≈ 0.001 */
    cmb->lnAs_mean      = 3.044;
    cmb->lnAs_sigma     = 0.005;
    cmb->alpha_s_mean   = -0.0045;
    cmb->alpha_s_sigma  = 0.002;
    cmb->fNL_local_sigma = 1.0;     /* projected sensitivity */
    cmb->source         = "CMB-S4 Projection (arXiv:1610.02743)";
}

/* ============================================================================
 * L7: Model-Observation Compatibility Tests
 * ============================================================================ */

int is_planck_compatible_1sigma(const PowerSpectrum *ps,
                                const CMBConstraints *cmb)
{
    if (!ps || !cmb) return 0;

    /* Check n_s at 1σ */
    double ns_diff = ps->n_s - cmb->ns_mean;
    int ns_ok = (fabs(ns_diff) <= cmb->ns_sigma);

    /* Check r upper bound */
    int r_ok = (ps->r <= cmb->r_upper) || (!ps->has_tensors);

    /* Check A_s amplitude (log scale) */
    double lnAs = ps->A_s > 0.0 ? log(1.0e10 * ps->A_s) : -999.0;
    double lnAs_diff = lnAs - cmb->lnAs_mean;
    int lnAs_ok = (fabs(lnAs_diff) <= cmb->lnAs_sigma);

    return ns_ok && r_ok && lnAs_ok;
}

double chi2_ns(double ns, const CMBConstraints *cmb)
{
    if (!cmb) return 0.0;
    double diff = ns - cmb->ns_mean;
    return (diff * diff) / (cmb->ns_sigma * cmb->ns_sigma);
}

int r_exceeds_bound(double r, const CMBConstraints *cmb)
{
    if (!cmb) return 0;
    return (r > cmb->r_upper) ? 1 : 0;
}

/* ============================================================================
 * L7: n_s–r Trajectory — Model Prediction Curve
 *
 * Computes the curve in the (n_s, r) plane traced by a potential as
 * the number of e-folds N varies. This is the standard diagnostic:
 * potentials that fall within the Planck contours for reasonable N
 * are viable; those that don't are ruled out.
 *
 * Uses wrapper functions to bridge the function signature gap:
 * core functions expect double(*)(double), but potential functions
 * take (double, const double*). We wrap the potential in static context.
 * ============================================================================ */

/* Static context for function signature bridging */
static const InflatonPotential *traj_pot = NULL;

static double traj_V(double phi) {
    return traj_pot->V(phi, traj_pot->params);
}
static double traj_dV(double phi) {
    return traj_pot->dV(phi, traj_pot->params);
}

void compute_ns_r_trajectory(const InflatonPotential *pot,
                             double N_min, double N_max, int N_pts,
                             double M_pl,
                             double *ns_out, double *r_out, double *phi_out)
{
    if (!pot || !ns_out || !r_out || N_pts < 2) return;
    if (N_min < 1.0) N_min = 1.0;
    if (N_max <= N_min) N_max = N_min + 10.0;

    /* Set context for wrappers */
    traj_pot = pot;

    /* First find φ_end (ε = 1) by scanning from large φ downward */
    double phi_end = 0.0;
    {
        double phi_scan = 20.0;
        int found = 0;
        for (int i = 0; i < 1000; i++) {
            double eps, eta;
            inflaton_potential_slowroll(pot, phi_scan, M_pl, &eps, &eta);
            if (eps >= 1.0) {
                phi_end = phi_scan;
                found = 1;
                break;
            }
            phi_scan -= 0.02;
            if (phi_scan < 0.001) break;
        }
        if (!found) phi_end = 0.1; /* fallback */
    }

    /* For each target N, find φ by bisection */
    for (int ipt = 0; ipt < N_pts; ipt++) {
        double N_target = N_min + (N_max - N_min)
                          * (double)ipt / (double)(N_pts - 1);

        /* Bisection to find φ that gives N_target */
        double phi_lo = phi_end * 1.001;
        double phi_hi = phi_end * 20.0;
        double phi_mid;

        /* Expand upper bound until N(phi_hi) > N_target */
        for (int j = 0; j < 50; j++) {
            double N_hi = e_folds_slow_roll(phi_hi, phi_end,
                                           traj_V, traj_dV, M_pl, 200);
            if (N_hi >= N_target) break;
            phi_hi *= 2.0;
        }

        for (int iter = 0; iter < 60; iter++) {
            phi_mid = 0.5 * (phi_lo + phi_hi);
            double N_mid = e_folds_slow_roll(phi_mid, phi_end,
                                            traj_V, traj_dV, M_pl, 200);

            if (fabs(N_mid - N_target) < 0.01
                || fabs(phi_hi - phi_lo) < 1e-8) {
                break;
            }

            if (N_mid < N_target) {
                phi_lo = phi_mid;
            } else {
                phi_hi = phi_mid;
            }
        }

        double phi_N = 0.5 * (phi_lo + phi_hi);

        /* Compute slow-roll parameters at this φ */
        double eps, eta;
        inflaton_potential_slowroll(pot, phi_N, M_pl, &eps, &eta);

        ns_out[ipt]  = spectral_index_ns(eps, eta);
        r_out[ipt]   = tensor_to_scalar_ratio(eps);
        if (phi_out) phi_out[ipt] = phi_N;
    }
}

/* ============================================================================
 * L7: Reheating Physics
 *
 * After inflation, the inflaton must decay to produce the Standard Model
 * radiation bath. The reheating temperature T_RH and equation of state
 * w_reh affect the mapping from N_* to CMB scales.
 * ============================================================================ */

double reheating_temperature(double Gamma_phi, double g_star, double M_pl)
{
    /* T_RH ≈ 0.2 (200/g_*)^{1/4} √(Γ_φ M_pl)
     *
     * From: H(T_RH) = Γ_φ, with H² = (π²/90) g_* T⁴ / M_pl²
     * ⇒ T_RH = (90/(π² g_*))^{1/4} √(Γ_φ M_pl)
     * 0.2 ≈ 0.5 × (90/π²)^{1/4} including prefactors
     */
    if (Gamma_phi <= 0.0 || g_star <= 0.0) return 0.0;
    double prefactor = pow(90.0 / (M_PI * M_PI * g_star), 0.25);
    return prefactor * sqrt(Gamma_phi * M_pl);
}

double reheating_temperature_max(double rho_end, double g_star)
{
    /* Instantaneous reheating: all ρ_end → radiation */
    if (rho_end <= 0.0) return 0.0;
    double prefactor = pow(30.0 / (M_PI * M_PI * g_star), 0.25);
    return prefactor * pow(rho_end, 0.25);
}

double reheating_efolds(double rho_end, double rho_reh, double w_bar_reh)
{
    /* N_reh = [1/(1 - 3w̄)] ln(ρ_end/ρ_reh)
     *
     * During matter-like reheating (w̄ ≈ 0): N_reh = ln(ρ_end/ρ_reh)
     * During radiation-like (w̄ ≈ 1/3): N_reh → ∞ (no transition)
     * Zeldovich stiff matter (w̄ = 1): N_reh = -½ ln(ρ_end/ρ_reh)
     */
    if (rho_end <= 0.0 || rho_reh <= 0.0) return 0.0;
    double denom = 1.0 - 3.0 * w_bar_reh;
    if (fabs(denom) < 1e-15) return INFINITY; /* w = 1/3 case */
    return log(rho_end / rho_reh) / denom;
}

double pivot_efolds_with_reheating(double r, double rho_star14,
                                   double g_star_reh, double w_bar_reh,
                                   double N_reh)
{
    /* Formula from Liddle & Leach (2003), Eq. 7:
     *
     * N_* ≈ 57.3 + ¼ ln(r/0.1) + ¼ ln(ρ_*^{1/4} / 10^{16} GeV)
     *        - (1/12) ln(g_{*reh}/200) - (1-3w̄_reh)/12 N_reh
     *
     * This accounts for the uncertainty in the post-inflationary
     * expansion history. For GUT-scale inflation, N_* ≈ 55-60.
     */
    double N0 = 57.3;
    double term_r = (r > 0.0) ? 0.25 * log(r / 0.1) : 0.0;
    double term_rho = 0.25 * log(rho_star14 / 1.0e16);
    double term_g = -(1.0 / 12.0) * log(g_star_reh / 200.0);
    double term_w = -(1.0 - 3.0 * w_bar_reh) / 12.0 * N_reh;

    return N0 + term_r + term_rho + term_g + term_w;
}

/* ============================================================================
 * L7: Gravitational Wave Predictions
 *
 * Tensor modes from inflation produce a stochastic GW background.
 * The amplitude is directly related to the energy scale of inflation:
 * V^{1/4} ≈ 1.0×10^{16} GeV × (r/0.01)^{1/4}.
 * ============================================================================ */

double gw_energy_density_today(double PT_k, double Omega_r_h2)
{
    /* Ω_GW(k) h² = (Ω_r h² / 24) × P_T(k) (approx, flat transfer) */
    return Omega_r_h2 * PT_k / 24.0;
}

double gw_frequency_from_k(double k)
{
    /* f = k/(2π a₀) ≈ 1.546×10^{-15} × (k / 0.05 Mpc⁻¹) Hz
     *
     * Derivation: a₀ = 1, H₀ = 100 h km/s/Mpc,
     * c = 3×10⁵ km/s → k/a₀ in Hz
     * f = k c / (2π) where k is in Mpc⁻¹ and c in km/s.
     * 1 Mpc⁻¹ = 0.971×10^{-14} Hz (in H₀/100 units).
     */
    return k * 1.546e-15 / 0.05;
}

/* ============================================================================
 * L8: Isocurvature Perturbations
 *
 * Adiabatic perturbations (δ(n_b/n_γ) = 0) are the generic prediction
 * of single-field inflation. Isocurvature modes would indicate additional
 * light degrees of freedom during inflation.
 *
 * Planck 2018: no evidence for isocurvature; β_iso < 0.038 (95% CL).
 * ============================================================================ */

double isocurvature_fraction(double P_R, double P_S)
{
    double total = P_R + P_S;
    if (total < 1e-300) return 0.0;
    return P_S / total;
}

int isocurvature_planck_compatible(double beta_iso)
{
    /* Planck 2018 constraint: β_iso(0.05 Mpc⁻¹) < 0.038 at 95% CL
     * for uncorrelated CDM isocurvature */
    return (beta_iso < 0.038) ? 1 : 0;
}
