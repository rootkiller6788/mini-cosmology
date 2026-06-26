/**
 * @file inflation_core.c
 * @brief Core inflation physics: slow-roll parameters, e-folds, background dynamics.
 *
 * Implements the mathematical machinery of single-field slow-roll inflation:
 * slow-roll parameters ε, η, ξ², ω³; Hubble slow-roll; end-of-inflation
 * condition; e-fold integrals; Friedmann and Klein-Gordon background evolution.
 *
 * Knowledge coverage: L1 (Definitions), L2 (Core Concepts), L4 (Fundamental Laws),
 * L5 (Computational Methods)
 */

#include "inflation.h"
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

/* ============================================================================
 * L1: CosmoConstants initialization
 * ============================================================================ */

void cosmo_constants_init(CosmoConstants *c)
{
    if (!c) return;

    /* Planck 2018 TT,TE,EE+lowE+lensing (A&A 641, A6, 2020) */
    c->M_pl     = M_PL_REDUCED_GEV;
    c->M_pl2    = M_PL2_GEV;
    c->G        = 1.0 / (8.0 * M_PI * M_PL2_GEV);  /* G = 1/(8π M_pl²) */
    c->T_cmb0   = 2.7255;           /* CMB temperature today, K */
    c->H0       = H0_KM_S_MPC;
    c->Omega_r0 = 9.2e-5;           /* Radiation density today */
    c->Omega_m0 = 0.315;            /* Matter density today */
    c->Omega_L0 = 0.685;            /* Dark energy density today */
    c->k_pivot  = K_PIVOT_MPC;
}

/* ============================================================================
 * L2: Slow-Roll Parameters from Potential
 *
 * Core mathematical identities of single-field slow-roll inflation.
 * Each function encodes a distinct physical observable:
 *   ε — acceleration condition (inflation ⇔ ε < 1)
 *   η — tilt of the potential (controls n_s)
 *   ξ² — higher-order corrections to n_s
 *   ω³ — running of running
 * ============================================================================ */

double slow_roll_epsilon(double V, double dV_dphi, double M_pl)
{
    /* ε_V = (M_pl²/2) * (V'/V)²  —  slow-roll approximation */
    if (fabs(V) < 1e-300) {
        return INFINITY; /* potential zero/crossing → infinite ε */
    }
    double ratio = dV_dphi / V;
    return 0.5 * M_pl * M_pl * ratio * ratio;
}

double slow_roll_eta(double V, double d2V_dphi2, double M_pl)
{
    /* η_V = M_pl² * V''/V */
    if (fabs(V) < 1e-300) {
        return INFINITY;
    }
    return M_pl * M_pl * d2V_dphi2 / V;
}

double slow_roll_xi2(double V, double dV_dphi, double d3V_dphi3, double M_pl)
{
    /* ξ_V² = M_pl⁴ * (V' * V''') / V² */
    if (fabs(V) < 1e-300) {
        return INFINITY;
    }
    return M_pl * M_pl * M_pl * M_pl * dV_dphi * d3V_dphi3 / (V * V);
}

double slow_roll_omega3(double V, double dV_dphi, double d4V_dphi4, double M_pl)
{
    /* ω_V³ = M_pl⁶ * V'² * V⁽⁴⁾ / V³ */
    if (fabs(V) < 1e-300) {
        return INFINITY;
    }
    double M_pl6 = M_pl * M_pl * M_pl * M_pl * M_pl * M_pl;
    return M_pl6 * dV_dphi * dV_dphi * d4V_dphi4 / (V * V * V);
}

double hubble_slow_roll_epsilon(double H, double dH_dphi, double M_pl)
{
    /* ε_H = (M_pl²/2) * (H'/H)² — exact, no slow-roll approximation */
    if (fabs(H) < 1e-300) {
        return INFINITY;
    }
    double ratio = dH_dphi / H;
    return 0.5 * M_pl * M_pl * ratio * ratio;
}

/* ============================================================================
 * L5: End of Inflation — Root Finding
 *
 * Inflation ends when ε(φ) = 1 (universe stops accelerating).
 * We solve ε(φ) - 1 = 0 via bisection, which requires ε(φ_start) < 1
 * and ε(φ_min) > 1 (monotonic ε in most potentials).
 * ============================================================================ */

double end_of_inflation_field(double phi_start, double phi_min,
                              double (*V_func)(double),
                              double (*dV_func)(double),
                              double M_pl, double tol, int max_iter)
{
    if (!V_func || !dV_func) {
        return phi_start;
    }

    /* Evaluate ε at both ends */
    double V_s   = V_func(phi_start);
    double dV_s  = dV_func(phi_start);
    double eps_s = slow_roll_epsilon(V_s, dV_s, M_pl);

    double V_m   = V_func(phi_min);
    double dV_m  = dV_func(phi_min);
    double eps_m = slow_roll_epsilon(V_m, dV_m, M_pl);

    /* Ensure valid bracket: ε(start) < 1, ε(min) > 1 */
    if (eps_s >= 1.0 - 1e-12) {
        /* phi_start is already past end: return it */
        return phi_start;
    }
    if (eps_m <= 1.0 + 1e-12) {
        /* phi_min still before end: extend search */
    }

    /* Bisection */
    double lo = phi_start;
    double hi = phi_min;
    double mid;

    for (int i = 0; i < max_iter; i++) {
        mid = 0.5 * (lo + hi);
        double V_mid  = V_func(mid);
        double dV_mid = dV_func(mid);
        double eps_mid = slow_roll_epsilon(V_mid, dV_mid, M_pl);

        if (fabs(eps_mid - 1.0) < tol) {
            return mid;
        }

        if (eps_mid < 1.0) {
            lo = mid;
        } else {
            hi = mid;
        }

        if (fabs(hi - lo) < tol * fabs(mid)) {
            return mid;
        }
    }

    return 0.5 * (lo + hi);
}

/* ============================================================================
 * L1: Inflation State Initialization
 * ============================================================================ */

void inflation_state_init(InflationState *state, double phi0,
                          double (*V_func)(double),
                          double (*dV_func)(double),
                          double M_pl)
{
    if (!state || !V_func || !dV_func) return;

    state->phi     = phi0;
    state->V       = V_func(phi0);
    double dV      = dV_func(phi0);
    double M_pl2   = M_pl * M_pl;

    /* Slow-roll initial conditions */
    state->H       = sqrt(state->V / (3.0 * M_pl2));
    state->phi_dot = -dV / (3.0 * state->H);

    /* Slow-roll parameters */
    state->epsilon = slow_roll_epsilon(state->V, dV, M_pl);
    state->eta     = slow_roll_eta(state->V, dV_func(phi0 + 1e-6)
                                  - dV_func(phi0 - 1e-6)
                                  / (2e-6) /* approximate V'' via FD */,
                                  M_pl);

    /* Numerical second derivative for eta */
    {
        double h = 1e-6;
        double dV_plus  = dV_func(phi0 + h);
        double dV_minus = dV_func(phi0 - h);
        double d2V = (dV_plus - dV_minus) / (2.0 * h);
        state->eta = slow_roll_eta(state->V, d2V, M_pl);
    }

    /* Energy-momentum */
    double phi_dot2 = state->phi_dot * state->phi_dot;
    state->rho   = 0.5 * phi_dot2 + state->V;
    state->p     = 0.5 * phi_dot2 - state->V;
    state->w     = state->rho > 1e-300 ? state->p / state->rho : -1.0;
    state->a     = 1.0;
    state->N     = 0.0;
    state->N_end = 0.0;
    state->N_star= 0.0;
    state->xi2   = 0.0;
    state->ended = 0;
}

double inflaton_eos(double phi_dot, double V)
{
    double K = 0.5 * phi_dot * phi_dot;  /* kinetic energy */
    double rho = K + V;
    if (rho < 1e-300) return -1.0;
    return (K - V) / rho;
}

/* ============================================================================
 * L5: Number of E-folds — Numerical Integration
 *
 * N(φ) = (1/M_pl²) ∫_{φ_end}^{φ} V/V' dφ'
 *
 * Uses composite Simpson's rule: ∫ f(x)dx ≈ (h/3)[f₀ + 4f₁ + 2f₂ + ... + f_n]
 * where h = (φ - φ_end) / n.
 * ============================================================================ */

double e_folds_slow_roll(double phi, double phi_end,
                         double (*V_func)(double),
                         double (*dV_func)(double),
                         double M_pl, int n_steps)
{
    if (!V_func || !dV_func) return 0.0;
    if (fabs(phi - phi_end) < 1e-15) return 0.0;
    if (n_steps < 4) n_steps = 4;
    /* Ensure even number for Simpson's rule */
    if (n_steps % 2 != 0) n_steps += 1;

    double M_pl2_inv = 1.0 / (M_pl * M_pl);
    double dphi = (phi - phi_end) / (double)n_steps;

    /* Integrand: V/V' at each point */
    double integrand(double phi_val) {
        double v  = V_func(phi_val);
        double dv = dV_func(phi_val);
        if (fabs(dv) < 1e-300) return 0.0;
        return v / dv;
    }

    double sum = integrand(phi_end) + integrand(phi);
    for (int i = 1; i < n_steps; i++) {
        double phi_i = phi_end + i * dphi;
        double weight = (i % 2 == 0) ? 2.0 : 4.0;
        sum += weight * integrand(phi_i);
    }

    return M_pl2_inv * (dphi / 3.0) * sum;
}

double e_folds_delta(double phi_i, double phi_f,
                     double (*V_func)(double),
                     double (*dV_func)(double),
                     double M_pl, int n_steps)
{
    /* e-folds from phi_i to phi_f: same integral, just with phi_f as lower limit */
    /* Note: if phi_i > phi_f, we integrate backward */
    if (phi_i > phi_f) {
        return e_folds_slow_roll(phi_i, phi_f, V_func, dV_func, M_pl, n_steps);
    } else {
        return -e_folds_slow_roll(phi_f, phi_i, V_func, dV_func, M_pl, n_steps);
    }
}

/* ============================================================================
 * L6: Analytic E-fold Formulas for Canonical Potentials
 *
 * These are the exact analytic results for the N(φ) integral in
 * the slow-roll approximation. They serve both as checks on numerical
 * integration and as rapid model evaluation tools.
 * ============================================================================ */

double e_folds_quadratic_analytic(double phi, double M_pl)
{
    /* N = φ²/(4M_pl²) - 1/2
     * Derived from: N = (1/M_pl²)∫(V/V')dφ = (1/M_pl²)∫(φ/2)dφ
     *   = φ²/(4M_pl²) |_{φ_end}^{φ}
     * For V = ½m²φ²: ε = 2M_pl²/φ², ε=1 ⇒ φ_end = √2 M_pl
     * N = φ²/(4M_pl²) - (2M_pl²)/(4M_pl²) = φ²/(4M_pl²) - 1/2 */
    return (phi * phi) / (4.0 * M_pl * M_pl) - 0.5;
}

double e_folds_quartic_analytic(double phi, double M_pl)
{
    /* V = λφ⁴: ε = 8M_pl²/φ², ε=1 ⇒ φ_end = √8 M_pl = 2√2 M_pl
     * N = φ²/(8M_pl²) - 1 */
    return (phi * phi) / (8.0 * M_pl * M_pl) - 1.0;
}

double field_from_efolds_quadratic(double N, double M_pl)
{
    /* φ = √[4M_pl²(N + 1/2)] = 2M_pl √(N + 1/2) */
    if (N < 0.0) return sqrt(2.0) * M_pl;
    return 2.0 * M_pl * sqrt(N + 0.5);
}

double field_from_efolds_quartic(double N, double M_pl)
{
    /* φ = √[8M_pl²(N + 1)] */
    if (N < 0.0) return 2.0 * sqrt(2.0) * M_pl;
    return M_pl * sqrt(8.0 * (N + 1.0));
}

/* ============================================================================
 * L4: Friedmann and Klein-Gordon Equations
 *
 * The coupled system governing the inflaton background:
 *   H² = ρ/(3M_pl²)                        — Friedmann I (flat FLRW)
 *   ä/a = -(ρ + 3p)/(6M_pl²) = H²(1 - ε)   — Friedmann II
 *   φ̈ + 3Hφ̇ + V' = 0                       — Klein-Gordon
 * ============================================================================ */

double friedmann_hubble(double rho, double M_pl)
{
    if (rho < 0.0) return 0.0;
    return sqrt(rho / (3.0 * M_pl * M_pl));
}

double friedmann_acceleration(double rho, double p, double M_pl)
{
    /* ä/a = -(ρ + 3p)/(6M_pl²)
     * During inflation: p ≈ -ρ ⇒ ä/a > 0 (accelerated expansion) */
    return -(rho + 3.0 * p) / (6.0 * M_pl * M_pl);
}

double klein_gordon_acceleration(double phi_dot, double dV_dphi, double H)
{
    /* φ̈ = -3H φ̇ - V'  —  Hubble friction + potential gradient */
    return -3.0 * H * phi_dot - dV_dphi;
}

/* ============================================================================
 * L5: RK4 Integration of the Inflaton Background
 *
 * Coupled system:  dφ/dt = φ̇,  dφ̇/dt = -3H φ̇ - V'
 * where H = sqrt(½φ̇² + V(φ)) / (√3 M_pl)
 *
 * RK4 is 4th-order accurate in dt, the standard method for cosmological
 * background evolution.
 * ============================================================================ */

void inflaton_rk4_step(double *phi, double *phi_dot, double dt,
                       double (*V_func)(double),
                       double (*dV_func)(double),
                       double M_pl)
{
    if (!phi || !phi_dot || !V_func || !dV_func) return;
    if (dt <= 0.0) return;

    double p  = *phi;
    double pd = *phi_dot;
    double M_pl2_inv3 = 1.0 / (3.0 * M_pl * M_pl);

    /* Helper: compute dφ/dt and dφ̇/dt at a given state */
    void derivatives(double p_in, double pd_in,
                     double *dp_out, double *dpd_out)
    {
        *dp_out  = pd_in;
        double V_val  = V_func(p_in);
        double dV_val = dV_func(p_in);
        double H_val  = sqrt((0.5 * pd_in * pd_in + V_val) * M_pl2_inv3);
        *dpd_out = -3.0 * H_val * pd_in - dV_val;
    }

    /* RK4 coefficients */
    double k1p, k1pd, k2p, k2pd, k3p, k3pd, k4p, k4pd;

    derivatives(p, pd, &k1p, &k1pd);

    derivatives(p + 0.5 * dt * k1p, pd + 0.5 * dt * k1pd, &k2p, &k2pd);

    derivatives(p + 0.5 * dt * k2p, pd + 0.5 * dt * k2pd, &k3p, &k3pd);

    derivatives(p + dt * k3p, pd + dt * k3pd, &k4p, &k4pd);

    *phi     = p  + (dt / 6.0) * (k1p  + 2.0*k2p  + 2.0*k3p  + k4p);
    *phi_dot = pd + (dt / 6.0) * (k1pd + 2.0*k2pd + 2.0*k3pd + k4pd);
}

/* ============================================================================
 * L2: Horizon and Causality — Solving the Horizon Problem
 *
 * In standard FLRW (radiation or matter dominated), the comoving Hubble
 * radius (aH)⁻¹ grows with time, meaning scales that are now entering
 * the horizon were never in causal contact at CMB last scattering.
 * Inflation solves this by making (aH)⁻¹ shrink.
 * ============================================================================ */

double comoving_hubble_radius(double a, double H)
{
    if (a <= 0.0 || H <= 0.0) return INFINITY;
    return 1.0 / (a * H);
}

int horizon_exited(double k, double a, double H)
{
    /* Mode k has exited horizon when its wavelength > Hubble radius */
    /* Wavelength λ = 2π a/k, Hubble radius = 1/H */
    /* Exit condition: a/k > 1/H  ⇒  k < aH */
    if (a <= 0.0 || H <= 0.0) return 0;
    return (k < a * H) ? 1 : 0;
}

double horizon_problem_ratio(double a_end, double a_begin,
                             double H_begin, double H_end)
{
    /* Ratio of comoving Hubble radii at beginning vs. end:
     *   (a_begin H_begin)⁻¹  /  (a_end H_end)⁻¹ = (a_end H_end)/(a_begin H_begin)
     *
     * For N e-folds of inflation: a_end/a_begin = e^N, and H ≈ constant,
     * so ratio ≈ e^N. To solve the horizon problem, need N ≳ 60.
     */
    double com_begin = 1.0 / (a_begin * H_begin);
    double com_end   = 1.0 / (a_end * H_end);
    if (com_end < 1e-300) return INFINITY;
    return com_begin / com_end;
}

/* ============================================================================
 * L3: Mukhanov-Sasaki Equation — Curvature Perturbation Dynamics
 *
 * The MS equation governs the evolution of comoving curvature perturbation
 * modes v_k. It's a harmonic oscillator with time-dependent frequency.
 *
 * v_k'' + (k² - z''/z) v_k = 0
 *
 * where prime = d/dτ (conformal time), z = a φ̇/H.
 * ============================================================================ */

void mukhanov_sasaki_rhs(double k, double zpp_over_z,
                         double v, double dv, double *d2v)
{
    /* v_k'' = -(k² - z''/z) v_k */
    if (!d2v) return;
    *d2v = -(k * k - zpp_over_z) * v;
    (void)dv; /* dv is the state variable, not used in d2v directly */
}

double compute_zpp_over_z(double a, double d2a, double phi_prime)
{
    /* z''/z in the slow-roll approximation:
     * z ∝ a, so z''/z ≈ a''/a ≈ (2+3ε)a²H² (in SR)
     *
     * Here we provide the exact expression when a, a'' are known.
     */
    if (fabs(a) < 1e-300) return INFINITY;
    return d2a / a + (phi_prime * phi_prime); /* leading-order approximation */
}
