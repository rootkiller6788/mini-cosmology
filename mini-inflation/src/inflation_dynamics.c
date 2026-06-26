/**
 * @file inflation_dynamics.c
 * @brief Full numerical integration of inflaton background dynamics.
 *
 * Evolves the coupled (φ, φ̇, H, a) system through inflation, identifies
 * the end-of-inflation transition, and computes the complete phase history.
 *
 * This enables:
 *   - Exact (non-slow-roll) evolution of the inflaton
 *   - Phase portrait analysis (φ̇ vs φ)
 *   - E-fold tracking through the full inflationary period
 *   - Transition to post-inflationary oscillations
 *
 * Knowledge coverage: L4 (Klein-Gordon + Friedmann), L5 (RK4, phase
 * portrait), L6 (attractor behavior)
 */

#include "inflation.h"
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

/* ============================================================================
 * L4: Full Background ODE System
 *
 * The exact system (no slow-roll approximation):
 *   dφ/dt  = φ̇
 *   dφ̇/dt = -3H φ̇ - V'(φ)
 *   H²     = (½φ̇² + V) / (3M_pl²)   (constraint, not ODE)
 *
 * The constraint is algebraic; we compute H at each step from (φ, φ̇).
 * This is the Hamilton-Jacobi approach: φ is the clock, H(φ) is the solution.
 * ============================================================================ */

/**
 * @brief Compute derivatives for the full inflaton system.
 *
 * @param t          Time (not used, system is autonomous)
 * @param state      State vector: [φ, φ̇]
 * @param derivs     [out] Derivatives: [φ̇, φ̈]
 * @param V_func     Potential function
 * @param dV_func    Potential derivative
 * @param M_pl       Reduced Planck mass
 */
static void inflaton_derivs(double t, const double state[2], double derivs[2],
                            double (*V_func)(double),
                            double (*dV_func)(double),
                            double M_pl)
{
    (void)t; /* autonomous system */
    double phi     = state[0];
    double phi_dot = state[1];

    /* Hubble from Friedmann I */
    double rho = 0.5 * phi_dot * phi_dot + V_func(phi);
    double H   = (rho > 0.0) ? sqrt(rho / (3.0 * M_pl * M_pl)) : 0.0;

    derivs[0] = phi_dot;
    derivs[1] = -3.0 * H * phi_dot - dV_func(phi);
}

/**
 * @brief Evolve inflaton background from initial φ to end of inflation.
 *
 * Uses adaptive timestepping: dt is adjusted so that dφ per step < φ_step_max.
 *
 * @param phi_start     Initial field value
 * @param phi_dot_start Initial field velocity (use slow-roll estimate)
 * @param V_func        Potential V(φ)
 * @param dV_func       Potential derivative V'(φ)
 * @param M_pl          Reduced Planck mass
 * @param dt_init       Initial timestep
 * @param phi_step_max  Maximum Δφ per step
 * @param max_steps     Maximum number of steps
 * @param history       [out] Array of InflationState records (or NULL)
 * @param history_size  Size of history array
 * @param n_steps_out   [out] Actual number of steps taken
 * @return              Final InflationState at end of inflation
 *
 * The integration halts when ε ≥ 1 (end of inflation) or max_steps reached.
 */
InflationState integrate_inflation_to_end(
    double phi_start, double phi_dot_start,
    double (*V_func)(double), double (*dV_func)(double),
    double M_pl, double dt_init, double phi_step_max,
    int max_steps,
    InflationState *history, int history_size, int *n_steps_out)
{
    InflationState final_state;
    memset(&final_state, 0, sizeof(InflationState));

    if (!V_func || !dV_func || max_steps <= 0) {
        if (n_steps_out) *n_steps_out = 0;
        return final_state;
    }

    double phi     = phi_start;
    double phi_dot = phi_dot_start;
    double a       = 1.0;
    double N       = 0.0;
    double t       = 0.0;
    double dt      = dt_init;

    int n_steps = 0;
    int ended   = 0;

    for (int step = 0; step < max_steps; step++) {
        /* Current state */
        double V_val  = V_func(phi);
        double rho    = 0.5 * phi_dot * phi_dot + V_val;
        double H      = sqrt(rho / (3.0 * M_pl * M_pl));
        double eps    = slow_roll_epsilon(V_val, dV_func(phi), M_pl);

        /* Record history */
        if (history && step < history_size) {
            history[step].phi     = phi;
            history[step].phi_dot = phi_dot;
            history[step].H       = H;
            history[step].a       = a;
            history[step].epsilon = eps;
            history[step].V       = V_val;
            history[step].rho     = rho;
            history[step].p       = 0.5 * phi_dot * phi_dot - V_val;
            history[step].N       = N;
            history[step].ended   = 0;
        }

        /* Check end condition */
        if (eps >= 1.0 && N > 1.0) {
            ended = 1;
            break;
        }

        /* Adaptive timestep: ensure Δφ < phi_step_max */
        double vel_mag = fabs(phi_dot);
        if (vel_mag > 1e-15) {
            dt = phi_step_max / vel_mag;
            if (dt > dt_init) dt = dt_init; /* don't go above initial dt */
        }

        /* RK4 step */
        double state[2] = {phi, phi_dot};
        double k1[2], k2[2], k3[2], k4[2], tmp[2];

        /* k1 */
        inflaton_derivs(t, state, k1, V_func, dV_func, M_pl);
        /* k2 */
        tmp[0] = state[0] + 0.5*dt*k1[0];
        tmp[1] = state[1] + 0.5*dt*k1[1];
        inflaton_derivs(t + 0.5*dt, tmp, k2, V_func, dV_func, M_pl);
        /* k3 */
        tmp[0] = state[0] + 0.5*dt*k2[0];
        tmp[1] = state[1] + 0.5*dt*k2[1];
        inflaton_derivs(t + 0.5*dt, tmp, k3, V_func, dV_func, M_pl);
        /* k4 */
        tmp[0] = state[0] + dt*k3[0];
        tmp[1] = state[1] + dt*k3[1];
        inflaton_derivs(t + dt, tmp, k4, V_func, dV_func, M_pl);

        /* Update */
        phi     += (dt/6.0) * (k1[0] + 2.0*k2[0] + 2.0*k3[0] + k4[0]);
        phi_dot += (dt/6.0) * (k1[1] + 2.0*k2[1] + 2.0*k3[1] + k4[1]);

        /* Scale factor evolution: da/dt = a H */
        a *= exp(H * dt);
        N += H * dt;
        t += dt;

        n_steps++;
    }

    /* Fill final state */
    {
        double V_val  = V_func(phi);
        double rho    = 0.5 * phi_dot * phi_dot + V_val;
        double H      = sqrt(rho / (3.0 * M_pl * M_pl));
        final_state.phi     = phi;
        final_state.phi_dot = phi_dot;
        final_state.H       = H;
        final_state.epsilon = slow_roll_epsilon(V_val, dV_func(phi), M_pl);
        final_state.V       = V_val;
        final_state.rho     = rho;
        final_state.p       = 0.5 * phi_dot * phi_dot - V_val;
        final_state.a       = a;
        final_state.N       = N;
        final_state.N_end   = N;
        final_state.ended   = ended;
    }

    if (n_steps_out) *n_steps_out = n_steps;
    return final_state;
}

/* ============================================================================
 * L5: Phase Portrait Analysis
 *
 * The inflaton phase space (φ, φ̇) reveals the attractor nature of
 * slow-roll inflation: a wide range of initial conditions converge
 * to the slow-roll trajectory φ̇ ≈ -V'/3H.
 * ============================================================================ */

/**
 * @brief Compute the slow-roll attractor velocity at φ.
 *
 * @f[
 *   \dot{\phi}_{\rm SR} = -\frac{V'(\phi)}{3H_{\rm SR}(\phi)},
 *   \quad H_{\rm SR}^2 = \frac{V(\phi)}{3M_{pl}^2}
 * @f]
 *
 * @param phi      Field value
 * @param V_func   Potential V(φ)
 * @param dV_func  Derivative V'(φ)
 * @param M_pl     Reduced Planck mass
 * @return         φ̇_SR (slow-roll attractor velocity)
 */
double slow_roll_attractor_velocity(double phi,
                                    double (*V_func)(double),
                                    double (*dV_func)(double),
                                    double M_pl)
{
    double V_val  = V_func(phi);
    double dV_val = dV_func(phi);
    if (V_val <= 0.0) return 0.0;
    double H_sr = sqrt(V_val / (3.0 * M_pl * M_pl));
    return -dV_val / (3.0 * H_sr);
}

/**
 * @brief Kinetic dominance velocity (fast-roll limit).
 *
 * For φ̇ ≫ V'/3H: the KG equation reduces to φ̈ ≈ -3H φ̇,
 * giving φ̇ ∝ a^{-3} ∝ e^{-3N}. This is the kinetic regime.
 *
 * @param phi_dot0    Initial velocity
 * @param N           E-folds elapsed
 * @return            φ̇ after N e-folds in kinetic regime
 */
double kinetic_decay_velocity(double phi_dot0, double N)
{
    return phi_dot0 * exp(-3.0 * N);
}

/**
 * @brief Check if the system is on the slow-roll attractor.
 *
 * Returns the fractional deviation from the attractor:
 * δ = |φ̇ - φ̇_SR| / max(|φ̇_SR|, H²)
 *
 * @param phi       Field value
 * @param phi_dot   Actual velocity
 * @param V_func    Potential
 * @param dV_func   Potential derivative
 * @param M_pl      Reduced Planck mass
 * @return          δ, the attractor deviation. δ ≪ 1 means on-attractor.
 */
double attractor_deviation(double phi, double phi_dot,
                           double (*V_func)(double),
                           double (*dV_func)(double),
                           double M_pl)
{
    double phi_dot_sr = slow_roll_attractor_velocity(phi, V_func, dV_func, M_pl);
    double V_val = V_func(phi);
    double H_sq = V_val / (3.0 * M_pl * M_pl);
    double scale = fabs(phi_dot_sr);
    if (scale < H_sq) scale = H_sq;
    if (scale < 1e-300) return 0.0;
    return fabs(phi_dot - phi_dot_sr) / scale;
}

/**
 * @brief Number of e-folds to reach the attractor from kinetic initial conditions.
 *
 * Starting from φ̇ ≫ φ̇_SR, the attractor is approached exponentially:
 * φ̇ / φ̇_SR ≈ 1 + Δ₀ e^{-3N}. So N_att ≈ ln(Δ₀)/3.
 *
 * @param phi_dot0       Initial velocity
 * @param phi_dot_sr     Attractor velocity at φ
 * @param tolerance      Convergence tolerance
 * @return               N to reach attractor
 */
double e_folds_to_attractor(double phi_dot0, double phi_dot_sr, double tolerance)
{
    if (fabs(phi_dot_sr) < 1e-300) return 0.0;
    double delta0 = fabs(phi_dot0 - phi_dot_sr) / fabs(phi_dot_sr);
    if (delta0 < tolerance) return 0.0;
    return log(delta0 / tolerance) / 3.0;
}

/* ============================================================================
 * L6: Post-Inflationary Oscillations
 *
 * After inflation (ε > 1), the inflaton oscillates around the minimum.
 * For V ∝ φ^n, the EOS averaged over oscillations is w ≈ (n-2)/(n+2).
 *   - n=2 (quadratic): w ≈ 0 (matter-like)
 *   - n=4 (quartic):  w ≈ 1/3 (radiation-like)
 * ============================================================================ */

/**
 * @brief Average equation of state during post-inflationary oscillations.
 *
 * @f[
 *   \langle w \rangle = \frac{\langle p \rangle}{\langle \rho \rangle}
 *                     = \frac{n-2}{n+2}
 * @f]
 *
 * where V ∝ |φ|^n near the minimum.
 *
 * @param n     Power-law exponent of potential near minimum
 * @return      ⟨w⟩ for the oscillating phase
 */
double oscillation_average_eos(double n)
{
    if (n <= 0.0) return -1.0;
    return (n - 2.0) / (n + 2.0);
}

/**
 * @brief Energy density decay during oscillatory phase.
 *
 * For V ∝ φ^n, ρ ∝ a^{-6n/(n+2)} during oscillations.
 * Equivalently: ρ(N) = ρ_end × exp(-6n/(n+2) × N).
 *
 * @param rho_end   Energy density at end of inflation
 * @param N         E-folds since end of inflation
 * @param n         Potential power-law index
 * @return          ρ after N e-folds
 */
double oscillation_energy_density(double rho_end, double N, double n)
{
    double gamma = 6.0 * n / (n + 2.0); /* radiation: n=4 → γ=4, matter: n=2 → γ=3 */
    return rho_end * exp(-gamma * N);
}

/* ============================================================================
 * L5: Hamilton-Jacobi Formalism
 *
 * Instead of solving for φ(t), solve for H(φ). The Hamilton-Jacobi
 * equation relates H(φ) to V(φ) without explicit time dependence:
 *
 *   [H'(φ)]² - (3/2M_pl²) H²(φ) = -(1/2M_pl⁴) V(φ)
 *
 * This is exact and useful for generating inflationary solutions.
 * ============================================================================ */

/**
 * @brief Compute V(φ) from H(φ) using the Hamilton-Jacobi equation.
 *
 * @f[
 *   V(\phi) = 3M_{pl}^2 H^2(\phi) - 2M_{pl}^4 [H'(\phi)]^2
 * @f]
 *
 * @param H       Hubble parameter at φ
 * @param dH_dphi dH/dφ
 * @param M_pl    Reduced Planck mass
 * @return        V(φ)
 */
double potential_from_hubble(double H, double dH_dphi, double M_pl)
{
    double M_pl2 = M_pl * M_pl;
    return 3.0 * M_pl2 * H * H - 2.0 * M_pl2 * M_pl2 * dH_dphi * dH_dphi;
}

/**
 * @brief Compute dV/dφ from H(φ) using HJ formalism.
 *
 * @f[
 *   V'(\phi) = 6M_{pl}^2 H H' - 4M_{pl}^4 H' H''
 * @f]
 *
 * @param H         H(φ)
 * @param dH_dphi   H'(φ)
 * @param d2H_dphi2 H''(φ)
 * @param M_pl      Reduced Planck mass
 * @return          V'(φ)
 */
double potential_derivative_from_hubble(double H, double dH_dphi,
                                        double d2H_dphi2, double M_pl)
{
    double M_pl2 = M_pl * M_pl;
    double M_pl4 = M_pl2 * M_pl2;
    return 6.0 * M_pl2 * H * dH_dphi - 4.0 * M_pl4 * dH_dphi * d2H_dphi2;
}

/**
 * @brief E-folds directly from H(φ):
 * @f[
 *   N(\phi) = \frac{1}{M_{pl}^2} \int_{\phi_{end}}^{\phi}
 *             \frac{H}{H'} d\phi'
 * @f]
 *
 * @param phi         Field value
 * @param phi_end     Field at end of inflation
 * @param H_func      H(φ) function
 * @param dH_func     H'(φ) function
 * @param M_pl        Reduced Planck mass
 * @param n_steps     Integration steps
 * @return            N(φ)
 */
double e_folds_from_hubble(double phi, double phi_end,
                           double (*H_func)(double),
                           double (*dH_func)(double),
                           double M_pl, int n_steps)
{
    if (!H_func || !dH_func) return 0.0;
    if (n_steps < 4) n_steps = 4;
    if (n_steps % 2 != 0) n_steps += 1;

    double M_pl2_inv = 1.0 / (M_pl * M_pl);
    double dphi = (phi - phi_end) / (double)n_steps;

    /* Integrand: H/H' */
    double integrand(double x) {
        double h  = H_func(x);
        double dh = dH_func(x);
        if (fabs(dh) < 1e-300) return 0.0;
        return h / dh;
    }

    double sum = integrand(phi_end) + integrand(phi);
    for (int i = 1; i < n_steps; i++) {
        double phi_i = phi_end + i * dphi;
        double w = (i % 2 == 0) ? 2.0 : 4.0;
        sum += w * integrand(phi_i);
    }

    return M_pl2_inv * (dphi / 3.0) * sum;
}

/* ============================================================================
 * L6: de Sitter Limit and Pure de Sitter
 *
 * In the limit ε → 0, inflation approaches pure de Sitter space:
 * a(t) = e^{Ht}, H = constant, V = 3M_pl² H².
 *
 * All observable predictions approach scale invariance: n_s → 1, r → 0.
 * ============================================================================ */

/**
 * @brief Pure de Sitter scale factor evolution.
 *
 * a(t) = a₀ exp(H₀ t), H₀ = constant.
 *
 * @param a0     Initial scale factor
 * @param H0     Constant Hubble parameter
 * @param t      Time
 * @return       a(t)
 */
double de_sitter_scale_factor(double a0, double H0, double t)
{
    return a0 * exp(H0 * t);
}

/**
 * @brief Check how close a model is to de Sitter.
 *
 * Returns log₁₀(1/ε) — "de Sitter-ness" parameter.
 * Large value means very close to de Sitter.
 *
 * @param epsilon    Slow-roll ε
 * @return           log₁₀(1/ε)
 */
double de_sitter_ness(double epsilon)
{
    if (epsilon < 1e-300) return INFINITY;
    return log10(1.0 / epsilon);
}
