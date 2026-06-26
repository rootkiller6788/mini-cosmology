/**
 * @file inflation_reheating.c
 * @brief Reheating and preheating physics after inflation.
 *
 * After inflation ends, the inflaton energy must be transferred to
 * Standard Model degrees of freedom. This occurs through:
 *   1. Perturbative reheating: inflaton decays via Yukawa/gauge couplings
 *   2. Preheating: non-perturbative particle production via parametric resonance
 *   3. Thermalization: the resulting plasma reaches thermal equilibrium
 *
 * Knowledge coverage: L2 (Reheating concept), L5 (Parametric resonance),
 * L7 (Application: reheating-CMB connection), L8 (Preheating, Mathieu equation)
 */

#include "inflation_observables.h"
#include <math.h>
#include <stdio.h>

/* ============================================================================
 * L2: Perturbative Reheating
 *
 * The standard picture: inflaton φ decays to radiation with width Γ_φ.
 * Reheating completes when H(T_RH) = Γ_φ.
 * ============================================================================ */

/**
 * @brief Inflaton decay width to fermions via Yukawa coupling.
 *
 * @f[
 *   \Gamma(\phi \to \bar{\psi}\psi) = \frac{y^2 m_\phi}{8\pi}
 * @f]
 *
 * @param y            Yukawa coupling
 * @param m_phi        Inflaton mass (GeV)
 * @return             Γ_φ (GeV)
 *
 * Reference: Kolb & Turner, "The Early Universe" (1990)
 */
double decay_width_to_fermions(double y, double m_phi)
{
    return y * y * m_phi / (8.0 * M_PI);
}

/**
 * @brief Inflaton decay width to bosons via trilinear coupling.
 *
 * @f[
 *   \Gamma(\phi \to \chi\chi) = \frac{\mu^2}{8\pi m_\phi}
 * @f]
 *
 * @param mu           Trilinear coupling μ (mass dimension 1)
 * @param m_phi        Inflaton mass
 * @return             Γ_φ
 */
double decay_width_to_bosons(double mu, double m_phi)
{
    if (m_phi < 1e-300) return 0.0;
    return mu * mu / (8.0 * M_PI * m_phi);
}

/**
 * @brief Decay width to gauge bosons (gravitational axion-like).
 *
 * @f[
 *   \Gamma(\phi \to AA) = \frac{g^2 m_\phi^3}{64\pi M^2}
 * @f]
 *
 * @param g        Effective coupling
 * @param m_phi    Inflaton mass
 * @param M        Suppression scale (e.g., M_pl for gravitational)
 * @return         Γ_φ
 */
double decay_width_to_gauge_bosons(double g, double m_phi, double M)
{
    if (M < 1e-300) return 0.0;
    return g * g * m_phi * m_phi * m_phi / (64.0 * M_PI * M * M);
}

/**
 * @brief Total inflaton decay width (sum over channels).
 *
 * @param widths     Array of partial widths
 * @param n_channels Number of channels
 * @return           Γ_total
 */
double total_decay_width(const double *widths, int n_channels)
{
    double total = 0.0;
    for (int i = 0; i < n_channels; i++) {
        total += widths[i];
    }
    return total;
}

/* ============================================================================
 * L2: Reheating Temperature from Observables
 *
 * The reheating temperature affects the mapping between N_* (e-folds at
 * CMB pivot) and inflationary parameters. This connection enables
 * constraints on reheating from CMB data.
 * ============================================================================ */

/**
 * @brief Reheating temperature from Γ_φ using the exact expression.
 *
 * @f[
 *   T_{\rm RH} = \left(\frac{90}{\pi^2 g_*}\right)^{1/4}
 *                \sqrt{\Gamma_\phi M_{pl}}
 * @f]
 *
 * @param Gamma_phi  Inflaton total decay width (GeV)
 * @param g_star     Effective relativistic degrees of freedom
 * @param M_pl       Reduced Planck mass (GeV)
 * @return           T_RH (GeV)
 */
double reheating_temperature_exact(double Gamma_phi, double g_star, double M_pl)
{
    if (Gamma_phi <= 0.0 || g_star <= 0.0) return 0.0;
    double prefactor = pow(90.0 / (M_PI * M_PI * g_star), 0.25);
    return prefactor * sqrt(Gamma_phi * M_pl);
}

/**
 * @brief Reheating temperature from energy density at reheating.
 *
 * T_RH = (30 ρ_reh / (π² g_*))^{1/4}
 *
 * @param rho_reh   Energy density at reheating (GeV⁴)
 * @param g_star    Relativistic degrees of freedom
 * @return          T_RH (GeV)
 */
double reheating_temperature_from_rho(double rho_reh, double g_star)
{
    if (rho_reh <= 0.0 || g_star <= 0.0) return 0.0;
    return pow(30.0 * rho_reh / (M_PI * M_PI * g_star), 0.25);
}

/**
 * @brief Map from N_reh and w_reh to T_RH.
 *
 * Given N_reh e-folds of reheating with EOS w̄, compute T_RH.
 *
 * @param N_reh      E-folds of reheating
 * @param w_bar_reh  Average EOS during reheating
 * @param rho_end    Energy density at end of inflation (GeV⁴)
 * @param g_star     Relativistic d.o.f. at T_RH
 * @return           T_RH (GeV)
 */
double reheating_temperature_from_efolds(double N_reh, double w_bar_reh,
                                         double rho_end, double g_star)
{
    /* ρ_reh = ρ_end × exp(-3(1+w̄)N_reh)
     * T_RH = (30ρ_reh/(π²g_*))^{1/4} */
    double rho_reh = rho_end * exp(-3.0 * (1.0 + w_bar_reh) * N_reh);
    return reheating_temperature_from_rho(rho_reh, g_star);
}

/* ============================================================================
 * L5+L8: Preheating — Parametric Resonance
 *
 * In many models, the early stage of reheating proceeds via non-perturbative
 * particle production through parametric resonance (preheating).
 *
 * The fluctuations χ_k of a daughter field coupled to the inflaton satisfy
 * the Mathieu equation:
 *
 *   χ_k'' + [A_k - 2q cos(2z)] χ_k = 0
 *
 * where z = m_φ t, A_k = k²/m_φ² + 2q, q = g²Φ²/(4m_φ²).
 *
 * Reference: Kofman, Linde & Starobinsky, PRD 56, 3258 (1997)
 * ============================================================================ */

/**
 * @brief Mathieu equation resonance parameter q.
 *
 * @f[
 *   q = \frac{g^2 \Phi^2}{4 m_\phi^2}
 * @f]
 *
 * where g is the coupling between inflaton and daughter field,
 * Φ is the inflaton oscillation amplitude, and m_φ is the inflaton mass.
 *
 * @param g        Coupling constant
 * @param Phi      Oscillation amplitude
 * @param m_phi    Inflaton mass
 * @return         q parameter
 */
double mathieu_q_parameter(double g, double Phi, double m_phi)
{
    if (m_phi < 1e-300) return 0.0;
    return g * g * Phi * Phi / (4.0 * m_phi * m_phi);
}

/**
 * @brief Mathieu equation resonance parameter A_k.
 *
 * @f[
 *   A_k = \frac{k^2}{m_\phi^2} + 2q
 * @f]
 *
 * @param k        Comoving wavenumber
 * @param m_phi    Inflaton mass
 * @param q        q parameter
 * @return         A_k
 */
double mathieu_A_parameter(double k, double m_phi, double q)
{
    if (m_phi < 1e-300) return 0.0;
    return k * k / (m_phi * m_phi) + 2.0 * q;
}

/**
 * @brief Check if a mode is in the first resonance band of Mathieu equation.
 *
 * The first (strongest) instability band for q ≪ 1 is approximately:
 * A ∈ [1 - q, 1 + q]. In this band, χ_k grows as e^{μ_k z}.
 *
 * @param A    Mathieu A parameter
 * @param q    Mathieu q parameter
 * @return     1 if in resonance band, 0 otherwise
 */
int in_resonance_band(double A, double q)
{
    /* First resonance band: |A - 1| < q (for small q) */
    return (fabs(A - 1.0) < q) ? 1 : 0;
}

/**
 * @brief Floquet exponent (growth rate) in the first resonance band.
 *
 * For small q, the maximum growth rate is μ_max ≈ q/2.
 * The full expression for the first band: μ ≈ sqrt(q² - (A-1)²) / 2.
 *
 * @param A    Mathieu A parameter
 * @param q    Mathieu q parameter
 * @return     Floquet exponent μ
 */
double floquet_exponent(double A, double q)
{
    if (!in_resonance_band(A, q)) return 0.0;
    double diff = q * q - (A - 1.0) * (A - 1.0);
    if (diff <= 0.0) return 0.0;
    return 0.5 * sqrt(diff);
}

/**
 * @brief Effective inflaton mass at the minimum (curvature of potential).
 *
 * m_eff² = V''(φ_min). For a symmetric minimum at φ=0.
 *
 * @param d2V_at_min   V''(0)
 * @return             m_eff
 */
double effective_inflaton_mass(double d2V_at_min)
{
    if (d2V_at_min < 0.0) return 0.0; /* tachyonic — not a stable minimum */
    return sqrt(d2V_at_min);
}

/**
 * @brief Number of oscillations for substantial preheating.
 *
 * For q > 1 (broad resonance), particle production is efficient after
 * N_osc ∼ ln(1/χ_0) / μ_eff oscillations.
 *
 * @param q          Mathieu q parameter
 * @param mu_eff     Effective Floquet exponent
 * @param chi_init   Initial fluctuation amplitude
 * @param chi_final  Target amplitude
 * @return           N_osc
 */
double preheating_oscillation_count(double q, double mu_eff,
                                    double chi_init, double chi_final)
{
    (void)q;
    if (mu_eff < 1e-300 || chi_init <= 0.0 || chi_final <= chi_init) return 0.0;
    return log(chi_final / chi_init) / mu_eff;
}

/* ============================================================================
 * L8: Thermalization
 *
 * After preheating/perturbative decay, the decay products must thermalize
 * to form a radiation-dominated plasma. The thermalization rate involves
 * 2→2 and 2→3 scattering processes.
 * ============================================================================ */

/**
 * @brief Thermalization rate via 2→2 gauge scattering.
 *
 * @f[
 *   \Gamma_{\rm th} \sim \alpha^2 T
 * @f]
 *
 * @param alpha     Gauge coupling strength (α = g²/4π)
 * @param T         Temperature
 * @return          Γ_th (same units as T)
 */
double thermalization_rate(double alpha, double T)
{
    return alpha * alpha * T;
}

/**
 * @brief Check if thermalization has occurred.
 *
 * Returns 1 if the thermalization rate exceeds the Hubble rate,
 * i.e., Γ_th > H ≈ T²/M_pl.
 *
 * @param alpha     Gauge coupling
 * @param T         Temperature
 * @param M_pl      Reduced Planck mass
 * @return          1 if thermalized, 0 otherwise
 */
int is_thermalized(double alpha, double T, double M_pl)
{
    double H = T * T / M_pl;  /* approximate during radiation domination */
    double Gamma_th = thermalization_rate(alpha, T);
    return (Gamma_th > H) ? 1 : 0;
}

/**
 * @brief Minimum temperature for thermalization.
 *
 * Solves Γ_th(T) = H(T) ⇒ α² T ≈ T²/M_pl ⇒ T_min ≈ α² M_pl.
 *
 * @param alpha     Gauge coupling
 * @param M_pl      Reduced Planck mass
 * @return          T_min
 */
double thermalization_min_temperature(double alpha, double M_pl)
{
    return alpha * alpha * M_pl;
}

/* ============================================================================
 * L7: Reheating-CMB Connection
 *
 * The reheating phase affects the CMB through its impact on N_*.
 * This allows CMB data to constrain the reheating temperature and EOS.
 * ============================================================================ */

/**
 * @brief Compute N_* including full reheating history.
 *
 * Full expression from Liddle & Leach (2003), incorporating all
 * post-inflationary physics.
 *
 * @param V_star       Potential at horizon crossing (GeV⁴)
 * @param epsilon_star ε at horizon crossing
 * @param rho_end      Energy density at end of inflation (GeV⁴)
 * @param G_phi        Inflaton decay width (GeV)
 * @param g_star_reh   g_* at reheating
 * @param w_bar_reh    Average EOS during reheating
 * @param M_pl         Reduced Planck mass (GeV)
 * @return             N_*
 */
double compute_N_star_full(double V_star, double epsilon_star,
                           double rho_end, double G_phi,
                           double g_star_reh, double w_bar_reh,
                           double M_pl)
{
    /* r = 16 ε */
    double r = 16.0 * epsilon_star;

    /* Energy scale of inflation */
    double rho_star14 = pow(V_star, 0.25);

    /* Reheating temperature */
    double T_RH = reheating_temperature_exact(G_phi, g_star_reh, M_pl);
    double rho_reh = M_PI * M_PI * g_star_reh * T_RH * T_RH * T_RH * T_RH / 30.0;

    /* Reheating e-folds */
    double N_reh = reheating_efolds(rho_end, rho_reh, w_bar_reh);

    /* Full expression */
    return pivot_efolds_with_reheating(r, rho_star14, g_star_reh, w_bar_reh, N_reh);
}

/**
 * @brief Constraint on N_reh from measured n_s.
 *
 * If we measure n_s and know the potential, we can infer N_*,
 * which then constrains N_reh and hence the reheating temperature.
 *
 * @param ns_measured      Measured n_s (e.g., 0.9649)
 * @param ns_predicted_N   Function giving n_s(N) for the potential
 * @param N_guess          Initial guess for N
 * @param tol              Tolerance
 * @param max_iter         Max iterations
 * @return                 N_* inferred from n_s
 */
double infer_N_star_from_ns(double ns_measured,
                            double (*ns_predicted_N)(double N),
                            double N_guess, double tol, int max_iter)
{
    if (!ns_predicted_N) return N_guess;

    double N = N_guess;
    for (int i = 0; i < max_iter; i++) {
        double ns_pred = ns_predicted_N(N);
        double f = ns_pred - ns_measured;
        if (fabs(f) < tol) break;

        /* Newton step using finite difference */
        double h = 0.1;
        double ns_pred_h = ns_predicted_N(N + h);
        double df = (ns_pred_h - ns_pred) / h;
        if (fabs(df) < 1e-15) break;

        N -= f / df;
        if (N < 1.0) N = 1.0;
    }
    return N;
}
