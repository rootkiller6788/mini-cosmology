/**
 * @file bbn_freezeout.c
 * @brief Weak interaction freeze-out and deuterium bottleneck physics
 *
 * This module covers the two critical "freeze-out" processes in BBN:
 *
 * 1. Weak interaction freeze-out (T ~ 0.7 MeV, t ~ 1 s):
 *    The n <-> p interconversion rates fall below the Hubble rate.
 *    The n/p ratio is "frozen" at exp(-Delta_m/T_f) ~ 0.16.
 *
 * 2. Deuterium bottleneck (T ~ 0.07 MeV, t ~ 300 s):
 *    Photodisintegration prevents deuterium accumulation until the
 *    photon-to-baryon ratio drops enough that D survival probability
 *    exceeds D destruction probability.
 *
 * Course Mapping:
 *   MIT 8.942 — Freeze-out and bottleneck mechanics
 *   Cambridge Part III — Non-equilibrium thermodynamics in BBN
 *   Princeton PHY 535 — n/p ratio as key BBN parameter
 *
 * Reference:
 *   Bernstein, Brown & Feinberg (1989) Rev. Mod. Phys. 61, 25
 *   Mukhanov (2005) "Physical Foundations of Cosmology", Ch. 4
 */

#include "bbn_constants.h"
#include "bbn_thermodynamics.h"
#include "bbn_reactions.h"
#include "bbn_abundances.h"
#include <math.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ===================================================================
 * L2 L4: Neutron fraction evolution equation
 *
 * The evolution of the neutron fraction X_n = n_n / (n_n + n_p) is:
 *
 *   dX_n/dt = Gamma_pn (1 - X_n) - Gamma_np X_n
 *
 * In equilibrium: dX_n/dt = 0 => X_n_eq = Gamma_pn / (Gamma_np + Gamma_pn)
 *                                       = 1 / (1 + Gamma_np/Gamma_pn)
 *                                       = 1 / (1 + exp(Delta_m/T))
 *
 * The freeze-out occurs when the equilibration rate becomes slower
 * than the Hubble expansion rate.
 * =================================================================== */

/**
 * Compute the equilibrium neutron fraction at temperature T.
 *
 * X_n^eq(T) = 1 / (1 + exp(Delta_m / T))
 *
 * At T >> Delta_m (1.293 MeV), X_n^eq -> 1/2 (equal n and p).
 * At T << Delta_m, X_n^eq -> exp(-Delta_m/T) -> 0.
 *
 * @param T_MeV  Temperature [MeV]
 * @return       Equilibrium neutron fraction [0, 1]
 *
 * Complexity: O(1)
 */
double bbn_equilibrium_neutron_fraction(double T_MeV) {
    if (T_MeV <= 0.0) return 0.0;
    double arg = BBN_DELTA_M_MEV / T_MeV;
    if (arg > 700.0) return 0.0;
    return 1.0 / (1.0 + exp(arg));
}

/**
 * Compute the relaxation timescale for n <-> p equilibration.
 *
 * tau_relax = 1 / (Gamma_np + Gamma_pn)
 *
 * When tau_relax << t_Hubble = 1/H, n/p maintains equilibrium.
 * When tau_relax >> t_Hubble, n/p is frozen.
 *
 * @param T_MeV   Temperature [MeV]
 * @param N_eff   Effective number of neutrino species
 * @return        Relaxation timescale [s]
 *
 * Complexity: O(1)
 */
double bbn_weak_relaxation_timescale(double T_MeV, double N_eff) {
    double Gamma_np = bbn_weak_np_rate(T_MeV, N_eff);
    double Gamma_pn = bbn_weak_pn_rate(T_MeV, N_eff);
    double Gamma_tot = Gamma_np + Gamma_pn;
    if (Gamma_tot <= 0.0) return 1e100;
    return 1.0 / Gamma_tot;
}

/**
 * Perform a detailed freeze-out calculation by integrating the
 * neutron fraction evolution equation through the freeze-out region.
 *
 * dX_n/dT = -(1/(H T)) * [Gamma_pn (1 - X_n) - Gamma_np X_n]
 *
 * This provides a more accurate n/p ratio than the simple
 * instantaneous freeze-out approximation.
 *
 * @param T_start  Start temperature [MeV] (must be > T_freeze, e.g., 2.0)
 * @param T_end    End temperature [MeV] (must be < T_freeze, e.g., 0.1)
 * @param N_eff    Effective neutrino species
 * @param n_steps  Number of integration steps
 * @return         n/p ratio at T_end
 *
 * Complexity: O(n_steps) — numerical ODE integration
 */
double bbn_integrate_neutron_fraction(double T_start, double T_end,
                                       double N_eff, int n_steps) {
    if (T_start <= T_end || n_steps <= 0) return 0.0;

    double X_n = bbn_equilibrium_neutron_fraction(T_start);
    double dT = (T_end - T_start) / n_steps;

    for (int i = 0; i < n_steps; i++) {
        double T = T_start + i * dT;
        if (T <= 0.0) break;

        double H = bbn_hubble_rate_radiation(T);
        if (H <= 0.0) break;

        double Gamma_np = bbn_weak_np_rate(T, N_eff);
        double Gamma_pn = bbn_weak_pn_rate(T, N_eff);

        /* dX_n/dT = -(1/(H T)) * [Gamma_pn (1-X_n) - Gamma_np X_n] */
        double dX_dT = -(1.0 / (H * T)) * (Gamma_pn * (1.0 - X_n) - Gamma_np * X_n);
        X_n += dT * dX_dT;

        /* Clip to physical range */
        if (X_n < 0.0) X_n = 0.0;
        if (X_n > 1.0) X_n = 1.0;
    }

    /* Convert neutron fraction to n/p ratio */
    if (X_n >= 1.0) return 1e100;
    return X_n / (1.0 - X_n);
}

/* ===================================================================
 * L2 L4: Deuterium bottleneck physics
 *
 * The deuterium bottleneck is the key rate-limiting step in BBN.
 * Deuterium is continuously produced by p + n -> d + gamma, but
 * it is also destroyed by energetic photons:
 *   gamma + d -> p + n
 *
 * At high T, photodisintegration is very efficient because:
 *   n_gamma(E > B_d) / n_b >> 1
 *
 * where B_d = 2.225 MeV is the deuteron binding energy.
 * The number of photons with E > B_d per baryon is:
 *   n_gamma(E > B_d) / n_b ~ (1/eta) * exp(-B_d/T)
 *
 * Bottleneck opens when this ratio becomes ~1, i.e.:
 *   T_bottleneck ~ B_d / ln(1/eta)
 *                ~ 0.066 MeV * (1 / (1 + 0.047 * ln(eta10/6.1)))
 * =================================================================== */

/**
 * Compute the fraction of photons with energy above threshold E_th
 * in a blackbody distribution at temperature T.
 *
 * For a Planck spectrum: n_gamma(E > E_th) / n_gamma =
 *   integral_{E_th}^{inf} E^2 dE / (exp(E/T) - 1)
 *   / integral_0^{inf} E^2 dE / (exp(E/T) - 1)
 *
 * For E_th >> T (Wien tail approximation):
 *   f_gamma ~ (1/(2*zeta(3))) * (E_th/T)^2 * exp(-E_th/T)
 *
 * @param T_MeV      Temperature [MeV]
 * @param E_th_MeV   Energy threshold [MeV]
 * @return           Fraction of photons with E > E_th
 *
 * Complexity: O(1) — analytic approximation
 */
double bbn_photon_tail_fraction(double T_MeV, double E_th_MeV) {
    if (T_MeV <= 0.0 || E_th_MeV <= 0.0) return 0.0;

    double x = E_th_MeV / T_MeV;

    /* For very small threshold, most photons qualify */
    if (x < 1.0) {
        return 0.5;
    }

    /* Wien tail approximation for x >> 1:
     * f = (1 / (2*zeta(3))) * x^2 * exp(-x)
     * 2*zeta(3) ~ 2.404114
     */
    double zeta3 = 1.2020569;
    double prefactor = 1.0 / (2.0 * zeta3);
    double f = prefactor * x * x * exp(-x);

    /* Add first correction term for accuracy */
    f *= (1.0 + 2.0/x + 2.0/(x*x));

    if (f > 1.0) f = 1.0;
    if (f < 0.0) f = 0.0;

    return f;
}

/**
 * Compute the deuterium bottleneck temperature.
 *
 * The bottleneck opens when the photodisintegration rate equals
 * the deuterium production rate:
 *
 *   n_p n_n <sigma v>_pn->d = n_d n_gamma(E>B_d) <sigma v>_photo
 *
 * Using the Saha equation approximation, the bottleneck temperature is:
 *   T_bn ~ B_d / ln( (4zeta(3)/sqrt(pi)) * eta^{-1} * (B_d/T)^{3/2} )
 *
 * The canonical result is T_bn ~ 0.07 MeV (corresponding to t ~ 300 s).
 *
 * @param eta10    Baryon-to-photon ratio x 10^10
 * @return         Bottleneck temperature [MeV]
 *
 * Complexity: O(1) — analytic formula
 */
double bbn_deuterium_bottleneck_temperature(double eta10) {
    double B_d = BBN_DEUTERON_BE_MEV;
    double eta = eta10 * 1e-10;

    /* The Saha equation for n + p <-> d + gamma at equilibrium:
     * n_d / (n_n n_p) = 3/4 * (2 pi / (m_N T))^{3/2} * exp(B_d/T)
     *
     * where m_N is the nucleon mass.
     *
     * Setting n_d ~ n_n (half of neutrons in deuterium) and
     * n_p ~ n_b, n_n ~ n_b * (n/p):
     *
     * exp(B_d/T) ~ (4/3) * (m_N T / (2 pi))^{3/2} * n_b^{-1} * (n/p)
     *            ~ (4/3) * eta^{-1} * (m_N T / (2 pi))^{3/2} / n_gamma
     *
     * After simplifications:
     *   T_bn = B_d / ln( C * eta^{-1} * (T_bn/m_N)^{3/2} )
     *
     * This is an implicit equation for T_bn. We solve iteratively or
     * use the analytic fit from Mukhanov (2005) Eq. 4.38:
     */

    double T_guess = 0.07; /* MeV, initial guess */
    double m_N = 939.0;    /* MeV, nucleon mass */

    /* Fixed-point iteration to solve implicit equation */
    for (int iter = 0; iter < 20; iter++) {
        double C = (4.0/3.0) * pow(m_N * T_guess / (2.0 * M_PI), 1.5) / eta;
        if (C <= 0.0) break;
        double log_term = log(C);
        if (log_term <= 0.0) break;
        double T_new = B_d / log_term;

        if (fabs(T_new - T_guess) < 1e-6 * T_guess) {
            T_guess = T_new;
            break;
        }
        T_guess = T_new;
    }

    return T_guess;
}

/**
 * Compute the neutron survival probability from weak freeze-out
 * to the onset of deuterium synthesis.
 *
 * This is the fraction of neutrons that survive free beta decay
 * before being incorporated into deuterium (and then rapidly into ^4He).
 *
 * survival = exp(-Delta_t / tau_n)
 *
 * where Delta_t = t(T_bn) - t(T_f) is the time between weak freeze-out
 * and deuterium bottleneck opening.
 *
 * @param eta10     Baryon-to-photon ratio x 10^10
 * @param N_eff     Effective neutrino species
 * @return          Neutron survival fraction [0, 1]
 *
 * Complexity: O(1)
 */
double bbn_neutron_survival_fraction(double eta10, double N_eff) {
    /* Freeze-out parameters */
    double T_f;
    bbn_np_freezeout_ratio(eta10, N_eff, BBN_NEUTRON_LIFETIME_S, &T_f);

    double g_star_f = bbn_gstar_with_annihilation(T_f);
    double t_f = bbn_cosmic_time_radiation(T_f, g_star_f);

    /* Deuterium bottleneck */
    double T_bn = bbn_deuterium_bottleneck_temperature(eta10);
    double g_star_bn = bbn_gstar_with_annihilation(T_bn);
    double t_bn = bbn_cosmic_time_radiation(T_bn, g_star_bn);

    /* Time between freeze-out and BBN onset */
    double dt = t_bn - t_f;
    if (dt <= 0.0) return 1.0;

    return exp(-dt / BBN_NEUTRON_LIFETIME_S);
}

/**
 * Compute the deuterium bottleneck duration — the time spent
 * in the temperature window where D abundance is significant
 * but photodisintegration still competes.
 *
 * @param eta10  Baryon-to-photon ratio x 10^10
 * @return       Bottleneck duration [s]
 *
 * Complexity: O(1)
 */
double bbn_deuterium_bottleneck_duration(double eta10) {
    double T_bn_open = bbn_deuterium_bottleneck_temperature(eta10);
    /* Bottleneck "closes" when T drops by ~20% from opening */
    double T_bn_close = T_bn_open * 0.8;

    double g_star = bbn_gstar_with_annihilation(T_bn_open);
    double t_open = bbn_cosmic_time_radiation(T_bn_open, g_star);
    double t_close = bbn_cosmic_time_radiation(T_bn_close, g_star);

    return t_close - t_open;
}

/* ===================================================================
 * L5: Complete freeze-out analysis with parameter sweeps
 * =================================================================== */

/**
 * Compute the sensitivity of the final n/p ratio to key parameters.
 *
 * d(ln n/p) / d(ln eta10) — sensitivity to baryon density
 * d(ln n/p) / d(ln N_eff) — sensitivity to neutrino species
 * d(ln n/p) / d(ln tau_n) — sensitivity to neutron lifetime
 *
 * These derivatives quantify how BBN constrains these parameters.
 *
 * @param eta10       Baryon-to-photon ratio x 10^10
 * @param N_eff       Effective neutrino species
 * @param sensitivities [out] Array of 3 sensitivity coefficients
 *
 * Complexity: O(1) — finite differences
 */
void bbn_freezeout_sensitivities(double eta10, double N_eff,
                                  double sensitivities[3]) {
    double h = 1e-4; /* Finite difference step */

    /* Base case */
    double T_f0;
    double np0 = bbn_np_freezeout_ratio(eta10, N_eff, BBN_NEUTRON_LIFETIME_S, &T_f0);
    double t_f0 = bbn_cosmic_time_radiation(T_f0, BBN_GSTAR_1MEV);
    double T_bn = bbn_deuterium_bottleneck_temperature(eta10);
    double t_bn = bbn_cosmic_time_radiation(T_bn, bbn_gstar_with_annihilation(T_bn));
    double np_final0 = bbn_np_decay_correction(np0, t_f0, t_bn, BBN_NEUTRON_LIFETIME_S);

    /* Sensitivity to eta10 */
    {
        double T_f;
        double np = bbn_np_freezeout_ratio(eta10 * (1.0 + h), N_eff, BBN_NEUTRON_LIFETIME_S, &T_f);
        double t_f = bbn_cosmic_time_radiation(T_f, BBN_GSTAR_1MEV);
        double np_final = bbn_np_decay_correction(np, t_f, t_bn, BBN_NEUTRON_LIFETIME_S);
        sensitivities[0] = (np_final - np_final0) / (np_final0 * h);
    }

    /* Sensitivity to N_eff */
    {
        double T_f;
        double np = bbn_np_freezeout_ratio(eta10, N_eff * (1.0 + h), BBN_NEUTRON_LIFETIME_S, &T_f);
        double t_f = bbn_cosmic_time_radiation(T_f, BBN_GSTAR_1MEV);
        double np_final = bbn_np_decay_correction(np, t_f, t_bn, BBN_NEUTRON_LIFETIME_S);
        sensitivities[1] = (np_final - np_final0) / (np_final0 * h);
    }

    /* Sensitivity to tau_n */
    {
        double tau_alt = BBN_NEUTRON_LIFETIME_S * (1.0 + h);
        double np_final = bbn_np_decay_correction(np0, t_f0, t_bn, tau_alt);
        sensitivities[2] = (np_final - np_final0) / (np_final0 * h);
    }
}

/**
 * Print a detailed freeze-out summary to stdout.
 *
 * This provides a complete physical picture of the freeze-out process,
 * useful for understanding how BBN works and for educational purposes.
 *
 * @param eta10  Baryon-to-photon ratio x 10^10
 * @param N_eff  Effective neutrino species
 *
 * Complexity: O(1)
 */
void bbn_freezeout_summary(double eta10, double N_eff) {
    double T_f;
    double np_freeze = bbn_np_freezeout_ratio(eta10, N_eff,
                                               BBN_NEUTRON_LIFETIME_S, &T_f);

    double g_f = bbn_gstar_with_annihilation(T_f);
    double t_f = bbn_cosmic_time_radiation(T_f, g_f);
    double H_f = bbn_hubble_rate_radiation(T_f);

    double T_bn = bbn_deuterium_bottleneck_temperature(eta10);
    double t_bn = bbn_cosmic_time_radiation(T_bn, bbn_gstar_with_annihilation(T_bn));

    double survival = bbn_neutron_survival_fraction(eta10, N_eff);
    double np_bbn = bbn_np_decay_correction(np_freeze, t_f, t_bn,
                                             BBN_NEUTRON_LIFETIME_S);

    printf("===============================================================\n");
    printf("  BBN Freeze-Out Summary\n");
    printf("===============================================================\n");
    printf("  eta10           = %.4f x 10^{-10}\n", eta10);
    printf("  N_eff           = %.3f\n", N_eff);
    printf("  tau_n           = %.1f s\n", BBN_NEUTRON_LIFETIME_S);
    printf("---------------------------------------------------------------\n");
    printf("  Weak Freeze-Out:\n");
    printf("    T_f           = %.3f MeV\n", T_f);
    printf("    t_f           = %.2f s\n", t_f);
    printf("    H(T_f)        = %.4f s^{-1}\n", H_f);
    printf("    (n/p)_freeze  = %.5f\n", np_freeze);
    printf("---------------------------------------------------------------\n");
    printf("  Deuterium Bottleneck:\n");
    printf("    T_bn          = %.3f MeV (%.0f K)\n",
           T_bn, bbn_MeV_to_Kelvin(T_bn));
    printf("    t_bn          = %.0f s (~ %.1f minutes)\n",
           t_bn, t_bn / 60.0);
    printf("    Delta_t       = %.0f s\n", t_bn - t_f);
    printf("---------------------------------------------------------------\n");
    printf("  Neutron Evolution:\n");
    printf("    Survival frac = %.4f\n", survival);
    printf("    (n/p)_BBN     = %.5f\n", np_bbn);
    printf("---------------------------------------------------------------\n");
    printf("  Implications:\n");
    printf("    Y_p (approx)  = %.5f\n",
           2.0 * np_bbn / (1.0 + np_bbn));
    printf("===============================================================\n");
}

