/**
 * @example example_reheating.c
 * @brief Reheating physics and its impact on CMB observables.
 *
 * Demonstrates how reheating parameters (T_RH, w_reh, N_reh) affect
 * the inflationary observables through the pivot scale N_*.
 *
 * Shows preheating resonance bands and thermalization conditions.
 *
 * Physics knowledge: L7 (Reheating-CMB connection), L8 (Preheating)
 */

#include "inflation.h"
#include "inflation_potentials.h"
#include "inflation_perturbations.h"
#include "inflation_observables.h"
#include <stdio.h>
#include <math.h>

int main(void)
{
    printf("=== Reheating and Its CMB Impact ===\n\n");

    double M_pl_GeV = 2.435e18;

    /* ====================================================================
     * Part 1: Reheating Temperature vs Decay Width
     * ==================================================================== */
    printf("--- Reheating Temperature vs Inflaton Decay Width ---\n");
    printf("%12s  %15s  %12s\n", "Γ_φ (GeV)", "T_RH (GeV)", "T_RH/T_max");
    printf("%12s  %15s  %12s\n", "------------", "---------------", "------------");

    double g_star = 106.75;  /* SM degrees of freedom */
    double rho_end = (1e16 * 1e-9) * (1e16 * 1e-9) * (1e16 * 1e-9) * (1e16 * 1e-9);
    /* ρ_end ~ (10^16 GeV)^4 */

    for (int i = 0; i < 8; i++) {
        double Gamma = pow(10.0, -20.0 + i * 3.0); /* 1e-20 to 1e+1 GeV */
        double T_rh = reheating_temperature(Gamma, g_star, M_pl_GeV);
        double T_max = reheating_temperature_max(rho_end, g_star);
        double ratio = (T_max > 0.0) ? T_rh / T_max : 0.0;
        printf("%12.1e  %15.3e  %12.4f\n", Gamma, T_rh, ratio);
    }

    /* ====================================================================
     * Part 2: N_* dependence on reheating
     * ==================================================================== */
    printf("\n--- N_* vs Reheating Parameters ---\n");
    printf("N_* = 57 + ¼ln(r/0.1) + ¼ln(ρ_*^{1/4}/10^{16}GeV) - ...\n\n");
    printf("%8s  %8s  %8s  %8s\n", "r", "E(GeV)", "N_reh", "N_*");
    printf("%8s  %8s  %8s  %8s\n", "--------", "--------", "--------", "--------");

    double r_vals[] = {0.1, 0.05, 0.01, 0.001};
    double E_vals[] = {1e16, 3e15};

    for (int ir = 0; ir < 4; ir++) {
        for (int ie = 0; ie < 2; ie++) {
            double r = r_vals[ir];
            double E = E_vals[ie];
            double N_star = pivot_efolds_with_reheating(r, E, 106.75, 0.0, 5.0);
            printf("%8.3f  %8.1e  %8.1f  %8.1f\n", r, E, 5.0, N_star);
        }
    }

    /* ====================================================================
     * Part 3: Preheating — Mathieu Resonance Bands
     * ==================================================================== */
    printf("\n--- Preheating: Mathieu Resonance Parameters ---\n");
    printf("Resonance occurs when |A_k - 1| < q (first instability band).\n\n");

    double m_phi = 1e-6 * M_pl_GeV;  /* inflaton mass ~ 10^{13} GeV */
    double Phi_0 = 0.1 * M_pl_GeV;   /* initial oscillation amplitude */
    double g_coupling = 1e-4;         /* coupling to daughter field */

    double q_param = mathieu_q_parameter(g_coupling, Phi_0, m_phi);
    printf("Inflation mass:     %.2e GeV\n", m_phi);
    printf("Initial amplitude:  %.2e GeV\n", Phi_0);
    printf("Coupling g:         %.2e\n", g_coupling);
    printf("Resonance q:        %.4f\n\n", q_param);

    printf("Mode scan: k/m_φ vs resonance condition\n");
    printf("%10s  %10s  %10s  %s\n", "k/m_φ", "A_k", "μ_k", "Resonant?");
    printf("%10s  %10s  %10s  %s\n", "----------", "----------",
           "----------", "---------");

    for (int ik = 0; ik < 20; ik++) {
        double k_over_m = 0.1 + ik * 0.2;
        double k = k_over_m * m_phi;
        double A = mathieu_A_parameter(k, m_phi, q_param);
        int in_band = in_resonance_band(A, q_param);
        double mu = floquet_exponent(A, q_param);
        printf("%10.2f  %10.4f  %10.4f  %s\n",
               k_over_m, A, mu, in_band ? "YES ***" : "no");
    }

    /* ====================================================================
     * Part 4: Thermalization
     * ==================================================================== */
    printf("\n--- Thermalization Conditions ---\n");
    double alpha_em = 1.0 / 137.0;
    double T_min = thermalization_min_temperature(alpha_em, M_pl_GeV);
    printf("Min T for thermalization (α_EM=1/137): %.2e GeV\n", T_min);

    double T_check[] = {1e3, 1e6, 1e9, 1e12};
    for (int i = 0; i < 4; i++) {
        int thermal = is_thermalized(alpha_em, T_check[i], M_pl_GeV);
        printf("  T = %.1e GeV: %s\n", T_check[i],
               thermal ? "THERMALIZED" : "not thermalized");
    }

    printf("\nConclusion: Reheating temperature impacts N_* by O(1-5) e-folds.\n");
    printf("This shifts n_s predictions by ~0.001-0.005, comparable to Planck errors.\n");

    return 0;
}
