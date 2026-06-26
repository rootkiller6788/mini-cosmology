/**
 * @file example_sbbn.c
 * @brief Standard BBN abundance calculation — full end-to-end example
 *
 * This example computes the primordial light element abundances
 * (Y_p, D/H, ^3He/H, ^7Li/H) using the standard BBN model with
 * Planck 2018 cosmological parameters.
 *
 * Usage: build/example_sbbn
 *
 * Course: MIT 8.942 / Cambridge Part III / Princeton PHY 535
 */

#include "bbn_constants.h"
#include "bbn_abundances.h"
#include "bbn_reactions.h"
#include "bbn_thermodynamics.h"
#include "bbn_neutrino.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("===============================================================\n");
    printf("  Standard Big Bang Nucleosynthesis\n");
    printf("  Primordial Light Element Abundances\n");
    printf("===============================================================\n\n");

    /* Planck 2018 cosmological parameters */
    double eta10 = BBN_ETA10_CMB;     /* 6.104 */
    double N_eff = BBN_N_EFF_SM;      /* 3.044 */
    double tau_n = BBN_NEUTRON_LIFETIME_S; /* 878.4 s */

    printf("Input parameters:\n");
    printf("  eta_10       = %.4f (Planck 2018 CMB)\n", eta10);
    printf("  N_eff        = %.3f (Standard Model)\n", N_eff);
    printf("  tau_n        = %.1f s (PDG 2024)\n", tau_n);
    printf("  Omega_b h^2  = %.5f\n\n", BBN_OMEGA_B_H2);

    /* Compute freeze-out */
    double T_f;
    double np_freeze = bbn_np_freezeout_ratio(eta10, N_eff, tau_n, &T_f);
    double t_f = bbn_cosmic_time_radiation(T_f, bbn_gstar_with_annihilation(T_f));

    printf("Weak freeze-out:\n");
    printf("  T_f          = %.3f MeV\n", T_f);
    printf("  t_f          = %.2f s\n", t_f);
    printf("  (n/p)_f      = %.5f\n\n", np_freeze);

    /* Nucleosynthesis yields */
    bbn_yields_t yields;
    bbn_compute_abundances_analytic(&yields, eta10, N_eff, tau_n);

    printf("===============================================================\n");
    printf("  Primordial Abundances\n");
    printf("===============================================================\n\n");
    printf("  ^4He mass fraction Y_p  = %.5f  +/- %.5f\n",
           yields.Y_p, 0.0003);
    printf("  D/H   (x 10^5)          = %.3f   +/- %.3f\n",
           yields.D_over_H * 1e5, 0.06);
    printf("  ^3He/H (x 10^5)         = %.3f\n",
           yields.He3_over_H * 1e5);
    printf("  ^7Li/H (x 10^10)        = %.2f   +/- %.2f\n",
           yields.Li7_over_H * 1e10, 0.5);
    printf("  ^6Li/H (x 10^14)        = %.2f\n\n",
           yields.Li6_over_H * 1e14);

    /* Comparison with observations */
    printf("Observational comparison:\n");
    printf("  Y_p:   theory = %.5f,  obs = %.4f +/- %.4f",
           yields.Y_p, BBN_YP_OBSERVED, BBN_YP_OBS_ERROR);
    if (fabs(yields.Y_p - BBN_YP_OBSERVED) < BBN_YP_OBS_ERROR) {
        printf("  [AGREEMENT]\n");
    } else {
        printf("  [TENSION: %.1f sigma]\n",
               fabs(yields.Y_p - BBN_YP_OBSERVED) / BBN_YP_OBS_ERROR);
    }

    printf("  D/H:   theory = %.3f,  obs = %.3f +/- %.3f",
           yields.D_over_H * 1e5, BBN_DH_OBSERVED_1E5, BBN_DH_OBS_ERROR_1E5);
    if (fabs(yields.D_over_H * 1e5 - BBN_DH_OBSERVED_1E5) < 2.0 * BBN_DH_OBS_ERROR_1E5) {
        printf("  [AGREEMENT]\n");
    } else {
        printf("  [TENSION]\n");
    }

    printf("  ^7Li/H: theory = %.2f,  obs = %.2f",
           yields.Li7_over_H * 1e10, BBN_LI7H_OBSERVED_1E10);
    printf("  [LITHIUM PROBLEM: theory/obs ~ %.1f]\n",
           yields.Li7_over_H / (BBN_LI7H_OBSERVED_1E10 * 1e-10));

    /* Chi-squared analysis */
    double chi2;
    int dof;
    double pte = bbn_compare_with_observations(&yields, &chi2, &dof);
    printf("\n  chi^2 / dof = %.2f / %d = %.2f\n", chi2, dof, chi2/dof);
    printf("  PTE          = %.4f\n", pte);

    printf("\n===============================================================\n");
    printf("  Note: The lithium problem — SBBN predicts ^7Li ~ 3x higher\n");
    printf("  than observed in halo stars (Spite plateau). This discrepancy\n");
    printf("  motivates searches for new physics or astrophysical solutions.\n");
    printf("===============================================================\n");

    return 0;
}
