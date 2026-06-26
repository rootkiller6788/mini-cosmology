/**
 * @file example_deuterium.c
 * @brief Deuterium bottleneck analysis and baryon density constraints
 *
 * This example explores:
 *   1. The deuterium bottleneck — why BBN doesn't start until T ~ 0.07 MeV
 *   2. D/H as the most sensitive baryometer
 *   3. Consistency between CMB and BBN determinations of eta
 *
 * Usage: build/example_deuterium
 *
 * Course: MIT 8.942 / Princeton PHY 535 / Cambridge Part III
 */

#include "bbn_constants.h"
#include "bbn_abundances.h"
#include "bbn_thermodynamics.h"
#include "bbn_reactions.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("===============================================================\n");
    printf("  Deuterium Bottleneck & Baryon Density\n");
    printf("===============================================================\n\n");

    /* The deuterium bottleneck temperature */
    double eta10 = BBN_ETA10_CMB;
    double T_bn = bbn_deuterium_bottleneck_temperature(eta10);
    double T_bn_K = bbn_MeV_to_Kelvin(T_bn);
    double t_bn = bbn_cosmic_time_radiation(T_bn, bbn_gstar_with_annihilation(T_bn));

    printf("Deuterium Bottleneck Physics:\n");
    printf("  Deuteron binding energy  = %.3f MeV\n", BBN_DEUTERON_BE_MEV);
    printf("  Bottleneck opens at T    = %.4f MeV (%.2e K)\n", T_bn, T_bn_K);
    printf("  Cosmic time at opening   = %.0f s (%.1f minutes)\n",
           t_bn, t_bn / 60.0);
    printf("  Redshift at opening      = %.2e\n\n", bbn_redshift(T_bn));

    /* Photodisintegration competition */
    printf("Photon tail fraction above B_d = 2.225 MeV:\n");
    printf("  T(MeV)      f(E>B_d)      n_gamma(E>B_d)/n_b\n");
    for (int i = 0; i < 10; i++) {
        double T = 0.2 * pow(0.7, i);
        double f_tail = bbn_photon_tail_fraction(T, BBN_DEUTERON_BE_MEV);
        double n_gamma = bbn_photon_number_density(T);
        double n_b = bbn_baryon_number_density(T, BBN_ETA);
        double ratio = n_gamma * f_tail / (n_b + 1e-300);
        printf("  %.6f    %.2e      %.2e %s\n", T, f_tail, ratio,
               ratio > 1.0 ? "(D destroyed)" : "(D survives)");
    }

    /* D/H vs eta — the baryometer */
    printf("\n===============================================================\n");
    printf("  D/H as Cosmic Baryometer\n");
    printf("===============================================================\n\n");

    printf("  eta10      D/H (x10^5)    Y_p        ^7Li/H (x10^10)\n");
    printf("  -------    -----------    -------    ----------------\n");

    double best_eta = 0.0;
    double best_diff = 1e100;
    for (int i = 0; i < 15; i++) {
        double e10 = 3.0 + i * 0.4;
        bbn_yields_t y;
        bbn_compute_abundances_analytic(&y, e10, BBN_N_EFF_SM, BBN_NEUTRON_LIFETIME_S);
        printf("  %.2f       %.3f         %.5f     %.2f\n",
               e10, y.D_over_H * 1e5, y.Y_p, y.Li7_over_H * 1e10);

        double diff = fabs(y.D_over_H * 1e5 - BBN_DH_OBSERVED_1E5);
        if (diff < best_diff) {
            best_diff = diff;
            best_eta = e10;
        }
    }

    printf("\n  Best-fit eta10 from D/H: %.2f (obs: %.3f +/- %.3f)\n",
           best_eta, BBN_DH_OBSERVED_1E5, BBN_DH_OBS_ERROR_1E5);
    printf("  CMB-determined eta10:     %.3f (Planck 2018)\n", BBN_ETA10_CMB);
    printf("\n  BBN + CMB consistency: D/H provides an independent measurement\n");
    printf("  of the cosmic baryon density that agrees with CMB at the ~1%% level.\n");
    printf("  This is one of the great triumphs of modern cosmology.\n");

    /* Bottleneck duration analysis */
    printf("\n===============================================================\n");
    printf("  Bottleneck Duration vs Baryon Density\n");
    printf("===============================================================\n\n");
    printf("  eta10      T_bn(MeV)    Duration(s)   Neutron survival\n");
    for (int i = 0; i < 10; i++) {
        double e10 = 3.0 + i * 0.8;
        double Tbn = bbn_deuterium_bottleneck_temperature(e10);
        double dur = bbn_deuterium_bottleneck_duration(e10);
        double surv = bbn_neutron_survival_fraction(e10, BBN_N_EFF_SM);
        printf("  %.2f       %.4f        %.0f           %.4f\n",
               e10, Tbn, dur, surv);
    }

    printf("\n===============================================================\n");
    printf("  Summary: The deuterium bottleneck is the key rate-limiting\n");
    printf("  step in BBN. It determines when nucleosynthesis begins and\n");
    printf("  makes D/H a uniquely sensitive probe of the baryon density.\n");
    printf("===============================================================\n");

    return 0;
}
