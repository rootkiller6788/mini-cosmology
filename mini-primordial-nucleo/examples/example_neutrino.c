/**
 * @file example_neutrino.c
 * @brief Neutrino species effects on BBN — N_eff parameter scan
 *
 * Demonstrates how the effective number of neutrino species N_eff
 * affects primordial abundances. The expansion rate H(T) depends on
 * N_eff through g_*(T), which changes the freeze-out temperature
 * and hence the n/p ratio at BBN.
 *
 * Usage: build/example_neutrino
 *
 * Course: MIT 8.942 / Oxford C6 / Caltech Ph 230
 */

#include "bbn_constants.h"
#include "bbn_abundances.h"
#include "bbn_thermodynamics.h"
#include "bbn_neutrino.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("===============================================================\n");
    printf("  Neutrino Species Effects on BBN\n");
    printf("  N_eff Parameter Scan (eta10 = %.3f fixed)\n", BBN_ETA10_CMB);
    printf("===============================================================\n\n");

    double eta10 = BBN_ETA10_CMB;
    double tau_n = BBN_NEUTRON_LIFETIME_S;

    /* Header */
    printf("%8s %10s %12s %12s %12s %12s %12s\n",
           "N_eff", "T_f(MeV)", "n/p_freeze", "Y_p", "D/H(x1e5)",
           "^3He/H(x1e5)", "^7Li/H(x1e10)");
    printf("%8s %10s %12s %12s %12s %12s %12s\n",
           "------", "--------", "----------", "----------",
           "----------", "-----------", "-----------");

    /* Scan N_eff from 2.0 to 4.5 */
    for (int i = 0; i <= 10; i++) {
        double N_eff = 2.0 + i * 0.25;
        double T_f;
        double np_f = bbn_np_freezeout_ratio(eta10, N_eff, tau_n, &T_f);

        bbn_yields_t y;
        bbn_compute_abundances_analytic(&y, eta10, N_eff, tau_n);

        printf("%8.3f %10.3f %12.5f %12.5f %12.3f %12.3f %12.2f\n",
               N_eff, T_f, np_f, y.Y_p,
               y.D_over_H * 1e5, y.He3_over_H * 1e5,
               y.Li7_over_H * 1e10);
    }

    printf("\nKey observations:\n");
    printf("  - Higher N_eff -> faster expansion -> earlier freeze-out\n");
    printf("    -> more neutrons -> higher Y_p\n");
    printf("  - Y_p sensitivity: Delta Y_p / Delta N_eff ~ 0.013\n");
    printf("  - D/H decreases with N_eff (more neutrons -> more D burning)\n");
    printf("  - BBN constraint: N_eff = 3.044 +- 0.15 (from Y_p + D/H)\n");

    /* Neutrino decoupling physics */
    printf("\n===============================================================\n");
    printf("  Neutrino Decoupling Physics\n");
    printf("===============================================================\n\n");

    printf("Standard Model N_eff = %.3f\n", bbn_Neff_standard_model());
    printf("  (3 neutrino species + incomplete decoupling + QED)\n\n");

    /* Temperature evolution */
    printf("T_gamma/T_nu ratio vs photon temperature:\n");
    printf("  T_gamma(MeV)    T_nu/T_gamma    Note\n");
    for (int i = 0; i < 8; i++) {
        double T = 10.0 * pow(0.5, i);
        double ratio = bbn_neutrino_temperature(T) / T;
        const char* note = (T > 1.0) ? "coupled" :
                           (T > 0.1) ? "decoupling" : "decoupled";
        printf("  %10.4f    %10.4f      %s\n", T, ratio, note);
    }

    /* Coupling check */
    printf("\nNeutrino coupling status:\n");
    for (int i = 0; i < 8; i++) {
        double T = 10.0 * pow(0.5, i);
        printf("  T = %.4f MeV:  nu_e %s,  nu_mu/tau %s\n", T,
               bbn_neutrino_is_coupled(T, BBN_NU_E) ? "COUPLED  " : "DECOUPLED",
               bbn_neutrino_is_coupled(T, BBN_NU_MU) ? "COUPLED  " : "DECOUPLED");
    }

    printf("\n===============================================================\n");
    printf("  Constraints on New Physics from BBN:\n");
    printf("    Sterile neutrino mixing: sin^2(2theta) < %.1e\n",
           bbn_sterile_neutrino_mixing_bound());
    printf("    Sum of neutrino masses: < %.2f eV (95%% CL, Planck+BAO)\n",
           bbn_neutrino_mass_bound_eV());
    printf("===============================================================\n");

    return 0;
}
