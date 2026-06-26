#include <stdio.h>
#include <math.h>
#include "friedmann.h"
#include "distances.h"
#include "universe_model.h"

int main(void) {
    printf("=== Cosmological Model Comparison ===\n\n");

    /* Five canonical cosmologies */
    FriedmannParams models[5];
    const char *names[] = {"LCDM (P18)", "LCDM (WMAP9)", "EdS", "Open Matter", "de Sitter"};
    int i;

    friedmann_params_set_planck2018(&models[0]);
    friedmann_params_set_wmap9(&models[1]);
    friedmann_params_set_eds(&models[2]);

    /* Open matter universe: Om=0.3, Ok=0.7, no Lambda */
    models[3].H0 = 70.0;
    models[3].Omega_m = 0.3;
    models[3].Omega_L = 0.0;
    models[3].Omega_k = 0.7;
    models[3].Omega_r = models[0].Omega_r;
    models[3].T_cmb0 = 2.7255;
    models[3].N_eff = 3.044;
    models[3].w0 = -1.0;
    models[3].wa = 0.0;
    models[3].Y_he = 0.2454;

    friedmann_params_set_desitter(&models[4]);

    /* Table header */
    printf("%-16s %8s %8s %12s %12s %8s %8s\n",
           "Model", "Age/Gyr", "q0", "chi(z=1)/Mpc", "DL(z=0.5)/Mpc", "mu(0.5)", "Accel");
    printf("----------------------------------------------------------------------------\n");

    for (i = 0; i < 5; i++) {
        double age = cosmology_age_universe_now(&models[i], 1000);
        double chi = cosmology_comoving_distance(&models[i], 1.0,
                         COSMOLOGY_QUADRATURE_SIMPSON, 500);
        double DL = cosmology_luminosity_distance(&models[i], chi, 0.5);
        double mu = cosmology_distance_modulus(DL);
        FriedmannCosmography c;
        friedmann_compute_cosmography(&models[i], &c);
        int acc = universe_is_accelerating_now(&models[i]);
        printf("%-16s %8.2f %8.3f %12.0f %12.0f %8.2f %8s\n",
               names[i], age, c.q0, chi, DL, mu, acc ? "YES" : "NO");
    }

    /* Model selection: BIC comparison */
    printf("\n=== Model Selection (BIC) ===\n");
    double chi2_lcdm = 10.0, chi2_eds = 150.0, chi2_open = 40.0;
    double bic_lcdm = universe_bic(chi2_lcdm, 6, 100);
    double bic_eds   = universe_bic(chi2_eds, 1, 100);
    double bic_open  = universe_bic(chi2_open, 2, 100);
    printf("LCDM: BIC=%.1f (chi2=%.0f, k=6, N=100)\n", bic_lcdm, chi2_lcdm);
    printf("EdS:  BIC=%.1f (chi2=%.0f, k=1, N=100)\n", bic_eds, chi2_eds);
    printf("Open: BIC=%.1f (chi2=%.0f, k=2, N=100)\n", bic_open, chi2_open);

    /* Growth factors at z=0.5 */
    printf("\n=== Growth at z=0.5 ===\n");
    for (i = 0; i < 5; i++) {
        if (models[i].Omega_m > 0.0) {
            double D = universe_growth_factor(&models[i], 0.5, 200);
            double f = universe_growth_rate(&models[i], 0.5, 200);
            printf("%-16s D(0.5)=%.4f  f(0.5)=%.4f\n", names[i], D, f);
        }
    }

    return 0;
}
