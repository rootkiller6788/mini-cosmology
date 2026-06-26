
/**
 * @file example_power_spectrum.c
 * @brief Example: Computing and printing the LCDM matter power spectrum.
 *
 * Demonstrates:
 *   - Setting up cosmology (Planck 2018)
 *   - Computing P(k) at multiple wavenumbers
 *   - Computing transfer function and growth factor
 *   - Outputting a table for plotting
 */
#include <stdio.h>
#include <math.h>
#include "../include/lss_core.h"
#include "../include/lss_models.h"

int main(void) {
    CosmologicalParameters cp = lss_params_planck2018();
    double A_s = 2.1e-9;

    printf("# LCDM Matter Power Spectrum (Planck 2018)\n");
    printf("# Omega_m=%.4f Omega_b=%.4f h=%.4f n_s=%.4f sigma_8=%.4f\n",
           cp.Omega_m, cp.Omega_b, cp.h, cp.n_s, cp.sigma_8);
    printf("# Omega_r=%.6e Omega_L=%.4f\n", cp.Omega_r, cp.Omega_L);
    printf("# z_eq = %.2f\n", lss_z_eq(&cp));
    printf("# Age = %.4f Gyr\n", lss_age_of_universe(&cp));
    printf("#\n");
    printf("# %12s %16s %16s %16s %16s\n",
           "k [h/Mpc]", "P(k) [Mpc^3/h^3]", "T(k)", "D(z=0)", "Delta^2(k)");

    /* Evaluate power spectrum at 50 log-spaced k values */
    int nk = 50;
    double k_min = 1e-3, k_max = 10.0;
    for (int i = 0; i < nk; i++) {
        double logk = log10(k_min) + (log10(k_max) - log10(k_min)) * i / (nk - 1);
        double k = pow(10.0, logk);

        double Pk = lss_power_spectrum(&cp, k, 0.0, A_s);
        double Tk = lss_transfer_EH98(&cp, k);
        double D0 = lss_growth_factor_D(&cp, 1.0);
        double D2 = lss_delta2k(&cp, k, 0.0, A_s);

        printf("  %12.6e %16.6e %16.6e %16.6f %16.6e\n",
               k, Pk, Tk, D0, D2);
    }

    printf("\n# Summary:\n");
    printf("# P(k=0.01) = %.4e Mpc^3/h^3\n",
           lss_power_spectrum(&cp, 0.01, 0.0, A_s));
    printf("# P(k=0.1)  = %.4e Mpc^3/h^3\n",
           lss_power_spectrum(&cp, 0.1, 0.0, A_s));
    printf("# P(k=1.0)  = %.4e Mpc^3/h^3\n",
           lss_power_spectrum(&cp, 1.0, 0.0, A_s));
    printf("# D(z=0.5) = %.6f\n", lss_growth_factor_D(&cp, 0.5));
    printf("# f(z=0) = %.6f\n", lss_growth_rate_f(&cp, 1.0));
    printf("# sigma_8 (computed) = %.6f\n",
           lss_sigma_8_measured(&cp, A_s));
    printf("# k_eq = %.6f h/Mpc\n", lss_keq(&cp));

    return 0;
}
