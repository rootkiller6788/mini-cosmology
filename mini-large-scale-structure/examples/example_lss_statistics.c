
/**
 * @file example_lss_statistics.c
 * @brief Example: Statistical measures of LSS — peak density, skewness,
 *        excursion set, and lognormal model.
 *
 * Demonstrates:
 *   - Spectral moments sigma_0, sigma_1, sigma_2
 *   - BBKS peak number density N_pk(nu)
 *   - Reduced skewness S_3 and kurtosis S_4
 *   - First-crossing distribution f(S)
 *   - Lognormal sigma mapping
 */
#include <stdio.h>
#include <math.h>
#include "../include/lss_core.h"
#include "../include/lss_statistics.h"

int main(void) {
    CosmologicalParameters cp = lss_params_planck2018();
    double A_s = 2.1e-9;

    printf("# Large-Scale Structure Statistics\n");
    printf("# Cosmology: Planck 2018 LCDM\n\n");

    /* --- Spectral Moments --- */
    printf("## Spectral Moments (R = 8 h^{-1} Mpc)\n");
    double R = 8.0;
    double s0 = lss_spectral_moment(&cp, R, 0, A_s);
    double s1 = lss_spectral_moment(&cp, R, 1, A_s);
    double s2 = lss_spectral_moment(&cp, R, 2, A_s);
    double Rstar = lss_bbks_Rstar(&cp, R, A_s);
    double gamma = lss_bbks_gamma(&cp, R, A_s);

    printf("# sigma_0 = %.6f\n", s0);
    printf("# sigma_1 = %.6f\n", s1);
    printf("# sigma_2 = %.6f\n", s2);
    printf("# R_* = %.4f Mpc/h\n", Rstar);
    printf("# gamma = %.6f\n", gamma);

    /* --- Peak Density --- */
    printf("\n## Peak Number Density (BBKS)\n");
    printf("# %10s %18s %18s\n", "nu", "N_pk [Mpc^{-3}]", "N_pk(asymp)");

    double nu_vals[] = {1.0, 2.0, 3.0, 4.0, 5.0};
    for (int i = 0; i < 5; i++) {
        double nu = nu_vals[i];
        double Npk = lss_peak_density(&cp, R, nu, A_s);
        double Npk_asy = lss_peak_density_asymptotic(Rstar, nu);
        printf("  %10.2f %18.6e %18.6e\n", nu, Npk, Npk_asy);
    }

    /* --- Skewness and Kurtosis --- */
    printf("\n## Higher-Order Cumulants\n");
    double S3 = lss_skewness_S3(&cp, R, A_s);
    double S4 = lss_kurtosis_S4(&cp, R, A_s);
    printf("# S_3 (skewness) = %.6f (EdS: 34/7 = %.6f)\n", S3, 34.0/7.0);
    printf("# S_4 (kurtosis) = %.6f\n", S4);

    /* --- Excursion Set --- */
    printf("\n## Excursion Set: First-Crossing Distributions\n");
    printf("# %10s %18s %18s\n", "S", "f_const(S)", "f_moving(S)");

    double S_vals[] = {0.1, 0.5, 1.0, 2.0, 5.0, 10.0};
    double delta_c = 1.686;
    for (int i = 0; i < 6; i++) {
        double S = S_vals[i];
        double fc = lss_first_crossing_const(S, delta_c);
        double fm = lss_first_crossing_moving(S, delta_c, 0.707, 0.5, 0.6);
        printf("  %10.4f %18.6e %18.6e\n", S, fc, fm);
    }

    /* --- Lognormal Sigma --- */
    printf("\n## Lognormal Model\n");
    double sigma_lin[] = {0.1, 0.3, 0.5, 1.0, 2.0};
    for (int i = 0; i < 5; i++) {
        double sl = sigma_lin[i];
        double s_ln = lss_lognormal_sigma(sl);
        printf("# sigma_lin=%.2f -> sigma_LN=%.6f\n", sl, s_ln);
    }

    /* --- Void Probability --- */
    printf("\n## Void Probability (Poisson)\n");
    double mean_counts[] = {0.1, 0.5, 1.0, 2.0, 5.0, 10.0};
    for (int i = 0; i < 6; i++) {
        double Nbar = mean_counts[i];
        double P0 = lss_void_probability_poisson(Nbar);
        printf("# <N>=%.1f -> P_0=%.6f\n", Nbar, P0);
    }

    return 0;
}
