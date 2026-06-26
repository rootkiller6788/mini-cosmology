/**
 * @file example_primordial.c
 * @brief Example: Primordial Power Spectrum and Inflationary Observables
 *
 * Demonstrates:
 *   - Scalar and tensor primordial power spectra
 *   - Spectral index running
 *   - Slow-roll inflation parameters
 *   - Growth factor and matter power spectrum
 *   - sigma_8 computation
 *
 * Build: gcc -I../include -o example_primordial example_primordial.c
 *        ../src/cmb_primordial.c ../src/cmb_core.c -lm
 *
 * Knowledge: L1(Pk,ns), L8(inflation, tensors), L7(matter power, sigma_8)
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "cmb_primordial.h"
#include "cmb_transfer.h"
#include "cmb_core.h"

int main(void) {
    printf("============================================\n");
    printf("  Primordial Power Spectrum Analysis\n");
    printf("============================================\n\n");

    /* --- 1. Planck 2018 Primordial Parameters --- */
    PrimordialPS ps;
    cmb_primordial_init_planck2018(&ps);
    printf("--- Planck 2018 Best-Fit ---\n");
    printf("  A_s = %.4e  (at k_pivot=%.2f Mpc^{-1})\n",
           ps.scalar.A_s, ps.scalar.k_pivot);
    printf("  n_s = %.4f\n", ps.scalar.n_s);
    printf("  r   = %.3f (95%%CL upper limit < 0.036)\n\n", ps.tensor.r);

    /* --- 2. Scalar Power Spectrum --- */
    printf("--- Scalar Power Spectrum P_s(k) ---\n");
    printf("  %-12s %-18s %-18s %-18s\n",
           "k [Mpc^{-1}]", "P_s(k) [Mpc^3]", "Delta_s^2(k)", "n_s(k)");
    double kval[] = {1e-4, 0.001, 0.01, 0.05, 0.1, 0.5, 1.0};
    for (int i = 0; i < 7; i++) {
        double k = kval[i];
        double Pk = cmb_primordial_scalar_Pk(k, ps.scalar.A_s, 
                                              ps.scalar.n_s, ps.scalar.k_pivot);
        double Ds2 = cmb_dimensionless_scalar(k, ps.scalar.A_s,
                                               ps.scalar.n_s, ps.scalar.k_pivot);
        double ns_k = cmb_spectral_index_at_k(k, ps.scalar.n_s,
                                               0.0, ps.scalar.k_pivot);
        printf("  %-12.5f %-18.4e %-18.4e %-18.4f\n", k, Pk, Ds2, ns_k);
    }
    printf("  (Delta_s^2 ~ 2.1e-9 at pivot, nearly scale-invariant)\n\n");

    /* --- 3. Red Tilt Effects --- */
    printf("--- Red Tilt (n_s < 1) Effects ---\n");
    printf("  n_s = 0.965: more power on large scales (k < k_pivot)\n");
    printf("  %-12s %-15s\n", "k/k_pivot", "P(k)/P(k_pivot)");
    for (int r = -3; r <= 1; r++) {
        double ratio = pow(2.0, r);
        double P_ratio = cmb_primordial_scalar_Pk(
            ratio * ps.scalar.k_pivot, 1.0, ps.scalar.n_s, ps.scalar.k_pivot);
        printf("  %-12.3f %-15.5f\n", ratio, P_ratio);
    }
    printf("\n");

    /* --- 4. Tensor Power Spectrum (L8) --- */
    printf("--- Tensor (Gravitational Wave) Power Spectrum ---\n");
    printf("  Using r = 0.036 (upper limit proxy)\n");
    double r_test = 0.036;
    double At = cmb_tensor_amplitude_from_r(r_test, ps.scalar.A_s);
    double nt = cmb_tensor_spectral_index_from_r(r_test);
    printf("  A_t = r * A_s = %.4e\n", At);
    printf("  n_t = -r/8 = %.5f (consistency relation)\n", nt);
    printf("  %-12s %-18s\n", "k [Mpc^{-1}]", "P_t(k) [Mpc^3]");
    for (int i = 0; i < 5; i++) {
        double k = kval[i];
        double Ptk = cmb_primordial_tensor_Pk(k, At, nt, ps.scalar.k_pivot);
        printf("  %-12.5f %-18.4e\n", k, Ptk);
    }
    printf("  (Tensor spectrum ~100x smaller than scalar at pivot)\n\n");

    /* --- 5. Slow-Roll Inflation Parameters --- */
    printf("--- Slow-Roll Inflation Parameters ---\n");
    double epsilon = cmb_slowroll_epsilon_from_r(r_test);
    double eta_val = cmb_slowroll_eta(ps.scalar.n_s, epsilon);
    double V_scale = cmb_inflation_energy_scale(ps.scalar.A_s, r_test);
    double N_star = cmb_efolds_from_r(r_test);
    
    printf("  For r = %.3f:\n", r_test);
    printf("    epsilon = r/16 = %.6f\n", epsilon);
    printf("    eta = (n_s-1+6*epsilon)/2 = %.6f\n", eta_val);
    printf("    V^{1/4} = %.2e GeV (energy scale of inflation)\n", V_scale);
    printf("    N_* = %.1f e-folds from pivot to end of inflation\n", N_star);
    printf("  (GUT-scale inflation: V^{1/4} ~ 10^{16} GeV)\n\n");

    /* --- 6. Matter Power Spectrum (L7) --- */
    printf("--- Matter Power Spectrum Today ---\n");
    printf("  Using BBKS transfer function (CDM only)\n");
    
    size_t n_k = 100;
    double *k_arr = (double *)malloc(n_k * sizeof(double));
    double *Pm_arr = (double *)malloc(n_k * sizeof(double));
    if (!k_arr || !Pm_arr) { printf("Allocation failed\n"); return 1; }
    
    double H0 = 67.4, Omega_m = 0.315;
    for (size_t i = 0; i < n_k; i++) {
        double lk = -4.0 + 3.0 * i / (n_k - 1);  /* log10(k) from -4 to -1 */
        k_arr[i] = pow(10.0, lk);
        double Tk = cmb_transfer_bbks(k_arr[i], Omega_m, 0.674);
        Pm_arr[i] = cmb_matter_power(k_arr[i], ps.scalar.A_s,
                                      ps.scalar.n_s, ps.scalar.k_pivot,
                                      Tk, H0);
    }
    
    printf("  %-12s %-18s %-18s\n",
           "k [h/Mpc]", "P_m(k) [Mpc^3]", "k^3*P_m/(2pi^2)");
    for (size_t i = 0; i < n_k; i += 15) {
        double k_h = k_arr[i] / 0.674;
        double Delta2 = k_arr[i]*k_arr[i]*k_arr[i] * Pm_arr[i] / (2.0*M_PI*M_PI);
        printf("  %-12.4f %-18.4e %-18.4f\n", k_h, Pm_arr[i], Delta2);
    }
    
    /* --- 7. sigma_8 --- */
    double s8 = cmb_sigma8(k_arr, Pm_arr, n_k, 0.674);
    printf("\n  sigma_8 = %.4f (RMS fluctuation on 8 Mpc/h scale)\n", s8);
    printf("  (Planck 2018: sigma_8 = 0.811 +/- 0.006)\n");
    printf("  Note: This simplified computation omits baryon effects.\n\n");

    /* --- 8. Growth Factor vs Redshift --- */
    printf("--- Linear Growth Factor D(z) ---\n");
    printf("  %-10s %-15s\n", "z", "D(z)");
    double gz[] = {0.0, 0.5, 1.0, 2.0, 3.0, 5.0, 10.0};
    for (int i = 0; i < 7; i++) {
        double D = cmb_growth_factor(gz[i], Omega_m, 0.685);
        printf("  %-10.1f %-15.5f\n", gz[i], D);
    }
    printf("  (Growth slows at low z due to dark energy)\n");

    free(k_arr);
    free(Pm_arr);
    
    printf("\n============================================\n");
    printf("  Primordial Spectrum Analysis Complete\n");
    printf("============================================\n");
    return 0;
}

