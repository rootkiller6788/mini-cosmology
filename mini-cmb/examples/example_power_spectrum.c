/**
 * @file example_power_spectrum.c
 * @brief Example: CMB Angular Power Spectrum Analysis
 *
 * Demonstrates:
 *   - Analytic C_l computation for LCDM
 *   - D_l conversion and visualization of acoustic peaks
 *   - Cosmic variance limits
 *   - Beam convolution effects
 *   - Two-point correlation function
 *
 * Build: gcc -I../include -o example_power_spectrum example_power_spectrum.c
 *        ../src/cmb_power.c ../src/cmb_core.c -lm
 *
 * Knowledge: L1 (Cl/Dl), L3 (Legendre), L5 (analytic Cl estimation)
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "cmb_core.h"
#include "cmb_power.h"

int main(void) {
    printf("============================================\n");
    printf("  CMB Angular Power Spectrum Analysis\n");
    printf("  Planck 2018 LCDM: A_s=%.1e, n_s=%.4f\n", CMB_A_S, CMB_N_S);
    printf("============================================\n\n");

    int l_max = 2000;
    double *cl = (double *)calloc(l_max + 1, sizeof(double));
    if (!cl) { printf("Allocation failed\n"); return 1; }

    /* --- 1. Compute analytic C_l --- */
    cmb_cmb_tt_analytic(cl, l_max, CMB_A_S, CMB_N_S, 
                         200.0, CMB_L_SILK, 302.0);

    /* --- 2. Find and report acoustic peaks --- */
    printf("--- Acoustic Peak Positions (D_l = l(l+1)Cl/2pi) ---\n");
    printf("  %-10s %-15s %-15s\n", "l", "D_l [uK^2]", "Description");
    
    int peak_count = 0;
    double prev = 0.0, prev2 = 0.0;
    for (int l = 2; l <= l_max; l++) {
        double dl = cl_to_dl(l, cl[l]);
        if (l >= 4 && dl > prev && prev > prev2 
            && dl > prev * 1.001 && l > 20) {
            peak_count++;
            const char *desc;
            if (peak_count == 1) desc = "1st peak (compression)";
            else if (peak_count == 2) desc = "2nd peak (rarefaction)";
            else if (peak_count == 3) desc = "3rd peak (compression)";
            else if (peak_count == 4) desc = "4th peak";
            else if (peak_count == 5) desc = "5th peak";
            else desc = "";
            
            if (peak_count <= 5) {
                printf("  l=%-8d %-15.1f %-15s\n", l, dl * 1e12, desc);
            }
        }
        if (peak_count >= 5) break;
        prev2 = prev;
        prev = dl;
    }
    printf("\n");

    /* --- 3. Cosmic variance at key multipoles --- */
    printf("--- Cosmic Variance ---\n");
    printf("  %-10s %-20s %-20s\n", "l", "dCl/Cl", "Notes");
    int sample_l[] = {2, 10, 30, 100, 300, 500, 1000, 2000};
    for (int i = 0; i < 8; i++) {
        int l = sample_l[i];
        double cv = cosmic_variance(l) * 100.0;
        const char *note;
        if (l <= 2) note = "quadrupole anomaly";
        else if (l <= 30) note = "cosmic variance limited";
        else if (l <= 500) note = "acoustic peaks region";
        else if (l <= 1000) note = "damping tail";
        else note = "noise dominated (Planck)";
        printf("  l=%-8d %-20.1f%% %-20s\n", l, cv, note);
    }
    printf("\n");

    /* --- 4. Beam convolution --- */
    printf("--- Beam Convolution (Gaussian beam) ---\n");
    printf("  %-15s %-15s %-15s\n", "FWHM [arcmin]", "l=100", "l=1000");
    double fwhm_vals[] = {1.0, 5.0, 10.0, 30.0};
    for (int i = 0; i < 4; i++) {
        double fwhm_rad = fwhm_vals[i] / 60.0 * M_PI / 180.0;
        double B100 = cmb_beam_window(100, fwhm_rad);
        double B1000 = cmb_beam_window(1000, fwhm_rad);
        printf("  %-15.1f %-15.6f %-15.6f\n", fwhm_vals[i], B100, B1000);
    }
    printf("  (B_l^2 multiplies C_l; FWHM=1 arcmin ~ CMB-S4 target)\n\n");

    /* --- 5. Bandpower averaging --- */
    printf("--- Bandpower Averages ---\n");
    int bands[][2] = {{2, 29}, {30, 99}, {100, 299}, {300, 499}, {500, 799}, {800, 1200}};
    const char *band_names[] = {
        "Low-l (SW plateau)",
        "Rise to 1st peak",
        "1st & 2nd peaks",
        "3rd peak region",
        "Damping tail start",
        "Damping tail"
    };
    for (int i = 0; i < 6; i++) {
        double bp = cmb_bandpower(bands[i][0], bands[i][1], cl, l_max);
        printf("  l=[%d,%d] %-20s: C_l avg = %.3e uK^2\n",
               bands[i][0], bands[i][1], band_names[i], bp);
    }
    printf("\n");

    /* --- 6. Two-point correlation function --- */
    printf("--- Two-Point Correlation Function C(theta) ---\n");
    printf("  %-10s %-15s\n", "theta [deg]", "C(theta) [uK^2]");
    double theta_vals[] = {0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 30.0, 60.0, 90.0, 180.0};
    for (int i = 0; i < 10; i++) {
        double theta_rad = theta_vals[i] * M_PI / 180.0;
        double C = cmb_correlation_function(theta_rad, cl, l_max);
        printf("  %-10.1f %-15.1f\n", theta_vals[i], C * 1e12);
    }
    printf("  Note: Acoustic peak at ~1 deg, zero-crossing at ~1.2 deg\n\n");

    /* --- 7. Cl vs Dl comparison at sample multipoles --- */
    printf("--- Cl vs Dl Comparison ---\n");
    printf("  %-8s %-15s %-15s %-15s\n", "l", "C_l", "D_l", "Ratio");
    int cmp_l[] = {2, 10, 50, 100, 200, 500, 1000, 2000};
    for (int i = 0; i < 8; i++) {
        int l = cmp_l[i];
        double Cl_val = cl[l];
        double Dl_val = cl_to_dl(l, Cl_val);
        printf("  %-8d %-15.3e %-15.3e %-15.1f\n",
               l, Cl_val, Dl_val, Dl_val / (Cl_val > 0 ? Cl_val : 1.0));
    }
    printf("  (D_l is roughly flat at low l due to scale invariance)\n");

    free(cl);
    printf("\n============================================\n");
    printf("  Power Spectrum Analysis Complete\n");
    printf("============================================\n");
    return 0;
}
