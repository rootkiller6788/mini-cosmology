/**
 * @file example_cmb_blackbody.c
 * @brief Example: CMB Blackbody Spectrum Analysis
 *
 * Demonstrates:
 *   - Planck spectral radiance computation
 *   - Wien displacement law verification
 *   - Rayleigh-Jeans and Wien tail comparisons
 *   - Energy density and photon number density
 *   - SZ spectral distortion function
 *
 * Build: gcc -I../include -o example_cmb_blackbody example_cmb_blackbody.c
 *        ../src/cmb_core.c -lm
 *
 * Knowledge: L1 (BB spectrum), L4 (Planck & Wien laws), L2 (SZ effect)
 */
#include <stdio.h>
#include <math.h>
#include "cmb_core.h"

int main(void) {
    printf("============================================\n");
    printf("  CMB Blackbody Spectrum Analysis\n");
    printf("  T0 = %.4f K  (Fixsen 2009, COBE/FIRAS)\n", CMB_T0);
    printf("============================================\n\n");

    /* --- 1. Temperature components --- */
    CMBTemperature temp;
    cmb_temperature_init(&temp);
    printf("--- CMB Temperature Components ---\n");
    printf("  Monopole:   T0 = %.4f K\n", temp.T0);
    printf("  Dipole:     DT = %.3f mK  (l=%.1f, b=%.1f)\n",
           temp.dipole_amp * 1e3, temp.dipole_l, temp.dipole_b);
    printf("  Primordial: RMS ~ %.0f uK (on 10 deg scale)\n\n", temp.rms);

    /* --- 2. Planck Spectrum --- */
    printf("--- Planck Spectrum at Peak Frequencies ---\n");
    double nu_peak_I = cmb_wien_peak_frequency(CMB_T0);
    double lambda_peak = cmb_wien_peak_wavelength(CMB_T0);
    printf("  I_nu peak:  nu = %.1f GHz\n", nu_peak_I * 1e-9);
    printf("  I_lambda peak: lambda = %.3f mm\n", lambda_peak * 1e3);

    double I_peak = cmb_spectral_radiance(nu_peak_I, CMB_T0);
    printf("  I_nu(peak) = %.3e W/(m2 sr Hz)\n\n", I_peak);

    /* --- 3. Selected Frequency Points --- */
    printf("--- Spectral Radiance at Key Frequencies ---\n");
    printf("  %-15s %-15s %-15s %-15s\n",
           "Frequency", "I_nu [SI]", "T_b [K]", "Regime");
    double freqs[] = {1e8, 3e10, 1.6e11, 2.17e11, 1e12, 1e13};
    const char *labels[] = {
        "100 MHz", "30 GHz", "160 GHz (peak)",
        "217 GHz (SZ)", "1 THz", "10 THz"
    };
    for (int i = 0; i < 6; i++) {
        double I = cmb_spectral_radiance(freqs[i], CMB_T0);
        double Tb = cmb_brightness_temperature(freqs[i], I);
        const char *regime;
        double x = cmb_dimensionless_frequency(freqs[i], CMB_T0);
        if (x < 0.1) regime = "Rayleigh-Jeans";
        else if (x > 5.0) regime = "Wien tail";
        else regime = "Peak region";
        printf("  %-15s %-15.3e %-15.2f %-15s\n",
               labels[i], I, Tb, regime);
    }
    printf("\n");

    /* --- 4. Limits Comparison --- */
    printf("--- Planck vs Approximations ---\n");
    printf("  %-10s %-15s %-15s %-15s\n", "nu [GHz]", "Planck", "R-J", "Wien");
    double test_nus[] = {1.0, 30.0, 100.0, 300.0, 1000.0, 3000.0};
    for (int i = 0; i < 6; i++) {
        double nu = test_nus[i] * 1e9;
        double Ip = cmb_spectral_radiance(nu, CMB_T0);
        double Irj = cmb_rayleigh_jeans_limit(nu, CMB_T0);
        double Iw = cmb_wien_tail_limit(nu, CMB_T0);
        printf("  %-10.0f %-15.3e %-15.3e %-15.3e\n",
               test_nus[i], Ip, Irj, Iw);
    }
    printf("  Note: RJ matches at low nu; Wien matches at high nu.\n\n");

    /* --- 5. Energy Budget --- */
    printf("--- CMB Energy Budget ---\n");
    double u_tot = cmb_total_energy_density(CMB_T0);
    double n_gamma = cmb_photon_number_density(CMB_T0);
    double entropy = cmb_entropy_density(CMB_T0);
    printf("  Total energy density:  %.3e J/m3\n", u_tot);
    printf("  Total energy density:  %.4f eV/cm3\n", u_tot / CMB_EV_TO_J * 1e-6);
    printf("  Photon number density: %.3e m-3 = %.1f cm-3\n",
           n_gamma, n_gamma * 1e-6);
    printf("  Entropy density:       %.3e J/K/m3\n", entropy);
    printf("  Photon-to-baryon ratio (est): ~%.1e\n\n",
           cmb_photon_baryon_ratio(0.0224));

    /* --- 6. SZ Effect --- */
    printf("--- Sunyaev-Zel'dovich Effect ---\n");
    printf("  SZ g(x) function:\n");
    double sz_nus[] = {3e10, 1e11, 2.17e11, 3e11, 5e11};
    for (int i = 0; i < 5; i++) {
        double gx = cmb_sz_spectral_function(sz_nus[i], CMB_T0);
        printf("    nu = %.0f GHz:  g(x) = %+7.3f\n", sz_nus[i]*1e-9, gx);
    }
    printf("  (g<0 = intensity decrement; g>0 = increment; zero at ~217 GHz)\n");
    printf("  Typical cluster y-parameter: T_e=1e8 K, n_e=1e3 m-3, L=1 Mpc\n");
    double y = cmb_sz_y_parameter(1e8, 1e3, 1.0 * CMB_MPC_TO_M);
    printf("    y = %.3e\n\n", y);

    /* --- 7. Temperature Evolution --- */
    printf("--- CMB Temperature History ---\n");
    double z_vals[] = {0.0, 1.0, 10.0, 100.0, CMB_Z_REC, CMB_Z_EQ};
    const char *z_labels[] = {
        "Today", "z=1", "z=10 (post-reion)",
        "z=100", "z=1090 (LSS)", "z=3400 (eq)"
    };
    for (int i = 0; i < 6; i++) {
        double Tz = cmb_temperature_at_redshift(z_vals[i]);
        printf("  %-25s: T = %8.1f K\n", z_labels[i], Tz);
    }
    printf("\n  At recombination: T ~ 3000 K (hydrogen ionization threshold)\n");

    printf("============================================\n");
    printf("  CMB Blackbody Analysis Complete\n");
    printf("============================================\n");
    return 0;
}
