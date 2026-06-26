
/**
 * @file example_rsd_bao.c
 * @brief Example: Redshift-Space Distortions and BAO distance measurements.
 *
 * Demonstrates:
 *   - Kaiser RSD multipole moments
 *   - BAO dilation scale D_V(z)/r_drag
 *   - Alcock-Paczynski distortion factors
 *   - Cosmological distances
 */
#include <stdio.h>
#include <math.h>
#include "../include/lss_core.h"
#include "../include/lss_correlation.h"
#include "../include/lss_models.h"

int main(void) {
    CosmologicalParameters cp = lss_params_planck2018();
    double A_s = 2.1e-9;

    printf("# Redshift-Space Distortions and BAO Distances\n");
    printf("# Cosmology: Planck 2018 LCDM\n\n");

    /* --- RSD multipoles --- */
    printf("## RSD Multipole Moments (k=0.1 h/Mpc, beta=0.5)\n");
    printf("# %16s %16s %16s %16s\n",
           "P_r(k)", "P_0(k)", "P_2(k)", "P_4(k)");

    double k_test = 0.1;
    double beta_test = 0.5;
    double Pr = lss_power_spectrum(&cp, k_test, 0.0, A_s);
    double P0 = lss_rsd_monopole(&cp, k_test, 0.0, A_s, beta_test);
    double P2 = lss_rsd_quadrupole(&cp, k_test, 0.0, A_s, beta_test);
    double P4 = lss_rsd_hexadecapole(&cp, k_test, 0.0, A_s, beta_test);

    printf("  %16.6e %16.6e %16.6e %16.6e\n", Pr, P0, P2, P4);
    printf("# Ratio P_0/P_r = %.6f (theory: 1+2*beta/3+beta^2/5 = %.6f)\n",
           P0/Pr, 1.0 + 2.0*beta_test/3.0 + beta_test*beta_test/5.0);

    /* --- RSD with nonlinear damping --- */
    printf("\n## Nonlinear RSD Damping (k=0.3 h/Mpc, mu=0.8, sigma_v=400 km/s)\n");
    double Ps_kaiser = lss_rsd_power_spectrum(&cp, 0.3, 0.8, 0.0, A_s, beta_test);
    double Ps_gauss = lss_rsd_dispersion_model(&cp, 0.3, 0.8, 0.0, A_s, beta_test, 400.0);
    double Ps_lorentz = lss_rsd_lorentzian_model(&cp, 0.3, 0.8, 0.0, A_s, beta_test, 400.0);
    printf("# Kaiser only:         %.6e\n", Ps_kaiser);
    printf("# Gaussian damping:    %.6e\n", Ps_gauss);
    printf("# Lorentzian damping:  %.6e\n", Ps_lorentz);

    /* --- BAO Distances --- */
    printf("\n## BAO Distance Measurements\n");
    printf("# %6s %12s %12s %12s %12s %12s\n",
           "z", "D_M[Mpc/h]", "D_H[Mpc/h]", "D_V[Mpc/h]",
           "D_V/r_d", "F_AP");

    double z_vals[] = {0.1, 0.35, 0.57, 1.0};
    for (int i = 0; i < 4; i++) {
        double z = z_vals[i];
        double D_M = lss_transverse_comoving_distance(&cp, z);
        double D_H = lss_hubble_distance(&cp, z);
        double D_V = lss_dilation_volume(&cp, z);
        double r_d = lss_sound_horizon_drag(&cp);
        double D_V_over_rd = lss_bao_dilation_scale(&cp, z, r_d);
        double F_AP = lss_alcock_paczynski_F(&cp, z);

        printf("  %6.2f %12.2f %12.2f %12.2f %12.4f %12.4f\n",
               z, D_M, D_H, D_V, D_V_over_rd, F_AP);
    }

    /* --- Sound Horizon --- */
    double r_drag = lss_sound_horizon_drag(&cp);
    printf("\n# Sound horizon at drag epoch: r_drag = %.2f Mpc/h\n", r_drag);
    printf("# (Planck 2018 value: ~147 Mpc)\n");

    /* --- Age --- */
    printf("\n# Age of universe: %.4f Gyr\n", lss_age_of_universe(&cp));
    printf("# Lookback time to z=1: %.4f Gyr\n", lss_lookback_time(&cp, 1.0));
    printf("# z_eq (matter-radiation): %.2f\n", lss_z_eq(&cp));
    printf("# z_acc (acceleration onset): %.4f\n", lss_z_acc(&cp));

    return 0;
}
