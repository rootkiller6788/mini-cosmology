/**
 * @file example_cosmology.c
 * @brief Example: LCDM Cosmological Distances and Times
 *
 * Demonstrates:
 *   - H(z), E(z) evolution
 *   - All distance measures (comoving, angular, luminosity, DM)
 *   - Cosmological times (age, lookback, conformal time)
 *   - Recombination parameters
 *   - Acoustic scale and shift parameter
 *   - Volume element for surveys
 *
 * Build: gcc -I../include -o example_cosmology example_cosmology.c
 *        ../src/cmb_cosmology.c ../src/cmb_transfer.c ../src/cmb_core.c -lm
 *
 * Knowledge: L1(distances), L2(Friedmann), L6(LCDM cosmology)
 */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "cmb_cosmology.h"
#include "cmb_core.h"

int main(void) {
    printf("============================================\n");
    printf("  LCDM Cosmological Distance Analysis\n");
    printf("  Planck 2018: H0=%.1f, Om=%.3f, OL=%.3f\n",
           67.4, 0.315, 0.685);
    printf("============================================\n\n");

    CosmologicalParams cp;
    cmb_cosmology_init_planck2018(&cp);

    /* --- 1. Hubble Parameter History --- */
    printf("--- Hubble Parameter H(z) ---\n");
    printf("  %-10s %-15s %-15s %-15s\n", "z", "H(z) [km/s/Mpc]", "E(z)", "t_age [Gyr]");
    double z_vals[] = {0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 100.0, 
                       (double)CMB_Z_REC, (double)CMB_Z_EQ};
    const char *z_names[] = {
        "Today", "z=0.5", "z=1", "z=2", "z=5", "z=10", "z=100",
        "z_rec", "z_eq"
    };
    for (int i = 0; i < 9; i++) {
        double Hz = cmb_hubble_z(z_vals[i], &cp);
        double Ez = cmb_efunc(z_vals[i], &cp);
        double age = cmb_age_at_z(z_vals[i], &cp, 500);
        printf("  %-10s %-15.1f %-15.3f %-15.3f\n",
               z_names[i], Hz, Ez, age);
    }
    printf("\n");

    /* --- 2. Distance Measures --- */
    printf("--- Distance Measures vs Redshift ---\n");
    printf("  %-10s %-12s %-12s %-12s %-12s %-12s\n",
           "z", "chi [Mpc]", "D_A [Mpc]", "D_L [Mpc]", "D_L [Gly]", "mu [mag]");
    int n_int = 200;
    double z_dist[] = {0.01, 0.05, 0.1, 0.5, 1.0, 2.0, 5.0, 
                       (double)CMB_Z_REC};
    for (int i = 0; i < 8; i++) {
        double chi = cmb_comoving_distance(z_dist[i], &cp, n_int);
        double DA = cmb_angular_diameter_distance(z_dist[i], &cp, n_int);
        double DL = cmb_luminosity_distance(z_dist[i], &cp, n_int);
        double mu = cmb_distance_modulus(z_dist[i], &cp, n_int);
        double DL_Gly = DL * 3.26156e-3;  /* Mpc -> Gly */
        printf("  %-10.3f %-12.1f %-12.3f %-12.1f %-12.3f %-12.3f\n",
               z_dist[i], chi, DA, DL, DL_Gly, mu);
    }
    printf("\n");

    /* --- 3. Angular Diameter Distance Turnover --- */
    printf("--- D_A(z) Turnover (characteristic of expanding universe) ---\n");
    printf("  D_A increases, peaks, then decreases at high z.\n");
    printf("  %-10s %-12s\n", "z", "D_A [Mpc]");
    double da_z[] = {0.1, 0.5, 1.0, 1.5, 1.6, 1.7, 2.0, 3.0, 5.0, 10.0};
    double da_max = 0.0, z_max = 0.0;
    for (int i = 0; i < 10; i++) {
        double DA = cmb_angular_diameter_distance(da_z[i], &cp, n_int);
        printf("  %-10.1f %-12.2f\n", da_z[i], DA);
        if (DA > da_max) { da_max = DA; z_max = da_z[i]; }
    }
    printf("  Peak D_A ? %.1f Mpc at z ? %.1f\n", da_max, z_max);
    printf("  (D_A turnover is a key test of dark energy)\n\n");

    /* --- 4. Cosmological Times --- */
    printf("--- Cosmological Times ---\n");
    printf("  Age of universe today:    %.2f Gyr\n", cmb_age_today(&cp, 500));
    printf("  Hubble time (1/H0):       %.2f Gyr\n", cmb_hubble_time(cp.H0));
    
    double t_rec = cmb_time_to_recombination(&cp);
    printf("  Time to recombination:    %.0f kyr\n", t_rec);
    
    double lb_CMB = cmb_lookback_time(CMB_Z_REC, &cp, 1000);
    printf("  Lookback to LSS:          %.3f Gyr\n", lb_CMB);
    
    double eta0 = cmb_conformal_time(0.0, &cp, 500);
    printf("  Conformal time today:     %.0f Mpc (particle horizon)\n", eta0);
    printf("\n");

    /* --- 5. Recombination Epoch --- */
    printf("--- Recombination Epoch ---\n");
    double omh2 = cmb_omega_m_h2(&cp);
    double obh2 = cmb_omega_b_h2(&cp);
    printf("  Omega_m*h^2 = %.4f\n", omh2);
    printf("  Omega_b*h^2 = %.4f\n", obh2);
    double z_rec_fit = cmb_z_recombination(obh2, omh2);
    double z_drag_fit = cmb_z_drag(obh2, omh2);
    printf("  z_recombination (fit):  %.1f  (Planck: 1089.9)\n", z_rec_fit);
    printf("  z_baryon_drag (fit):    %.1f  (Planck: 1059.9)\n", z_drag_fit);
    double z_eq = cmb_z_equality(&cp);
    printf("  z_matter-radiation_eq:  %.1f\n", z_eq);
    printf("\n");

    /* --- 6. CMB Observables --- */
    printf("--- CMB Distance Observables ---\n");
    double theta_s = cmb_acoustic_scale(&cp, n_int);
    printf("  100*theta_* = %.4f  (Planck: 1.0411)\n", theta_s * 100.0);
    printf("  theta_* = %.6f rad = %.4f deg\n", theta_s, theta_s * 180.0 / M_PI);
    
    double l_A = cmb_acoustic_peak_scale(&cp, n_int);
    printf("  l_A = pi/theta_* = %.1f\n", l_A);
    printf("  Peak spacing: l_m ? m * %.0f\n", l_A);
    
    double R = cmb_shift_parameter(&cp, n_int);
    printf("  Shift parameter R = %.4f  (Planck: 1.7493)\n", R);
    
    double DA_lss = cmb_distance_to_lss(&cp, n_int);
    printf("  D_A(z_rec) = %.2f Mpc\n", DA_lss);
    
    double r_s = cmb_sound_horizon_lss(&cp);
    printf("  Sound horizon r_s = %.1f Mpc\n", r_s);
    printf("\n");

    /* --- 7. Survey Volume --- */
    printf("--- Survey Volume Element ---\n");
    printf("  %-10s %-20s\n", "z", "dV/dz/dOmega [Gpc^3/sr]");
    double sv_z[] = {0.1, 0.5, 1.0, 2.0, 3.0, 5.0};
    for (int i = 0; i < 6; i++) {
        double dV = cmb_differential_comoving_volume(sv_z[i], &cp);
        printf("  %-10.1f %-20.3f\n", sv_z[i], dV * 1e-9);
    }
    printf("  (DESI survey: ~14,000 deg^2 to z~1.6, vol ~20 Gpc^3)\n\n");

    printf("============================================\n");
    printf("  Cosmology Analysis Complete\n");
    printf("============================================\n");
    return 0;
}
