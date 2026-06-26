/* ============================================================================
 * example_hubble_diagram.c - Hubble Diagram: Distance Modulus vs Redshift
 * ============================================================================
 *
 * L6 Canonical System: The Hubble diagram is the foundational observational
 * test of cosmic expansion. This example computes mu(z) for a grid of
 * redshifts, comparing flat LCDM with Einstein-de Sitter.
 *
 * Knowledge: L1-L6 (distance ladder, Friedmann eq, acceleration)
 *
 * Reference: Hubble (1929), Riess+ (1998), Perlmutter+ (1999)
 * ============================================================================ */

#include "cosmology.h"
#include "distance_measures.h"
#include "large_scale_structure.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("\n");
    printf("============================================================\n");
    printf("  Hubble Diagram: Distance Modulus mu(z) vs Redshift\n");
    printf("  Comparing Flat LCDM vs Einstein-de Sitter Universes\n");
    printf("============================================================\n\n");

    CosmoParams p_lcdm = cosmo_params_planck2018();
    CosmoParams p_edS  = cosmo_params_edS();

    /* Print cosmological parameters */
    printf("--- Cosmological Parameters ---\n");
    printf("  Flat LCDM (Planck 2018):  H0=%.1f  Omega_m=%.3f  Omega_L=%.3f\n",
           p_lcdm.H0, p_lcdm.Omega_m, p_lcdm.Omega_lambda);
    printf("  Einstein-de Sitter:       H0=%.1f  Omega_m=%.3f  Omega_L=%.3f\n",
           p_edS.H0, p_edS.Omega_m, p_edS.Omega_lambda);

    printf("\n--- Derived Quantities ---\n");
    printf("  Hubble distance (LCDM):  DH = %.1f Mpc\n", cosmo_hubble_distance(&p_lcdm));
    printf("  Hubble time (LCDM):       tH = %.2f Gyr\n", cosmo_hubble_time(&p_lcdm));
    printf("  Age of universe (LCDM):    t0 = %.2f Gyr\n", cosmo_age_at_z(&p_lcdm, 0.0));
    printf("  Acceleration transition: z_acc = %.2f\n",
           cosmo_acceleration_transition_z(&p_lcdm));

    /* Compute Hubble diagram at selected redshifts */
    double z_values[] = {0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0};
    int n_z = sizeof(z_values) / sizeof(z_values[0]);

    printf("\n--- Hubble Diagram ---\n");
    printf("  %6s  %10s  %10s  %10s  %10s  %10s\n",
           "z", "dL(Mpc)", "dA(Mpc)", "mu(LCDM)", "mu(EdS)", "Delta_mu");
    printf("  ------  ----------  ----------  ----------  ----------  ----------\n");

    for (int i = 0; i < n_z; i++) {
        double z = z_values[i];
        CosmoDistance d_lcdm = cosmo_all_distances(&p_lcdm, z);
        double mu_edS = cosmo_distance_modulus(&p_edS, z);

        double delta_mu = d_lcdm.distance_modulus - mu_edS;

        printf("  %6.2f  %10.1f  %10.1f  %10.2f  %10.2f  %+10.3f\n",
               z, d_lcdm.luminosity, d_lcdm.angular_diameter,
               d_lcdm.distance_modulus, mu_edS, delta_mu);
    }

    /* Verify Etherington reciprocity */
    printf("\n--- Etherington Reciprocity Test ---\n");
    printf("  dL = (1+z)^2 * dA must hold in any metric gravity theory.\n");
    for (int i = 0; i < n_z; i++) {
        double z = z_values[i];
        double err = dm_etherington_test(&p_lcdm, z);
        printf("  z=%.2f: |dL - (1+z)^2*dA| / dL = %.2e\n", z, err);
    }

    /* Hubble constant from low-z fit */
    printf("\n--- Measuring H0 from the Low-z Hubble Diagram ---\n");
    double z_low[] = {0.01, 0.02, 0.03, 0.04, 0.05};
    double mu_low[5];
    for (int i = 0; i < 5; i++) {
        mu_low[i] = cosmo_distance_modulus(&p_lcdm, z_low[i]);
    }
    double H0_fit = dm_fit_h0_from_hubble_diagram(z_low, mu_low, 5);
    printf("  Fitted H0 = %.1f km/s/Mpc (input H0 = %.1f)\n", H0_fit, p_lcdm.H0);

    /* Growth of structure */
    printf("\n--- Structure Growth ---\n");
    printf("  %6s  %10s  %10s  %10s  %10s\n",
           "z", "D(z)", "f(z)", "Om(z)", "q(z)");
    printf("  ------  ----------  ----------  ----------  ----------\n");
    double z_growth[] = {0.0, 0.5, 1.0, 2.0, 3.0};
    for (int i = 0; i < 5; i++) {
        double z = z_growth[i];
        double D = cosmo_growth_factor_D(&p_lcdm, z);
        double f = cosmo_growth_rate_f(&p_lcdm, z);
        double Om_z = cosmo_omega_mz(&p_lcdm, z);
        double q = cosmo_deceleration_parameter(&p_lcdm, z);
        printf("  %6.1f  %10.4f  %10.4f  %10.4f  %10.4f\n", z, D, f, Om_z, q);
    }

    /* Horizon scales */
    printf("\n--- Horizon Scales ---\n");
    double z_horiz[] = {0.0, 1.0, 3.0, 10.0};
    for (int i = 0; i < 4; i++) {
        double z = z_horiz[i];
        double chi_p = dm_particle_horizon(&p_lcdm, z);
        double eta = dm_conformal_time(&p_lcdm, z);
        printf("  z=%.1f: particle horizon = %.0f Mpc, conformal time = %.0f Mpc\n",
               z, chi_p, eta);
    }

    /* CMB distance */
    double z_cmb = 1090.0;
    double dA_cmb = cosmo_angular_diameter_distance(&p_lcdm, z_cmb);
    printf("\n--- CMB Last Scattering Surface ---\n");
    printf("  z_rec = %.0f\n", z_cmb);
    printf("  D_A(z_rec) = %.1f Mpc (angular diameter distance)\n", dA_cmb);
    printf("  chi(z_rec) = %.0f Mpc (comoving distance)\n",
           cosmo_comoving_distance(&p_lcdm, z_cmb));
    printf("  Sound horizon r_d = %.1f Mpc\n",
           lss_sound_horizon_drag(&p_lcdm));
    double l_A = M_PI * dA_cmb / lss_sound_horizon_drag(&p_lcdm);
    printf("  Acoustic scale l_A = %.0f (first peak at l ~ %.0f)\n", l_A, l_A);

    printf("\n============================================================\n");
    printf("  Hubble diagram construction complete.\n");
    printf("============================================================\n\n");

    return 0;
}
