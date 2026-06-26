/* ============================================================================
 * example_lensing.c - Gravitational Lensing: Einstein Rings and SZ Effect
 * ============================================================================
 *
 * L6 Canonical System: Demonstrates strong lensing by galaxies and clusters,
 * including Einstein radii for point mass and SIS lenses, lens equation
 * solutions, and the Sunyaev-Zel'dovich effect for galaxy clusters.
 *
 * Knowledge: L1-L7 (GR deflection, lens geometry, SZ effect, survey forecasts)
 *
 * Reference: Bartelmann & Schneider (2001), Sunyaev & Zel'dovich (1980)
 * ============================================================================ */

#include "cosmology.h"
#include "lensing.h"
#include "cmb_sz.h"
#include "large_scale_structure.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("\n");
    printf("============================================================\n");
    printf("  Gravitational Lensing & SZ Effect in Cosmology\n");
    printf("============================================================\n\n");

    CosmoParams p_lcdm = cosmo_params_planck2018();

    /* ================================================================
     * Part 1: Strong Lensing by Galaxies
     * ================================================================ */

    printf("--- Part 1: Strong Lensing by Galaxies ---\n\n");

    /* A typical galaxy lens:
     * Lens at z_L = 0.5, source at z_S = 2.0
     * Galaxy mass ~ 10^12 M_sun, velocity dispersion ~ 250 km/s */
    double z_L = 0.5, z_S = 2.0;
    LensSystem ls = lens_init(&p_lcdm, z_L, z_S);

    printf("  Lens system geometry:\n");
    printf("    z_lens   = %.2f\n", ls.z_lens);
    printf("    z_source = %.2f\n", ls.z_source);
    printf("    D_l      = %.1f Mpc\n", ls.D_l);
    printf("    D_s      = %.1f Mpc\n", ls.D_s);
    printf("    D_ls     = %.1f Mpc\n", ls.D_ls);

    /* Einstein radius for point mass */
    double M_lens = 1e12;  /* 10^12 M_sun galaxy */
    double theta_E_pt = lens_einstein_radius_point_mass(M_lens, ls.D_l, ls.D_s, ls.D_ls);
    printf("\n  Point mass lens (M = 1e12 M_sun):\n");
    printf("    Einstein radius theta_E = %.3f arcsec\n", theta_E_pt);

    /* Einstein radius for SIS */
    double sigma_v = 250.0;  /* km/s */
    double theta_E_sis = lens_einstein_radius_sis(sigma_v, ls.D_l, ls.D_s, ls.D_ls);
    printf("\n  SIS lens (sigma_v = %.0f km/s):\n", sigma_v);
    printf("    Einstein radius theta_E = %.3f arcsec\n", theta_E_sis);

    /* Critical surface density */
    double Sigma_crit = lens_sigma_crit(ls.D_l, ls.D_s, ls.D_ls);
    printf("\n  Critical surface density:\n");
    printf("    Sigma_crit = %.3e M_sun/Mpc^2\n", Sigma_crit);

    /* Lens equation solutions */
    double beta_values[] = {0.0, 0.3, 0.7, 1.0, 1.5};
    int n_beta = sizeof(beta_values) / sizeof(beta_values[0]);
    double theta_E_ref = theta_E_sis;

    printf("\n  Lens equation solutions (SIS, theta_E = %.3f arcsec):\n", theta_E_ref);
    printf("  %8s  %12s  %12s  %6s\n", "beta", "theta_+", "theta_-", "N_img");
    printf("  --------  ------------  ------------  ------\n");

    for (int i = 0; i < n_beta; i++) {
        double beta = beta_values[i];
        double theta1, theta2;
        int n_img = lens_solve_sis(beta, theta_E_ref, &theta1, &theta2);
        printf("  %8.3f  %12.3f  %12.3f  %6d\n", beta, theta1, theta2, n_img);
    }

    /* Time delay */
    ls.sigma_v = sigma_v;
    ls.mass = M_lens;
    double dt_days = lens_time_delay_sis(&ls, 0.3, theta_E_sis);
    printf("\n  Time delay (beta=0.3 arcsec):\n");
    printf("    Delta_t = %.2f days\n", dt_days);

    /* ================================================================
     * Part 2: Magnification and Shear
     * ================================================================ */

    printf("\n--- Part 2: Convergence, Shear, and Magnification ---\n\n");

    /* Example: an NFW halo at R=100 kpc */
    double R_kpc = 100.0;
    double R_Mpc = R_kpc / 1000.0;
    double M_200 = 1e14;
    double c_200 = 5.0;
    double kappa = lens_nfw_convergence(R_Mpc, M_200, c_200, Sigma_crit);
    printf("  NFW halo (M_200=1e14 M_sun, R=%.0f kpc):\n", R_kpc);
    printf("    convergence kappa = %.3e\n", kappa);

    /* Magnification for various (kappa, gamma) */
    double kappa_vals[] = {0.1, 0.3, 0.5, 0.7};
    double gamma_vals[] = {0.05, 0.15, 0.3, 0.5};
    printf("\n  Magnification mu = 1/[(1-kappa)^2 - gamma^2]:\n");
    printf("  %8s  %8s  %12s\n", "kappa", "gamma", "mu");
    printf("  --------  --------  ------------\n");
    for (int i = 0; i < 4; i++) {
        double mu = lens_magnification(kappa_vals[i], gamma_vals[i]);
        printf("  %8.3f  %8.3f  %12.3f\n", kappa_vals[i], gamma_vals[i], mu);
    }

    /* Galaxy-galaxy lensing */
    printf("\n  Galaxy-galaxy lensing (tangential shear):\n");
    double R_proj[] = {0.05, 0.1, 0.2, 0.5, 1.0};
    printf("  %10s  %12s\n", "R(Mpc)", "gamma_t");
    printf("  ----------  ------------\n");
    for (int i = 0; i < 5; i++) {
        double gt = lens_galaxy_galaxy_shear(&p_lcdm, R_proj[i], 1e12);
        printf("  %10.2f  %12.3e\n", R_proj[i], gt);
    }

    /* ================================================================
     * Part 3: Sunyaev-Zel'dovich Effect
     * ================================================================ */

    printf("\n--- Part 3: Sunyaev-Zel'dovich Effect ---\n\n");

    /* Typical cluster parameters */
    double n_e = 1e-3;   /* cm^{-3} */
    double T_e = 5.0;    /* keV */
    double L = 500.0;    /* kpc */
    double y = cmb_sz_compton_y(n_e, T_e, L);
    printf("  Cluster parameters: n_e=%.1e cm^{-3}, T_e=%.1f keV, L=%.0f kpc\n",
           n_e, T_e, L);
    printf("    Compton y-parameter = %.3e\n", y);

    /* SZ spectrum */
    printf("\n  SZ temperature shift Delta_T/T at various frequencies:\n");
    printf("  %10s  %12s\n", "nu(GHz)", "Delta_T/T");
    printf("  ----------  ------------\n");
    double nu_vals[] = {30.0, 90.0, 150.0, 218.0, 270.0, 350.0};
    int n_nu = sizeof(nu_vals) / sizeof(nu_vals[0]);
    for (int i = 0; i < n_nu; i++) {
        double dT = cmb_sz_temperature_shift(y, nu_vals[i], p_lcdm.T_cmb);
        printf("  %10.1f  %12.3e\n", nu_vals[i], dT);
    }

    /* Integrated Y for cluster of given mass */
    double M_500 = 6e14;
    double Y_500 = cmb_sz_y_integrated(M_500, 0.2, &p_lcdm);
    printf("\n  Integrated SZ Y-parameter (M_500=%.1e M_sun, z=0.2):\n", M_500);
    printf("    Y_500 = %.3e Mpc^2\n", Y_500);

    /* Kinetic SZ */
    double v_pec = 500.0;  /* km/s */
    double tau_es = 0.01;
    double kSZ = cmb_sz_kinetic_temperature_shift(v_pec, tau_es);
    printf("\n  Kinetic SZ (v=%.0f km/s, tau=%.3f):\n", v_pec, tau_es);
    printf("    Delta_T/T = %.3e\n", kSZ);

    /* CMB properties */
    printf("\n--- Part 4: CMB Basic Properties ---\n\n");
    printf("  CMB temperature today: T_0 = %.5f K\n", p_lcdm.T_cmb);
    printf("  CMB temperature at z=1100: T = %.1f K\n",
           cmb_temperature_z(&p_lcdm, 1100.0));
    printf("  CMB photon density today: n_gamma = %.3e m^{-3}\n",
           cmb_photon_number_density(&p_lcdm, 0.0));
    printf("  CMB energy density today: rho_gamma = %.3e J/m^3\n",
           cmb_energy_density(&p_lcdm, 0.0));

    /* Reionization */
    double tau_re = cmb_optical_depth_reionization(&p_lcdm, 7.7, 1.0);
    printf("  Optical depth to reionization: tau = %.4f\n", tau_re);

    /* Sachs-Wolfe */
    double SW_l10 = cmb_sachs_wolfe_amplitude(&p_lcdm, 10.0);
    printf("  Sachs-Wolfe C_l at l=10: %.3e\n", SW_l10);

    /* Acoustic peaks */
    printf("\n  CMB acoustic peaks:\n");
    for (int n = 1; n <= 4; n++) {
        double l_n = cmb_acoustic_peak_position(&p_lcdm, n);
        printf("    Peak %d: l = %.0f\n", n, l_n);
    }

    printf("\n============================================================\n");
    printf("  Gravitational lensing and SZ analysis complete.\n");
    printf("============================================================\n\n");

    return 0;
}
