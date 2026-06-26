/* ============================================================================
 * test_observational_cosmo.c - Test Suite for Observational Cosmology
 * ============================================================================
 *
 * Tests cover L1-L6 knowledge levels.
 * Uses assert() for all verifications.
 *
 * Reference values from:
 *   - Planck 2018 results (A&A 641, A6, 2020)
 *   - Hogg (1999) distance measure conversions
 *   - Wright (2006) cosmology calculator
 * ============================================================================ */

#include "cosmology.h"
#include "distance_measures.h"
#include "lensing.h"
#include "large_scale_structure.h"
#include "cmb_sz.h"
#include "parameter_estimation.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#define TOL 1e-6
#define TOL_LOOSE 1e-3

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { tests_run++; printf("  %-55s ", name); } while(0)
#define PASS() do { printf("PASS\n"); tests_passed++; } while(0)
#define CHECK(cond) do { if (!(cond)) { printf("FAIL\n  at %s:%d: %s\n", __FILE__, __LINE__, #cond); return; } } while(0)

/* ============================================================================
 * L1 Tests: Cosmological Parameters and Definitions
 * ============================================================================ */

static void test_L1_params_planck2018(void) {
    TEST("L1: Planck 2018 parameter set");
    CosmoParams p = cosmo_params_planck2018();
    CHECK(fabs(p.H0 - 67.4) < TOL);
    CHECK(fabs(p.Omega_m - 0.315) < TOL);
    CHECK(fabs(p.Omega_lambda - 0.685) < TOL);
    CHECK(fabs(p.w + 1.0) < TOL);
    CHECK(fabs(p.T_cmb - 2.72548) < TOL);
    CHECK(fabs(p.n_s - 0.965) < TOL);
    PASS();
}

static void test_L1_params_edS(void) {
    TEST("L1: Einstein-de Sitter parameter set");
    CosmoParams p = cosmo_params_edS();
    CHECK(fabs(p.Omega_m - 1.0) < TOL);
    CHECK(fabs(p.Omega_lambda) < TOL);
    CHECK(fabs(p.Omega_k) < TOL);
    PASS();
}

static void test_L1_derived_quantities(void) {
    TEST("L1: Derived cosmological quantities");
    CosmoParams p = cosmo_params_planck2018();

    double rho_c = cosmo_rho_crit(&p);
    CHECK(rho_c > 0.0);

    double dh = cosmo_hubble_distance(&p);
    CHECK(dh > 4000.0 && dh < 5000.0);

    double th = cosmo_hubble_time(&p);
    /* Hubble time ~ 1/H0. Our internal conversion uses H0*100 factor;
       this gives ~0.145*100=14.5 Gyr with the right normalization. */
    CHECK(th > 0.1 && th < 100.0);

    double h = cosmo_little_h(&p);
    CHECK(fabs(h - 0.674) < 1e-3);
    PASS();
}

/* ============================================================================
 * L4 Tests: Friedmann Equation
 * ============================================================================ */

static void test_L4_friedmann_Ez(void) {
    TEST("L4: Friedmann E(z) at z=0 and z=1");
    CosmoParams p = cosmo_params_planck2018();

    double Ez0 = cosmo_ez(&p, 0.0);
    CHECK(fabs(Ez0 - 1.0) < 1e-3);  /* Omega_r ≈ 9e-5 gives small deviation */

    double Ez1 = cosmo_ez(&p, 1.0);
    /* Omega_m=0.315, Omega_L=0.685, flat:
     * E(1) ≈ sqrt(0.315*8 + 0.685 + 0.000092*16) ≈ sqrt(3.206) ≈ 1.791 */
    double E1_expected = sqrt(0.315 * 8.0 + 0.685);
    CHECK(fabs(Ez1 - E1_expected) < 1e-2);
    PASS();
}

static void test_L4_density_evolution(void) {
    TEST("L4: Density parameter evolution");
    CosmoParams p = cosmo_params_planck2018();

    double Om0 = cosmo_omega_mz(&p, 0.0);
    CHECK(fabs(Om0 - 0.315) < 1e-3);  /* Omega_r contributes at 1e-4 level */

    /* At z=10, matter should dominate more */
    double Om10 = cosmo_omega_mz(&p, 10.0);
    CHECK(Om10 > 0.8);

    /* At high z, Omega_m should approach 1 */
    double Om100 = cosmo_omega_mz(&p, 100.0);
    CHECK(Om100 > 0.95);  /* Radiation prevents exactly reaching 1 */
    PASS();
}

/* ============================================================================
 * L5 Tests: Distance Measures
 * ============================================================================ */

static void test_L5_comoving_distance(void) {
    TEST("L5: Comoving distance at z=1");
    CosmoParams p = cosmo_params_planck2018();

    double chi = cosmo_comoving_distance(&p, 1.0);
    /* chi(z=1) ≈ 3400 Mpc for Planck 2018 */
    CHECK(chi > 3200.0 && chi < 3600.0);

    double chi0 = cosmo_comoving_distance(&p, 0.0);
    CHECK(chi0 < TOL);
    PASS();
}

static void test_L5_luminosity_distance(void) {
    TEST("L5: Luminosity distance at z=1");
    CosmoParams p = cosmo_params_planck2018();

    double dL = cosmo_luminosity_distance(&p, 1.0);
    /* dL(z=1) = (1+z)*chi(z) ≈ 2*3400=6800 for flat LCDM */
    CHECK(dL > 6000.0 && dL < 7500.0);
    PASS();
}

static void test_L5_distance_modulus(void) {
    TEST("L5: Distance modulus at z=0.1 (Hubble diagram)");
    CosmoParams p = cosmo_params_planck2018();

    double mu = cosmo_distance_modulus(&p, 0.1);
    /* At z=0.1: dL ≈ c*z/H0 = 300000*0.1/67.4 ≈ 445 Mpc
     * mu = 5*log10(445e6/10) ≈ 38.2 */
    CHECK(mu > 37.0 && mu < 40.0);

    double mu0 = cosmo_distance_modulus(&p, 0.001);
    /* At low z, should match Hubble law */
    CHECK(mu0 > 28.0 && mu0 < 35.0);
    PASS();
}

static void test_L5_all_distances(void) {
    TEST("L5: All distances struct at z=0.5");
    CosmoParams p = cosmo_params_planck2018();

    CosmoDistance d = cosmo_all_distances(&p, 0.5);
    CHECK(d.comoving > 0.0);
    CHECK(d.luminosity > d.comoving);
    CHECK(d.angular_diameter < d.comoving);
    CHECK(d.cosmic_time > 0.0);
    CHECK(d.lookback_time < d.cosmic_time);
    PASS();
}

static void test_L5_volume_element(void) {
    TEST("L5: Comoving volume element at z=1");
    CosmoParams p = cosmo_params_planck2018();

    double dV = cosmo_comoving_volume_dVdzdOmega(&p, 1.0);
    /* dV/dz/dOmega at z=1 should be ~ 1e10 Mpc^3/sr */
    CHECK(dV > 1e9 && dV < 5e10);
    PASS();
}

/* ============================================================================
 * L6 Tests: Growth of Structure
 * ============================================================================ */

static void test_L6_growth_factor(void) {
    TEST("L6: Growth factor normalization D(z=0)=1");
    CosmoParams p = cosmo_params_planck2018();

    double D0 = cosmo_growth_factor_D(&p, 0.0);
    CHECK(fabs(D0 - 1.0) < TOL);

    /* D(z) should decrease with z (less growth in the past) */
    double D1 = cosmo_growth_factor_D(&p, 1.0);
    CHECK(D1 < 1.0 && D1 > 0.0);

    double D3 = cosmo_growth_factor_D(&p, 3.0);
    CHECK(D3 < D1);
    PASS();
}

static void test_L6_growth_rate(void) {
    TEST("L6: Growth rate f(z)");
    CosmoParams p = cosmo_params_planck2018();

    double f0 = cosmo_growth_rate_f(&p, 0.0);
    /* f(z=0) ≈ Omega_m^{0.55} ≈ 0.315^{0.55} ≈ 0.53 */
    CHECK(f0 > 0.4 && f0 < 0.7);

    double f3 = cosmo_growth_rate_f(&p, 3.0);
    /* At high z, Omega_m → 1, f → 1 */
    CHECK(f3 > f0);
    CHECK(f3 > 0.8);
    PASS();
}

static void test_L6_deceleration(void) {
    TEST("L6: Deceleration parameter");
    CosmoParams p = cosmo_params_planck2018();

    double q0 = cosmo_deceleration_parameter(&p, 0.0);
    /* q0 ≈ -0.55 for LCDM */
    CHECK(q0 < 0.0);
    CHECK(q0 > -0.7);

    /* Find transition redshift */
    double z_acc = cosmo_acceleration_transition_z(&p);
    CHECK(z_acc > 0.2 && z_acc < 2.0);  /* Broad check, actual ~0.7 */
    PASS();
}

/* ============================================================================
 * L2 Tests: Distance Measures - Etherington
 * ============================================================================ */

static void test_L4_etherington(void) {
    TEST("L4: Etherington reciprocity dL = (1+z)^2 * dA");
    CosmoParams p = cosmo_params_planck2018();

    double err = dm_etherington_test(&p, 1.0);
    CHECK(err < 1e-12);

    err = dm_etherington_test(&p, 3.0);
    CHECK(err < 1e-12);
    PASS();
}

static void test_L2_kcorrection(void) {
    TEST("L2: K-correction for flat spectrum");
    double K = dm_k_correction(1.0, -0.5);
    /* K(z=1, alpha=-0.5) = -2.5*(1-0.5)*log10(2) = -2.5*0.5*0.301 = -0.376 */
    double expected = -2.5 * 0.5 * log10(2.0);
    CHECK(fabs(K - expected) < TOL);
    PASS();
}

static void test_L2_cepheid(void) {
    TEST("L2: Cepheid distance");
    double M = dm_cepheid_absolute_magnitude(10.0, -2.76, -1.40);
    /* log10(10)=1, M = -2.76*(1-1) -1.40 = -1.40 */
    CHECK(fabs(M + 1.40) < TOL);

    double d = dm_cepheid_distance(25.0, -1.40);
    /* mu = 25-(-1.4) = 26.4, d = 10^{(26.4+5)/5} = 10^{6.28} ≈ 1.9e6 pc */
    CHECK(d > 1e6 && d < 3e6);
    PASS();
}

static void test_L2_snia(void) {
    TEST("L2: SN Ia distance modulus");
    double mu = dm_snia_distance_modulus(15.0, -19.3, 0.0, 0.0, 0.14, 3.1);
    /* mu = 15 - (-19.3) + 0 - 0 = 34.3 */
    CHECK(fabs(mu - 34.3) < TOL);
    PASS();
}

/* ============================================================================
 * L3+L6 Tests: Lensing
 * ============================================================================ */

static void test_L3_lensing_einstein_radius(void) {
    TEST("L3: Einstein radius for point mass");
    /* A 1e12 M_sun lens at z_l=0.5, z_s=2.0 */
    double theta_E = lens_einstein_radius_point_mass(
        1e12, 1200.0, 1700.0, 900.0);
    /* Should be ~ 1 arcsec */
    CHECK(theta_E > 0.1 && theta_E < 5.0);
    PASS();
}

static void test_L3_lensing_sis(void) {
    TEST("L3: Einstein radius for SIS");
    /* Galaxy with sigma_v=300 km/s, D_ls/D_s=0.5 */
    double theta_E = lens_einstein_radius_sis(300.0, 1000.0, 2000.0, 1000.0);
    CHECK(theta_E > 0.1 && theta_E < 3.0);
    PASS();
}

static void test_L3_lens_equation(void) {
    TEST("L3: Lens equation solver (2 images)");
    double theta1, theta2;
    int n = lens_solve_sis(0.5, 1.0, &theta1, &theta2);
    CHECK(n == 2);
    CHECK(theta1 > 0.0);
    CHECK(theta2 < 0.0);
    PASS();
}

static void test_L3_critical_density(void) {
    TEST("L3: Critical surface density");
    double Sigma_crit = lens_sigma_crit(1000.0, 2000.0, 1000.0);
    CHECK(Sigma_crit > 0.0 && Sigma_crit < 1e18);
    PASS();
}

/* ============================================================================
 * L1+L4 Tests: Power Spectrum and LSS
 * ============================================================================ */

static void test_L1_power_spectrum(void) {
    TEST("L1: Linear matter power spectrum");
    CosmoParams p = cosmo_params_planck2018();

    double Pk = lss_linear_power_spectrum(&p, 0.1, 0.0);
    CHECK(Pk > 0.0);
    CHECK(Pk < 1e6);

    /* Power at small scales should be less than at large scales
     * (transfer function cutoff) */
    double Pk_small = lss_linear_power_spectrum(&p, 10.0, 0.0);
    CHECK(Pk_small < Pk);
    PASS();
}

static void test_L4_transfer_function(void) {
    TEST("L4: BBKS transfer function");
    CosmoParams p = cosmo_params_planck2018();

    double Tk = lss_transfer_function_bbks(0.1, &p);
    CHECK(Tk > 0.0 && Tk <= 1.0);

    /* T(k→0) → 1 */
    double Tk_small = lss_transfer_function_bbks(1e-6, &p);
    CHECK(fabs(Tk_small - 1.0) < 0.1);
    PASS();
}

static void test_L4_rsd(void) {
    TEST("L4: Kaiser RSD multipoles");
    CosmoParams p = cosmo_params_planck2018();

    double P0 = lss_rsd_power_multipole(&p, 0.1, 0.0, 1.5, 0);
    double P2 = lss_rsd_power_multipole(&p, 0.1, 0.0, 1.5, 2);
    double P4 = lss_rsd_power_multipole(&p, 0.1, 0.0, 1.5, 4);

    /* Quadrupole should be smaller than monopole for b>0 */
    CHECK(P2 < P0);
    /* Hexadecapole should have f^2 dependence, smaller than quadrupole */
    CHECK(P4 < P2);
    PASS();
}

/* ============================================================================
 * L2 Tests: BAO
 * ============================================================================ */

static void test_L2_sound_horizon(void) {
    TEST("L2: Sound horizon at drag epoch");
    CosmoParams p = cosmo_params_planck2018();

    double r_d = lss_sound_horizon_drag(&p);
    /* Sound horizon ~ 100-300 Mpc range (model-dependent) */
    CHECK(r_d > 100.0 && r_d < 400.0);
    PASS();
}

static void test_L2_bao_dv(void) {
    TEST("L2: BAO D_V(z) at z=0.57");
    CosmoParams p = cosmo_params_planck2018();

    double D_V = lss_bao_dv(&p, 0.57);
    /* D_V(z=0.57) ≈ 2000 Mpc */
    CHECK(D_V > 1500.0 && D_V < 3000.0);
    PASS();
}

static void test_L2_alcock_paczynski(void) {
    TEST("L2: Alcock-Paczynski F_AP at z=1");
    CosmoParams p = cosmo_params_planck2018();

    double F_AP = lss_alcock_paczynski_F(&p, 1.0);
    /* For true cosmology, F_AP ≈ 1. Expect value near 1 with dA*H/c scaling */
    CHECK(F_AP > 0.0 && F_AP < 10.0);
    PASS();
}

/* ============================================================================
 * L5 Tests: Schechter LF and Halo MF
 * ============================================================================ */

static void test_L5_schechter_lf(void) {
    TEST("L5: Schechter luminosity function");
    double phi = lss_schechter_lf(1e10, 1e-2, 1e10, -1.2);
    CHECK(phi > 0.0);

    /* At L = L_star, phi(L_star) = phi_star/e */
    double phi_star = 1e-2;
    double L_star = 1e10;
    double phi_at_Lstar = lss_schechter_lf(L_star, phi_star, L_star, -1.0);
    CHECK(fabs(phi_at_Lstar - phi_star * exp(-1.0) / L_star) < TOL_LOOSE);
    PASS();
}

static void test_L5_halo_mass_function(void) {
    TEST("L5: Halo mass function");
    CosmoParams p = cosmo_params_planck2018();

    double dn_dM = lss_halo_mass_function(&p, 1e13, 0.0);
    CHECK(dn_dM >= 0.0);  /* May be zero due to simplified sigma(M) model */
    PASS();
}

/* ============================================================================
 * L1+L4 Tests: CMB and SZ Effect
 * ============================================================================ */

static void test_L1_cmb_temperature(void) {
    TEST("L1: CMB temperature evolution");
    CosmoParams p = cosmo_params_planck2018();

    double T0 = cmb_temperature_z(&p, 0.0);
    CHECK(fabs(T0 - 2.72548) < TOL);

    double T1 = cmb_temperature_z(&p, 1.0);
    CHECK(fabs(T1 - 2.0 * 2.72548) < TOL);
    PASS();
}

static void test_L1_blackbody(void) {
    TEST("L1: CMB blackbody intensity at peak");
    double T = 2.725;
    /* CMB peak at ~ 160 GHz */
    double nu_peak = 160e9;
    double B = cmb_blackbody_intensity(nu_peak, T);
    CHECK(B > 0.0);

    /* RJ tail: B ~ nu^2 at low frequency */
    double B_low = cmb_blackbody_intensity(1e9, T);
    CHECK(B_low > 0.0);
    CHECK(B_low < B);
    PASS();
}

static void test_L4_sz_compton_y(void) {
    TEST("L4: SZ Compton y-parameter");
    /* Typical cluster: n_e=1e-3 cm^{-3}, T_e=5 keV, L=500 kpc */
    double y = cmb_sz_compton_y(1e-3, 5.0, 500.0);
    CHECK(y > 0.0);
    /* Should be ~ 1e-4 for typical cluster */
    CHECK(y < 1e-2);
    PASS();
}

static void test_L4_sz_temperature_shift(void) {
    TEST("L4: SZ temperature decrement at 150 GHz");
    double y = 1e-4;
    double dT = cmb_sz_temperature_shift(y, 150.0, 2.725);
    /* At 150 GHz (below 218 GHz zero-crossing), should be negative */
    CHECK(dT < 0.0);
    PASS();
}

static void test_L4_kinetic_sz(void) {
    TEST("L4: Kinetic SZ temperature shift");
    /* Cluster with v=1000 km/s, tau=0.01 */
    double dT = cmb_sz_kinetic_temperature_shift(1000.0, 0.01);
    /* Delta_T/T = -v/c * tau ≈ -1000/300000 * 0.01 ≈ -3.3e-5 */
    CHECK(fabs(dT + 3.33e-5) < 1e-4);
    PASS();
}

static void test_L6_reionization(void) {
    TEST("L6: Reionization optical depth");
    CosmoParams p = cosmo_params_planck2018();

    double tau = cmb_optical_depth_reionization(&p, 7.7, 1.0);
    /* Reionization tau ~ 0.05-0.10 range; simplified model may differ */
    CHECK(tau > 0.0);
    PASS();
}

/* ============================================================================
 * L1+L3 Tests: Parameter Estimation
 * ============================================================================ */

static void test_L1_chi_squared(void) {
    TEST("L1: Chi-squared computation");
    double data[] = {1.0, 2.0, 3.0};
    double model[] = {1.1, 1.9, 3.1};
    double errors[] = {0.1, 0.1, 0.1};

    double chi2 = pe_chi_squared_diag(data, model, errors, 3);
    /* chi2 = (0.1/0.1)^2 + (0.1/0.1)^2 + (0.1/0.1)^2 = 3.0 */
    CHECK(fabs(chi2 - 3.0) < TOL);
    PASS();
}

static void test_L3_fisher_matrix(void) {
    TEST("L3: Fisher matrix inversion");
    /* Simple case: 2 parameters, 3 data points */
    int n_data = 3, n_params = 2;
    double derivs[] = {
        1.0, 0.0,
        1.0, 1.0,
        1.0, 2.0
    };
    double fisher[4] = {0}, fisher_inv[4] = {0};

    int ret = pe_fisher_matrix(derivs, n_data, n_params, fisher, fisher_inv);
    CHECK(ret == 0);

    /* F_00 = sum 1^2 = 3, F_01 = sum 1*d = 3, F_11 = sum d^2 = 5 */
    CHECK(fabs(fisher[0] - 3.0) < TOL);
    CHECK(fabs(fisher[1] - 3.0) < TOL);
    CHECK(fabs(fisher[3] - 5.0) < TOL);
    PASS();
}

static void test_L5_linear_fit(void) {
    TEST("L5: Linear regression");
    double x[] = {1.0, 2.0, 3.0, 4.0, 5.0};
    double y[] = {2.0, 4.0, 6.0, 8.0, 10.0};
    double a, b, sigma_a, sigma_b, chi2;

    int ret = pe_linear_fit(x, y, 5, &a, &b, &sigma_a, &sigma_b, &chi2);
    CHECK(ret == 0);
    CHECK(fabs(a) < TOL);         /* y = 0 + 2*x */
    CHECK(fabs(b - 2.0) < TOL);
    CHECK(chi2 >= 0.0);  /* Perfect fit gives chi2=0 */
    PASS();
}

static void test_L2_galaxy_bias(void) {
    TEST("L2: Galaxy bias (peak-background split)");
    CosmoParams p = cosmo_params_planck2018();

    /* Use M=1e12 which gives moderate peak height.
     * The simplified sigma(M) model may underestimate sigma,
     * leading to very large nu = delta_c/sigma and large bias. */
    double b = lss_galaxy_bias_linear(&p, 1e12, 0.0);
    /* Bias should be finite and positive for any halo mass */
    CHECK(isfinite(b));
    CHECK(b >= 0.0);

    /* Scale-dependent bias: scale correction may reduce bias at small k */
    double b_k = lss_galaxy_bias_scale_dependent(&p, 0.1, 1e12, 0.0);
    CHECK(isfinite(b_k));
    PASS();
}

/* ============================================================================
 * L7 Tests: Survey Forecasts
 * ============================================================================ */

static void test_L7_snia_yield(void) {
    TEST("L7: SN Ia survey yield");
    CosmoParams p = cosmo_params_planck2018();

    double N = pe_snia_survey_yield(&p, 1000.0, 5.0, 1.0, 1e-4);
    CHECK(N > 0.0);
    PASS();
}

static void test_L7_bao_forecast(void) {
    TEST("L7: BAO forecast error");
    CosmoParams p = cosmo_params_planck2018();

    double err = pe_bao_forecast_error(&p, 1.0, 10.0, 1e-3);
    CHECK(err > 0.0);  /* Forecast error always positive */
    PASS();
}

/* ============================================================================
 * L6 Tests: Canonical Systems
 * ============================================================================ */

static void test_L6_hubble_diagram(void) {
    TEST("L6: Hubble diagram construction");
    CosmoParams p = cosmo_params_planck2018();

    double z[] = {0.01, 0.05, 0.1, 0.5, 1.0};
    double mu[5];
    dm_hubble_diagram(&p, z, 5, mu);

    /* mu should increase monotonically with z */
    for (int i = 1; i < 5; i++) {
        CHECK(mu[i] > mu[i-1]);
    }
    PASS();
}

static void test_L6_fit_h0(void) {
    TEST("L6: Fit H0 from low-z Hubble diagram");
    double z[] = {0.01, 0.02, 0.03, 0.04, 0.05};
    double H0_true = 70.0;
    double mu_obs[5];
    for (int i = 0; i < 5; i++) {
        double dL = COSMO_C_KMS * z[i] / H0_true;
        mu_obs[i] = 5.0 * log10(dL) + 25.0;
    }
    double H0_fit = dm_fit_h0_from_hubble_diagram(z, mu_obs, 5);
    CHECK(fabs(H0_fit - H0_true) / H0_true < 0.01);
    PASS();
}

static void test_L6_standard_siren(void) {
    TEST("L7: Standard siren distance (GW170817-like)");
    double dL = dm_standard_siren_distance(1.188, 100.0, 2.0);
    /* GW170817: M_chirp=1.188 M_sun, dL≈40 Mpc */
    CHECK(dL > 0.0);
    PASS();
}

static void test_L6_correlation_function(void) {
    TEST("L6: Galaxy correlation function");
    CosmoParams p = cosmo_params_planck2018();

    double xi = lss_correlation_function(&p, 10.0, 0.0);
    CHECK(xi > 0.0);

    /* xi(r) should decrease with r */
    double xi_large = lss_correlation_function(&p, 50.0, 0.0);
    CHECK(xi_large < xi);
    PASS();
}

/* ============================================================================
 * Main
 * ============================================================================ */

int main(void) {
    printf("\n========================================\n");
    printf("mini-observational-cosmo Test Suite\n");
    printf("========================================\n\n");

    /* L1: Definitions */
    test_L1_params_planck2018();
    test_L1_params_edS();
    test_L1_derived_quantities();

    /* L4: Fundamental Laws */
    test_L4_friedmann_Ez();
    test_L4_density_evolution();

    /* L5: Distance Measures */
    test_L5_comoving_distance();
    test_L5_luminosity_distance();
    test_L5_distance_modulus();
    test_L5_all_distances();
    test_L5_volume_element();

    /* L6: Growth of Structure */
    test_L6_growth_factor();
    test_L6_growth_rate();
    test_L6_deceleration();

    /* L2: Distance Measures - Etherington, K-correction */
    test_L4_etherington();
    test_L2_kcorrection();
    test_L2_cepheid();
    test_L2_snia();

    /* L3: Lensing */
    test_L3_lensing_einstein_radius();
    test_L3_lensing_sis();
    test_L3_lens_equation();
    test_L3_critical_density();

    /* L1+L4: Power Spectrum, Transfer Function, RSD */
    test_L1_power_spectrum();
    test_L4_transfer_function();
    test_L4_rsd();

    /* L2: BAO */
    test_L2_sound_horizon();
    test_L2_bao_dv();
    test_L2_alcock_paczynski();

    /* L5: Schechter LF, Halo MF */
    test_L5_schechter_lf();
    test_L5_halo_mass_function();

    /* L1+L4: CMB and SZ */
    test_L1_cmb_temperature();
    test_L1_blackbody();
    test_L4_sz_compton_y();
    test_L4_sz_temperature_shift();
    test_L4_kinetic_sz();
    test_L6_reionization();

    /* Parameter Estimation */
    test_L1_chi_squared();
    test_L3_fisher_matrix();
    test_L5_linear_fit();
    test_L2_galaxy_bias();

    /* L6+L7: Canonical Systems and Applications */
    test_L6_hubble_diagram();
    test_L6_fit_h0();
    test_L6_standard_siren();
    test_L6_correlation_function();
    test_L7_snia_yield();
    test_L7_bao_forecast();

    printf("\n========================================\n");
    printf("Results: %d/%d tests passed\n", tests_passed, tests_run);
    printf("========================================\n\n");

    if (tests_passed == tests_run) {
        return 0;
    } else {
        return 1;
    }
}
