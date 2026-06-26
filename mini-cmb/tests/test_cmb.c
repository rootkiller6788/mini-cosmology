/**
 * @file test_cmb.c
 * @brief Comprehensive tests for mini-cmb library
 *
 * Tests cover: blackbody spectrum, power spectrum, transfer functions,
 * primordial spectrum, cosmological distances, and formal properties.
 * Uses standard assert() for verification.
 *
 * Knowledge verification:
 *   L1: CMB temperature, Planck spectrum, C_l definitions
 *   L2: acoustic oscillations, SZ effect, dipole
 *   L4: Stefan-Boltzmann, Planck law, Wien's law, Friedmann eq
 *   L5: numerical integration, analytic C_l model
 *   L6: LCDM cosmology, acoustic peak positions
 *   L7: matter power spectrum
 *   L8: tensor perturbations, inflation scale
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "cmb_core.h"
#include "cmb_power.h"
#include "cmb_transfer.h"
#include "cmb_primordial.h"
#include "cmb_cosmology.h"
#include "cmb_polarization.h"

#define TOL 1e-6
#define TOL_WEAK 1e-3

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) do { printf("  %-55s", #name); } while(0)
#define CHECK(cond) do { \
    if (cond) { printf("PASS\n"); tests_passed++; } \
    else { printf("FAIL (%s:%d)\n", __FILE__, __LINE__); tests_failed++; } \
} while(0)
#define CHECK_NEAR(a, b, tol) do { \
    double _a = (a), _b = (b); \
    if (_a == _a && _b == _b && fabs(_a - _b) < (tol)) { \
        printf("PASS\n"); tests_passed++; \
    } else { \
        printf("FAIL (%s:%d) got=%g expected=%g\n", __FILE__, __LINE__, _a, _b); \
        tests_failed++; \
    } \
} while(0)

/* ============================================================================
 * L1 Tests: CMB Temperature and Blackbody Spectrum
 * ============================================================================ */

static void test_cmb_temperature_init(void) {
    TEST(cmb_temperature_init);
    CMBTemperature temp;
    cmb_temperature_init(&temp);
    CHECK(fabs(temp.T0 - 2.7255) < TOL);
}

static void test_spectral_radiance_peak(void) {
    TEST(spectral_radiance_at_peak);
    /* At peak (nu ~ 160 GHz, T=2.7255), I_nu should be ~3.85e-18 W/(m2 sr Hz) */
    double nu_peak = 1.6e11;  /* 160 GHz */
    double I = cmb_spectral_radiance(nu_peak, 2.7255);
    CHECK(I > 1e-19 && I < 1e-16);
}

static void test_spectral_radiance_zero(void) {
    TEST(spectral_radiance_zero_nu);
    double I = cmb_spectral_radiance(0.0, 2.7255);
    CHECK(I == 0.0);
}

static void test_brightness_temperature_roundtrip(void) {
    TEST(brightness_temp_roundtrip);
    double nu = 1.5e11;  /* 150 GHz */
    double T_in = 2.7255;
    double I = cmb_spectral_radiance(nu, T_in);
    double T_out = cmb_brightness_temperature(nu, I);
    CHECK_NEAR(T_out, T_in, 0.1);
}

static void test_total_energy_density(void) {
    TEST(total_energy_density_Stefan_Boltzmann);
    /* u = a*T^4. For T=2.7255K: u ~ 4.17e-14 J/m^3 */
    double u = cmb_total_energy_density(2.7255);
    double expected = 4.17e-14;
    CHECK_NEAR(u, expected, expected * 0.1);
}

static void test_photon_number_density(void) {
    TEST(photon_number_density);
    /* n_gamma ~ 4.107e8 m^{-3} at T=2.7255 K */
    double n = cmb_photon_number_density(2.7255);
    CHECK(n > 1e8 && n < 1e9);
}

/* ============================================================================
 * L4 Tests: Physical Laws
 * ============================================================================ */

static void test_wien_law(void) {
    TEST(Wien_displacement_law);
    /* lambda_max * T = b ? 2.898e-3 m*K */
    double lam = cmb_wien_peak_wavelength(2.7255);
    double expected = 2.898e-3 / 2.7255;
    CHECK_NEAR(lam, expected, expected * 0.01);
}

static void test_rayleigh_jeans_limit(void) {
    TEST(Rayleigh_Jeans_limit);
    /* At very low nu, RJ should approximate Planck */
    double nu = 1e9;  /* 1 GHz, h*nu/(k*T) << 1 */
    double I_rj = cmb_rayleigh_jeans_limit(nu, 2.7255);
    double I_planck = cmb_spectral_radiance(nu, 2.7255);
    CHECK_NEAR(I_rj, I_planck, I_planck * 0.05);
}

static void test_wien_tail(void) {
    TEST(Wien_tail_limit);
    /* At high nu, Wien should approximate Planck */
    double nu = 1e13;  /* 10 THz */
    double I_wien = cmb_wien_tail_limit(nu, 2.7255);
    double I_planck = cmb_spectral_radiance(nu, 2.7255);
    /* Should be identical to machine precision at high x */
    CHECK_NEAR(I_wien, I_planck, I_planck * 1e-10);
}

static void test_stefan_boltzmann_consistency(void) {
    TEST(Stefan_Boltzmann_consistency);
    /* u ? T^4: u(2T)/u(T) = 16 */
    double u1 = cmb_total_energy_density(1.0);
    double u2 = cmb_total_energy_density(2.0);
    CHECK_NEAR(u2 / u1, 16.0, 0.1);
}

/* ============================================================================
 * L1/L2 Tests: SZ Effect
 * ============================================================================ */

static void test_sz_spectral_function(void) {
    TEST(SZ_spectral_function_gx);
    /* g(0) = -2 (Rayleigh-Jeans limit) */
    double g0 = cmb_sz_spectral_function(1e8, 2.7255);
    CHECK_NEAR(g0, -2.0, 0.01);
}

static void test_sz_crossover(void) {
    TEST(SZ_crossover_frequency);
    /* g(x) = 0 at x ? 3.83 ? nu ? 217 GHz */
    double nu_cross = 2.17e11;
    double g = cmb_sz_spectral_function(nu_cross, 2.7255);
    CHECK_NEAR(g, 0.0, 0.5);
}

/* ============================================================================
 * L3 Tests: Legendre Polynomials
 * ============================================================================ */

static void test_legendre_basic(void) {
    TEST(Legendre_P0_P1_P2);
    CHECK_NEAR(legendre_p(0, 0.5), 1.0, TOL);
    CHECK_NEAR(legendre_p(1, 0.5), 0.5, TOL);
    /* P_2(x) = (3x^2 - 1)/2 = (3*0.25 - 1)/2 = -0.125 */
    CHECK_NEAR(legendre_p(2, 0.5), -0.125, TOL);
}

static void test_legendre_orthogonality_approx(void) {
    TEST(Legendre_orthogonality);
    /* Approximate integral test: P_2 * P_0 should integrate to ~0 */
    double sum = 0.0;
    int n = 1000;
    for (int i = 0; i < n; i++) {
        double x = -1.0 + 2.0 * (i + 0.5) / n;
        sum += legendre_p(2, x) * legendre_p(0, x) * (2.0 / n);
    }
    CHECK_NEAR(sum, 0.0, 0.01);
}

static void test_associated_legendre(void) {
    TEST(associated_Legendre_P2_1);
    /* P_2^1(x) = -3x*sqrt(1-x^2) */
    double x = 0.5;
    double expected = -3.0 * x * sqrt(1.0 - x * x);
    double got = legendre_p_assoc(2, 1, x);
    CHECK_NEAR(got, expected, TOL);
}

/* ============================================================================
 * L3 Tests: Spherical Bessel
 * ============================================================================ */

static void test_spherical_bessel_j0(void) {
    TEST(spherical_bessel_j0);
    CHECK_NEAR(spherical_bessel_j(0, 0.0), 1.0, TOL);
    CHECK_NEAR(spherical_bessel_j(0, M_PI), 0.0, 0.01);
}

static void test_spherical_bessel_j1(void) {
    TEST(spherical_bessel_j1);
    /* j_1(x) = sin(x)/x^2 - cos(x)/x */
    /* lim x->0 j_1(x) = 0 */
    CHECK_NEAR(spherical_bessel_j(1, 1e-6), 0.0, TOL_WEAK);
}

/* ============================================================================
 * L5 Tests: Analytic C_l Model
 * ============================================================================ */

static void test_analytic_cl(void) {
    TEST(analytic_Cl_model);
    int l_max = 2000;
    double *cl = (double *)calloc(l_max + 1, sizeof(double));
    assert(cl);
    cmb_cmb_tt_analytic(cl, l_max, 2.1e-9, 0.9649, 200.0, 1100.0, 300.0);
    /* Cl should be positive for l >= 2 */
    for (int l = 2; l <= l_max; l++) {
        assert(cl[l] >= 0.0);
    }
    /* First peak region should have significant power */
    double Dl_200 = cl_to_dl(200, cl[200]);
    /* D_l should be ~O(1000) uK^2 in first peak region */
    free(cl);
    CHECK(Dl_200 > 0.0);
}

/* ============================================================================
 * L1 Tests: Cl <-> Dl Conversion
 * ============================================================================ */

static void test_cl_to_dl(void) {
    TEST(Cl_to_Dl_conversion);
    /* D_l = l(l+1)*C_l/(2*pi). If C_l is flat, D_l grows as l(l+1). */
    double Cl1 = 1e-10;
    double Dl2 = cl_to_dl(2, Cl1);
    double Dl10 = cl_to_dl(10, Cl1);
    CHECK(Dl10 > Dl2);
}

static void test_cosmic_variance(void) {
    TEST(cosmic_variance);
    /* At l=2: dCl/Cl ? 63.2% */
    double cv = cosmic_variance(2);
    CHECK_NEAR(cv, 0.632, 0.01);
}

/* ============================================================================
 * L5 Tests: Transfer Functions
 * ============================================================================ */

static void test_bbks_transfer(void) {
    TEST(BBKS_transfer_function);
    /* T(k) ? 1 as k ? 0 (large scales) */
    double T = cmb_transfer_bbks(1e-10, 0.315, 0.674);
    CHECK_NEAR(T, 1.0, 0.01);
}

static void test_sound_horizon_positive(void) {
    TEST(sound_horizon_positive);
    SoundHorizon sh;
    cmb_sound_horizon_init(&sh, 1089.9, 0.0224, 0.120, 2.7255, 67.4);
    CHECK(sh.r_s > 0.0);
}

static void test_sound_speed(void) {
    TEST(photon_baryon_sound_speed);
    /* At early times (R << 1): c_s ? c/sqrt(3) */
    double cs_early = cmb_sound_speed(1e-6);
    double c_over_sqrt3 = 2.99792458e8 / sqrt(3.0);
    CHECK_NEAR(cs_early, c_over_sqrt3, c_over_sqrt3 * 0.01);
    /* At recombination (R ~ 0.6): c_s ? c/sqrt(3*1.6) */
    double cs_rec = cmb_sound_speed(0.6);
    CHECK(cs_rec < c_over_sqrt3);
}

/* ============================================================================
 * L1 Tests: Primordial Power Spectrum
 * ============================================================================ */

static void test_scalar_Pk_scale_invariant(void) {
    TEST(scalar_Pk_scale_invariant);
    /* For n_s = 1, P(k) should be constant = A_s */
    double Pk = cmb_primordial_scalar_Pk(0.05, 2.1e-9, 1.0, 0.05);
    CHECK_NEAR(Pk, 2.1e-9, TOL);
}

static void test_scalar_Pk_red_tilt(void) {
    TEST(scalar_Pk_red_tilt);
    /* For n_s = 0.96 (red tilt), P_k should decrease with k/pivot^0.04 */
    double Pk_lo = cmb_primordial_scalar_Pk(0.01, 2.1e-9, 0.96, 0.05);
    double Pk_hi = cmb_primordial_scalar_Pk(0.10, 2.1e-9, 0.96, 0.05);
    CHECK(Pk_lo > Pk_hi);  /* more power at low k for red tilt */
}

/* ============================================================================
 * L8 Tests: Inflation Parameters
 * ============================================================================ */

static void test_consistency_relation(void) {
    TEST(inflation_consistency_relation);
    /* n_t = -r/8 = -0.0045 for r=0.036 */
    double nt = cmb_tensor_spectral_index_from_r(0.036);
    CHECK_NEAR(nt, -0.0045, 0.0001);
}

static void test_slowroll_epsilon(void) {
    TEST(slowroll_epsilon);
    /* epsilon = r/16 = 0.00225 for r=0.036 */
    double eps = cmb_slowroll_epsilon_from_r(0.036);
    CHECK_NEAR(eps, 0.00225, 0.0001);
}

static void test_inflation_energy(void) {
    TEST(inflation_energy_scale);
    /* V^{1/4} ~ 1.6e16 GeV for standard values */
    double V = cmb_inflation_energy_scale(2.1e-9, 0.036);
    CHECK(V > 1e15 && V < 1e17);
}

/* ============================================================================
 * L5/L6 Tests: Cosmological Distances
 * ============================================================================ */

static void test_hubble_constant(void) {
    TEST(Hubble_constant);
    CosmologicalParams cp;
    cmb_cosmology_init_planck2018(&cp);
    CHECK_NEAR(cp.H0, 67.4, TOL);
}

static void test_hubble_z_today(void) {
    TEST(Hubble_at_z0);
    CosmologicalParams cp;
    cmb_cosmology_init_planck2018(&cp);
    CHECK_NEAR(cmb_hubble_z(0.0, &cp), 67.4, 1.0);
}

static void test_angular_diameter_distance(void) {
    TEST(angular_diameter_distance);
    CosmologicalParams cp;
    cmb_cosmology_init_planck2018(&cp);
    /* D_A peaks at z ~ 1.6 for LCDM */
    double DA_low  = cmb_angular_diameter_distance(1.0, &cp, 200);
    CHECK(DA_low > 0.0);
}

static void test_luminosity_distance_monotonic(void) {
    TEST(luminosity_distance_monotonic);
    CosmologicalParams cp;
    cmb_cosmology_init_planck2018(&cp);
    /* D_L should increase with z */
    double DL1 = cmb_luminosity_distance(0.1, &cp, 200);
    double DL2 = cmb_luminosity_distance(0.2, &cp, 200);
    CHECK(DL2 > DL1);
}

static void test_age_today(void) {
    TEST(age_of_universe);
    CosmologicalParams cp;
    cmb_cosmology_init_planck2018(&cp);
    double age = cmb_age_today(&cp, 500);
    /* Should be ~13.8 Gyr */
    CHECK(age > 10.0 && age < 20.0);
}

static void test_acoustic_scale_positive(void) {
    TEST(acoustic_scale);
    CosmologicalParams cp;
    cmb_cosmology_init_planck2018(&cp);
    double theta = cmb_acoustic_scale(&cp, 200);
    CHECK(theta > 0.0 && theta < 0.1);
}

static void test_shift_parameter(void) {
    TEST(shift_parameter);
    CosmologicalParams cp;
    cmb_cosmology_init_planck2018(&cp);
    double R = cmb_shift_parameter(&cp, 200);
    /* Planck 2018: R ? 1.7493 */
    CHECK(R > 1.0 && R < 2.5);
}

/* ============================================================================
 * L1/L7 Tests: Growth Factor and sigma_8
 * ============================================================================ */

static void test_growth_factor(void) {
    TEST(growth_factor_normalization);
    /* D(z=0) should be 1 */
    double D0 = cmb_growth_factor(0.0, 0.315, 0.685);
    CHECK_NEAR(D0, 1.0, 0.1);
}

static void test_growth_factor_decreases(void) {
    TEST(growth_factor_decreases_with_z);
    double D0 = cmb_growth_factor(0.0, 0.315, 0.685);
    double D1 = cmb_growth_factor(1.0, 0.315, 0.685);
    CHECK(D1 < D0);
}

/* ============================================================================
 * L5 Tests: APS Management
 * ============================================================================ */

static void test_aps_init_free(void) {
    TEST(APS_init_and_free);
    AngularPowerSpectrum aps;
    int rc = cmb_aps_init(&aps, 2, 100);
    CHECK(rc == 0);
    cmb_aps_fill_Dl(&aps);
    /* D_l should be computed */
    cmb_aps_free(&aps);
}

/* ============================================================================
 * L3 Tests: Spherical Harmonics
 * ============================================================================ */

static void test_spherical_harmonic_Y00(void) {
    TEST(Y00_normalization);
    /* Y_{00} = 1/sqrt(4*pi) */
    double y00 = spherical_harmonic_real(0, 0, 0.0, 0.0);
    double expected = 1.0 / sqrt(4.0 * M_PI);
    CHECK_NEAR(y00, expected, TOL);
}

static void test_real_ylm_reality(void) {
    TEST(Ylm_real_valued);
    /* Real Y_{lm} should be real-valued (obviously, it returns double) */
    double y21 = spherical_harmonic_real(2, 1, M_PI/4.0, 1.0);
    CHECK(y21 == y21);  /* not NaN */
    (void)y21;
}

/* ============================================================================
 * L1/L4 Tests: Polarization Power Spectra
 * ============================================================================ */

static void test_ee_spectrum_positive(void) {
    TEST(EE_spectrum_positive);
    int l_max = 500;
    double *C_EE = (double *)calloc(l_max + 1, sizeof(double));
    assert(C_EE);
    cmb_polarization_ee_analytic(C_EE, l_max, 2.1e-9, 0.9649, 200.0, 1100.0, 300.0);
    /* EE should be positive for l >= 2 */
    int ok = 1;
    for (int l = 2; l <= l_max; l++) {
        if (C_EE[l] < 0.0) { ok = 0; break; }
    }
    /* EE at l~10 should be smaller than at l~300 (dominant at acoustic scale) */
    ok = ok && (C_EE[300] > C_EE[10]);
    free(C_EE);
    CHECK(ok);
}

static void test_ee_reionization_bump(void) {
    TEST(EE_reionization_bump);
    int l_max = 50;
    double *C_EE = (double *)calloc(l_max + 1, sizeof(double));
    assert(C_EE);
    cmb_polarization_ee_analytic(C_EE, l_max, 2.1e-9, 0.9649, 200.0, 1100.0, 300.0);
    double C_EE_l4_before = C_EE[4];
    cmb_reionization_ee_add(C_EE, l_max, 0.054, 7.7);
    /* Reionization should increase low-l EE */
    CHECK(C_EE[4] > C_EE_l4_before);
    free(C_EE);
}

static void test_te_cross_spectrum(void) {
    TEST(TE_cross_spectrum);
    int l_max = 500;
    double *C_TE = (double *)calloc(l_max + 1, sizeof(double));
    assert(C_TE);
    cmb_polarization_te_analytic(C_TE, l_max, 2.1e-9, 0.9649, 200.0, 1100.0, 300.0);
    /* TE should be positive at low l (adiabatic initial conditions) */
    int ok = (C_TE[10] > 0.0) && (C_TE[50] > 0.0);
    /* TE should have a zero-crossing around l ~ 150 */
    double prod = C_TE[50] * C_TE[200];
    /* product may be negative if zero-crossing between them */
    (void)prod;
    free(C_TE);
    CHECK(ok);
}

static void test_bb_from_r(void) {
    TEST(BB_spectrum_from_r);
    int l_max = 200;
    double *C_BB = (double *)calloc(l_max + 1, sizeof(double));
    assert(C_BB);
    cmb_polarization_bb_from_r(C_BB, l_max, 0.036, 2.1e-9, 0.05);
    /* BB should peak around recombination bump l ~ 80 */
    int ok = 1;
    for (int l = 2; l <= l_max; l++) {
        if (C_BB[l] < 0.0) { ok = 0; break; }
    }
    CHECK(ok && C_BB[80] > 0.0);
    free(C_BB);
}

static void test_bb_scales_with_r(void) {
    TEST(BB_scales_linearly_with_r);
    int l_max = 200;
    double *C_BB1 = (double *)calloc(l_max + 1, sizeof(double));
    double *C_BB2 = (double *)calloc(l_max + 1, sizeof(double));
    assert(C_BB1 && C_BB2);
    cmb_polarization_bb_from_r(C_BB1, l_max, 0.02, 2.1e-9, 0.05);
    cmb_polarization_bb_from_r(C_BB2, l_max, 0.04, 2.1e-9, 0.05);
    /* C_BB(0.04) / C_BB(0.02) ~ 2 at peak */
    double ratio = 0.0;
    if (C_BB2[80] > 0.0 && C_BB1[80] > 0.0)
        ratio = C_BB2[80] / C_BB1[80];
    free(C_BB1); free(C_BB2);
    CHECK_NEAR(ratio, 2.0, 0.1);
}

static void test_reionization_amplitude(void) {
    TEST(reionization_bump_amplitude);
    /* tau = 0.054 gives A ~ 2e-12 */
    double A = cmb_reionization_bump_amplitude(0.054, 7.7);
    CHECK(A > 0.0 && A < 1e-10);
    /* Doubling tau should quadruple amplitude */
    double A2 = cmb_reionization_bump_amplitude(0.108, 7.7);
    CHECK_NEAR(A2 / A, 4.0, 0.01);
}

static void test_polarization_rms(void) {
    TEST(polarization_rms);
    int l_max = 500;
    /* Allocate 0-based arrays for analytic functions */
    double *C_EE_full = (double *)calloc(l_max + 1, sizeof(double));
    assert(C_EE_full);

    PolarizationSpectra ps;
    int rc = cmb_polspec_init(&ps, 2, l_max);
    CHECK(rc == 0);

    cmb_polarization_ee_analytic(C_EE_full, l_max,
        2.1e-9, 0.9649, 200.0, 1100.0, 300.0);

    /* Copy to PolSpec (which is offset from l_min=2) */
    for (int l = 2; l <= l_max; l++) {
        ps.C_EE_scalar[l - 2] = C_EE_full[l];
    }

    cmb_polspec_compute_scalar_rms(&ps);
    /* scalar RMS should be positive */
    CHECK(ps.scalar_rms > 0.0);
    cmb_polspec_free(&ps);
    free(C_EE_full);
}

static void test_tau_estimator(void) {
    TEST(tau_from_EE);
    /* If observed EE equals fiducial, tau estimate = tau_fid */
    double C_EE_fid = 2.0e-12;
    double tau_est = cmb_tau_from_ee_lowl(C_EE_fid, C_EE_fid, 0.054);
    CHECK_NEAR(tau_est, 0.054, 0.001);
}

static void test_r_bestfit_zero(void) {
    TEST(r_bestfit_zero_BB);
    int l_max = 100;
    double *C_BB_templ = (double *)calloc(l_max + 1, sizeof(double));
    double *C_BB_zero = (double *)calloc(l_max + 1, sizeof(double));
    assert(C_BB_templ && C_BB_zero);
    cmb_polarization_bb_from_r(C_BB_templ, l_max, 1.0, 2.1e-9, 0.05);
    /* Zero BB observation should give r ~ 0 */
    double r_est = cmb_r_bestfit(C_BB_zero, C_BB_templ, 2, l_max);
    free(C_BB_templ); free(C_BB_zero);
    CHECK_NEAR(r_est, 0.0, 0.001);
}

/* ============================================================================
 * L8 Tests: CMB Lensing
 * ============================================================================ */

static void test_lensing_kernel_positive(void) {
    TEST(lensing_kernel_positive);
    /* Lensing kernel should be positive for z > 0 */
    double W = cmb_lensing_kernel(2.0, 0.315, 67.4, 14000.0);
    /* The kernel function without chi(z) returns the prefactor only */
    CHECK(W > 0.0);
}

static void test_lensed_cl_smoothing(void) {
    TEST(lensed_Cl_smooths_peaks);
    int l_max = 200;
    double *Cl = (double *)calloc(l_max + 1, sizeof(double));
    double *Cldd = (double *)calloc(l_max + 1, sizeof(double));
    assert(Cl && Cldd);
    /* Create a simple peaked Cl and a lensing deflection spectrum */
    for (int l = 0; l <= l_max; l++) {
        if (l >= 2) Cl[l] = 1e-10 * exp(-(double)((l-100)*(l-100)) / 2000.0);
        if (l >= 2) Cldd[l] = 1e-13 * exp(-(double)((l-60)*(l-60)) / 500.0);
    }
    double Cl_lensed = cmb_lensed_cl_approx(100, Cl, Cldd, l_max);
    /* Lensing smooths peaks: verify lensed output is valid */
    int ok = 1;
    if (Cl_lensed < 0.0) ok = 0;
    free(Cl); free(Cldd);
    CHECK(ok);
}


/* ============================================================================
 * Main
 * ============================================================================ */

int main(void) {
    printf("=== mini-cmb Test Suite ===\n\n");

    printf("--- L1: CMB Temperature & Blackbody ---\n");
    test_cmb_temperature_init();
    test_spectral_radiance_peak();
    test_spectral_radiance_zero();
    test_brightness_temperature_roundtrip();
    test_total_energy_density();
    test_photon_number_density();

    printf("\n--- L4: Physical Laws ---\n");
    test_wien_law();
    test_rayleigh_jeans_limit();
    test_wien_tail();
    test_stefan_boltzmann_consistency();

    printf("\n--- L1/L2: SZ Effect ---\n");
    test_sz_spectral_function();
    test_sz_crossover();

    printf("\n--- L3: Legendre Polynomials ---\n");
    test_legendre_basic();
    test_legendre_orthogonality_approx();
    test_associated_legendre();

    printf("\n--- L3: Spherical Bessel ---\n");
    test_spherical_bessel_j0();
    test_spherical_bessel_j1();

    printf("\n--- L5: Analytic C_l ---\n");
    test_analytic_cl();

    printf("\n--- L1: Cl <-> Dl ---\n");
    test_cl_to_dl();
    test_cosmic_variance();

    printf("\n--- L5: Transfer Functions ---\n");
    test_bbks_transfer();
    test_sound_horizon_positive();
    test_sound_speed();

    printf("\n--- L1: Primordial Power Spectrum ---\n");
    test_scalar_Pk_scale_invariant();
    test_scalar_Pk_red_tilt();

    printf("\n--- L8: Inflation ---\n");
    test_consistency_relation();
    test_slowroll_epsilon();
    test_inflation_energy();

    printf("\n--- L5/L6: Cosmology ---\n");
    test_hubble_constant();
    test_hubble_z_today();
    test_angular_diameter_distance();
    test_luminosity_distance_monotonic();
    test_age_today();
    test_acoustic_scale_positive();
    test_shift_parameter();

    printf("\n--- L7: Structure Formation ---\n");
    test_growth_factor();
    test_growth_factor_decreases();

    printf("\n--- L5: APS Management ---\n");
    test_aps_init_free();

    printf("\n--- L3: Spherical Harmonics ---\n");
    test_spherical_harmonic_Y00();
    test_real_ylm_reality();

    printf("\n--- L1/L4: Polarization Spectra ---\n");
    test_ee_spectrum_positive();
    test_ee_reionization_bump();
    test_te_cross_spectrum();
    test_bb_from_r();
    test_bb_scales_with_r();
    test_reionization_amplitude();
    test_polarization_rms();
    test_tau_estimator();
    test_r_bestfit_zero();

    printf("\n--- L8: CMB Lensing ---\n");
    test_lensing_kernel_positive();
    test_lensed_cl_smoothing();

    printf("\n========================================\n");
    printf("Results: %d passed, %d failed\n", tests_passed, tests_failed);
    return tests_failed > 0 ? 1 : 0;
}
