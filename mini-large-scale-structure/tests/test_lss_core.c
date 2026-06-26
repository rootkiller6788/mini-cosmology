/**
 * @file test_lss_core.c
 * @brief Tests for core LSS functions.
 */
#include <stdio.h>
#include <math.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include "../include/lss_core.h"
#include "../include/lss_numerics.h"

static int tests_run = 0;
static int tests_passed = 0;
#define CHECK(cond, msg) do { tests_run++; if (!(cond)) printf("  FAILED: %s\n", msg); else { printf("  PASSED: %s\n", msg); tests_passed++; } } while(0)
#define CHECK_NEAR(a, b, tol, msg) do { tests_run++; if (fabs((a)-(b)) > (tol)) printf("  FAILED: %s (%.6e vs %.6e)\n", msg, a, b); else { printf("  PASSED: %s\n", msg); tests_passed++; } } while(0)

int main(void) {
    printf("=== LSS Core Tests ===\n\n");

    printf("L1: Cosmological Parameters\n");
    CosmologicalParameters planck = lss_params_planck2018();
    CHECK(planck.Omega_m > 0.2 && planck.Omega_m < 0.4, "Omega_m in range");
    CHECK(planck.h > 0.6 && planck.h < 0.8, "h in range");
    CHECK(planck.n_s > 0.94 && planck.n_s < 0.98, "n_s in range");
    CHECK(planck.sigma_8 > 0.7 && planck.sigma_8 < 0.9, "sigma_8 in range");
    CHECK(planck.w < -0.9 && planck.w > -1.1, "w ~ -1 for LCDM");
    CHECK(planck.Omega_r > 0.0, "Omega_r > 0");
    CHECK(fabs(planck.Omega_m + planck.Omega_L + planck.Omega_r - 1.0) < 1e-6, "Sum to 1 (flat)");
    CosmologicalParameters wmap = lss_params_wmap9();
    CHECK(wmap.Omega_m > 0.2 && wmap.Omega_m < 0.35, "WMAP Omega_m");

    printf("\nL1: Hubble Expansion Rate\n");
    double E1 = lss_efunc(&planck, 1.0);
    CHECK_NEAR(E1, 1.0, 1e-6, "E(a=1) = 1");
    double E_small = lss_efunc(&planck, 0.001);
    CHECK(E_small > 100.0, "E(a << 1) is large");
    double H0 = lss_hubble_a(&planck, 1.0);
    CHECK_NEAR(H0, 100.0 * planck.h, 1e-6, "H(a=1) = H0");

    printf("\nL2: Linear Growth Factor\n");
    double D1 = lss_growth_factor_D(&planck, 1.0);
    CHECK_NEAR(D1, 1.0, 1e-4, "D(1) = 1");
    double D_half = lss_growth_factor_D(&planck, 0.5);
    CHECK(D_half > 0.4 && D_half < 0.65, "D(0.5) < 1");
    double D_tiny = lss_growth_factor_D(&planck, 0.01);
    CHECK(D_tiny > 0.005 && D_tiny < 0.015, "D(0.01) ~ 0.01");
    double fz0 = lss_growth_rate_f(&planck, 1.0);
    CHECK(fz0 > 0.4 && fz0 < 0.6, "f(z=0) ~ 0.48");

    printf("\nL3: Transfer Functions\n");
    double Tk_long = lss_transfer_BBKS(&planck, 0.01);
    CHECK_NEAR(Tk_long, 0.77, 0.05, "T(k=0.01) ~ 0.77");
    double Tk_short = lss_transfer_BBKS(&planck, 10.0);
    CHECK(Tk_short < 0.5, "T(k=10) < 0.5");
    double Tk_eh = lss_transfer_EH98(&planck, 0.1);
    CHECK(Tk_eh > 0.0 && Tk_eh <= 1.0, "EH98 transfer in [0,1]");

    printf("\nL4: Matter Power Spectrum\n");
    double A_s = 2.1e-9;
    double Pk = lss_power_spectrum(&planck, 0.1, 0.0, A_s);
    CHECK(Pk > 0.0, "P(k) > 0");
    double Pk_higher = lss_power_spectrum(&planck, 0.2, 0.0, A_s);
    CHECK(Pk > Pk_higher, "P(k) decreasing with k");
    double Delta2 = lss_delta2k(&planck, 0.1, 0.0, A_s);
    CHECK(Delta2 > 0.0 && Delta2 < 1.0, "Delta^2(k=0.1) in range");
    double Pk_z1 = lss_power_spectrum(&planck, 0.1, 1.0, A_s);
    CHECK(Pk_z1 < Pk, "P(k,z=1) < P(k,z=0)");

    printf("\nL1: Power Spectrum Full\n");
    PowerSpectrumResult psr = lss_power_spectrum_full(&planck, 0.1, 0.0, A_s);
    CHECK_NEAR(psr.k, 0.1, 1e-10, "k stored");
    CHECK_NEAR(psr.z, 0.0, 1e-10, "z stored");
    CHECK(psr.T_k > 0.0 && psr.T_k <= 1.0, "T(k) in [0,1]");

    printf("\nL3: Primordial Spectrum\n");
    double D2R = lss_primordial_spectrum(&planck, 0.05, 0.05);
    CHECK(D2R > 0.0, "Delta2_R(k_piv) > 0");
    double D2R_2 = lss_primordial_spectrum(&planck, 0.1, 0.05);
    CHECK(D2R_2 > 0.0, "Delta2_R(k=0.1) > 0");

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}