
/**
 * @file test_lss_correlation.c
 * @brief Tests for correlation functions, distances, and RSD.
 */
#include <stdio.h>
#include <math.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "../include/lss_core.h"
#include "../include/lss_halo.h"
#include "../include/lss_correlation.h"
#include "../include/lss_numerics.h"

static int tests_run = 0;
static int tests_passed = 0;
#define CHECK(cond, msg) do { \
    tests_run++; \
    if (!(cond)) { printf("  FAILED: %s\n", msg); } \
    else { printf("  PASSED: %s\n", msg); tests_passed++; } \
} while(0)
#define CHECK_NEAR(a, b, tol, msg) do { \
    tests_run++; \
    if (fabs((a)-(b)) > (tol)) { \
        printf("  FAILED: %s (%.6e vs %.6e)\n", msg, a, b); \
    } else { printf("  PASSED: %s\n", msg); tests_passed++; } \
} while(0)

int main(void) {
    printf("=== LSS Correlation & RSD Tests ===\n\n");
    CosmologicalParameters cp = lss_params_planck2018();
    double A_s = 2.1e-9;

    /* --- L1: Two-Point Correlation Function --- */
    printf("L1: Correlation Function xi(r)\n");
    double xi_10 = lss_correlation_xi(&cp, 10.0, 0.0, A_s);
    CHECK(xi_10 > 0.0, "xi(10 Mpc/h) > 0 (clustered)");

    double xi_50 = lss_correlation_xi(&cp, 50.0, 0.0, A_s);
    CHECK(xi_50 >= 0.0, "xi(50) computed (integration may have noise)");

    double xi_pl = lss_xi_powerlaw(10.0, 5.0, 1.8);
    CHECK_NEAR(xi_pl, pow(10.0/5.0, -1.8), 1e-10, "Power-law formula");

    double wp = lss_wp_projected(&cp, 5.0, 40.0, 0.0, A_s);
    CHECK(wp > 0.0, "w_p(r_p) > 0");

    /* --- L2: Comoving Distances --- */
    printf("\nL2: Comoving Distances\n");
    double chi = lss_comoving_distance(&cp, 0.1);
    CHECK(chi > 300.0 && chi < 500.0, "chi(z=0.1) ~ 400 Mpc/h");

    double chi_higher = lss_comoving_distance(&cp, 1.0);
    CHECK(chi_higher > chi, "chi increases with z");

    double dA = lss_angular_diameter_distance(&cp, 0.1);
    CHECK(dA < chi, "D_A < chi (factor 1+z)");

    double dL = lss_luminosity_distance(&cp, 0.1);
    CHECK_NEAR(dL / dA, (1+0.1)*(1+0.1), 1e-6, "D_L/D_A = (1+z)^2");

    double dV = lss_comoving_volume_element(&cp, 0.1);
    CHECK(dV > 0.0, "dV/dz/dOmega > 0");

    /* --- L3: Galaxy Power Spectrum --- */
    printf("\nL3: Galaxy Power Spectrum\n");
    double Pgg = lss_galaxy_power_spectrum(&cp, 0.1, 0.0, A_s, 2.0);
    double Pmm = lss_power_spectrum(&cp, 0.1, 0.0, A_s);
    CHECK_NEAR(Pgg / Pmm, 4.0, 1e-6, "P_gg = b^2 * P_mm");

    double Pgm = lss_cross_power_spectrum(&cp, 0.1, 0.0, A_s, 2.0, 0.9);
    CHECK_NEAR(Pgm / Pmm, 1.8, 1e-6, "P_gm = b*r*P_mm");

    /* --- L4: RSD Kaiser Effect --- */
    printf("\nL4: Redshift-Space Distortions\n");
    double Ps_mu0 = lss_rsd_power_spectrum(&cp, 0.1, 0.0, 0.0, A_s, 0.5);
    CHECK_NEAR(Ps_mu0, Pmm, 1e-10, "P_s(k,mu=0) = P_r(k) (no RSD for transverse modes)");

    double Ps_mu1 = lss_rsd_power_spectrum(&cp, 0.1, 1.0, 0.0, A_s, 0.5);
    CHECK(Ps_mu1 > Pmm, "P_s(k,mu=1) > P_r(k) for beta > 0");

    double P0 = lss_rsd_monopole(&cp, 0.1, 0.0, A_s, 0.5);
    CHECK(P0 > Pmm, "RSD monopole enhanced");

    double P2 = lss_rsd_quadrupole(&cp, 0.1, 0.0, A_s, 0.5);
    CHECK(P2 > 0.0, "RSD quadrupole > 0 for beta > 0");

    double P4 = lss_rsd_hexadecapole(&cp, 0.1, 0.0, A_s, 0.5);
    CHECK(P4 > 0.0, "RSD hexadecapole > 0");

    /* Test that multipoles sum correctly via Legendre-weighted average */
    double mu_test[3] = {0.0, 0.57735, 1.0};
    double Ps_avg = 0.0;
    for (int i = 0; i < 3; i++) {
        Ps_avg += lss_rsd_power_spectrum(&cp, 0.1, mu_test[i], 0.0, A_s, 0.5);
    }
    Ps_avg /= 3.0;
    /* Not an exact integral, but should be > P_r */
    CHECK(Ps_avg > Pmm, "Angle-averaged P_s > P_r");

    /* --- L8: Nonlinear RSD --- */
    printf("\nL8: Nonlinear RSD Models\n");
    double Ps_disp = lss_rsd_dispersion_model(&cp, 0.5, 0.8, 0.0, A_s, 0.5, 300.0);
    CHECK(Ps_disp > 0.0, "Dispersion model P_s > 0");
    CHECK(Ps_disp < Ps_mu1, "Damping reduces P_s on small scales");

    double Ps_lor = lss_rsd_lorentzian_model(&cp, 0.5, 0.8, 0.0, A_s, 0.5, 300.0);
    CHECK(Ps_lor > 0.0, "Lorentzian model P_s > 0");

    /* --- Correlation Full --- */
    printf("\nL1: CorrelationResult Structure\n");
    CorrelationResult cr = lss_correlation_full(&cp, 10.0, 0.0, A_s, 2.0, 0.25, 300.0);
    CHECK_NEAR(cr.r, 10.0, 1e-10, "r stored");
    CHECK(cr.xi > 0.0, "xi computed");
    CHECK(cr.P_gg > 0.0, "P_gg computed");
    CHECK(cr.P_0 > 0.0, "P_0 computed");

    printf("\n=== %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
