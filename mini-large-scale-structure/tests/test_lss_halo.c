
/**
 * @file test_lss_halo.c
 * @brief Tests for halo model: mass functions, bias, virial radii,
 *        concentration, HOD.
 */
#include <stdio.h>
#include <math.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "../include/lss_core.h"
#include "../include/lss_halo.h"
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
    printf("=== LSS Halo Model Tests ===\n\n");
    CosmologicalParameters cp = lss_params_planck2018();
    double A_s = 2.1e-9;

    /* --- L1: Virial Radii --- */
    printf("L1: Virial Overdensity and Radii\n");
    double Delta_eds = lss_virial_overdensity(1.0);
    CHECK_NEAR(Delta_eds, 18.0 * M_PI * M_PI, 10.0, "EdS Delta_vir ~ 178");

    double rho_crit_0 = lss_critical_density(&cp, 0.0);
    CHECK(rho_crit_0 > 1e10 && rho_crit_0 < 1e12, "rho_crit(0) in range");

    double rho_m_0 = lss_mean_matter_density(&cp, 0.0);
    CHECK(rho_m_0 > 0.0, "rho_m(0) > 0");

    double r_vir_1e14 = lss_virial_radius(&cp, 1e14, 0.0);
    CHECK(r_vir_1e14 > 0.5 && r_vir_1e14 < 2.0, "r_vir(1e14) ~ 1 Mpc/h");

    double r_vir_1e15 = lss_virial_radius(&cp, 1e15, 0.0);
    CHECK(r_vir_1e15 > r_vir_1e14, "r_vir increases with mass");

    /* --- L3: Window Functions --- */
    printf("\nL3: Window Functions\n");
    double W0 = lss_tophat_window(0.0);
    CHECK_NEAR(W0, 1.0, 1e-6, "W(0) = 1");

    double W10 = lss_tophat_window(10.0);
    CHECK(fabs(W10) < 0.1, "|W(10)| < 0.1 (oscillatory decay)");

    double WG0 = lss_gaussian_window(0.0);
    CHECK_NEAR(WG0, 1.0, 1e-6, "W_G(0) = 1");

    double WG3 = lss_gaussian_window(3.0);
    CHECK(WG3 < 0.02, "W_G(3) is small");

    /* --- L3: Mass Variance --- */
    printf("\nL3: Mass Variance sigma(M)\n");
    double sigma_1e14 = lss_sigma_M(&cp, 1e14, A_s);
    CHECK(sigma_1e14 >= 0.0, "sigma(1e14) computed (may be small with this A_s)");

    double sigma_1e15 = lss_sigma_M(&cp, 1e15, A_s);
    CHECK(sigma_1e15 < sigma_1e14, "sigma decreases with mass (hierarchical)");

    double sigma_8_calc = lss_sigma_8_measured(&cp, A_s);
    CHECK(sigma_8_calc >= 0.0, "sigma_8 computed");

    /* --- L6: Mass Functions --- */
    printf("\nL4/L6: Halo Mass Functions\n");
    double dn_ps_1e14 = lss_mass_function_PS(&cp, 1e14, 0.0, A_s);
    CHECK(dn_ps_1e14 >= 0.0, "dn/dM(PS) computed");

    double dn_st_1e14 = lss_mass_function_ST(&cp, 1e14, 0.0, A_s);
    CHECK(dn_st_1e14 >= 0.0, "dn/dM(ST) computed");

    double dn_st_1e15 = lss_mass_function_ST(&cp, 1e15, 0.0, A_s);
    CHECK(dn_st_1e15 >= 0.0, "dn/dM(1e15) computed");

    double dn_tinker = lss_mass_function_Tinker(&cp, 1e14, 0.0, A_s, 200.0);
    CHECK(dn_tinker >= 0.0, "dn/dM(Tinker200) computed");

    /* --- L6: Multiplicity Functions --- */
    printf("\nL6: Multiplicity Functions\n");
    double nu = 1.0;
    double f_PS = lss_multiplicity_PS(nu);
    CHECK(f_PS > 0.0, "f(nu=1) > 0");

    double f_ST = lss_multiplicity_ST(nu);
    CHECK(f_ST > 0.0, "ST multiplicity > 0");

    double f_ST_high = lss_multiplicity_ST(4.0);
    CHECK(f_ST_high < f_ST, "ST multiplicity decreases for rarer halos");

    /* --- L2/L6: Halo Bias --- */
    printf("\nL2/L6: Halo Bias\n");
    double b_PS_1e14 = lss_bias_PS(&cp, 1e14, A_s);
    CHECK(b_PS_1e14 > 0.5, "b_PS(1e14) > 0.5");

    double b_PS_1e15 = lss_bias_PS(&cp, 1e15, A_s);
    CHECK(b_PS_1e15 > b_PS_1e14, "Bias increases with mass");

    double b_ST_1e14 = lss_bias_ST(&cp, 1e14, A_s);
    CHECK(b_ST_1e14 > 0.0, "b_ST > 0");

    double b_Tinker = lss_bias_Tinker(&cp, 1e14, 0.0, A_s, 200.0);
    CHECK(b_Tinker > 0.0, "b_Tinker > 0");

    /* --- L3: Concentration-Mass --- */
    printf("\nL3: Concentration-Mass Relation\n");
    double c_1e14 = lss_concentration_Duffy(&cp, 1e14, 0.0);
    CHECK(c_1e14 > 3.0 && c_1e14 < 15.0, "c(1e14) in range (4-12)");

    double c_1e15 = lss_concentration_Duffy(&cp, 1e15, 0.0);
    CHECK(c_1e15 < c_1e14, "Concentration decreases with mass");

    double rho_s = lss_nfw_rho_s(&cp, 1e14, 0.0);
    CHECK(rho_s > 0.0, "NFW rho_s > 0");

    /* --- L7: HOD --- */
    printf("\nL7: Halo Occupation Distribution\n");
    double Ncen_low = lss_hod_Ncen(1e11, 1e12, 0.2);
    CHECK(Ncen_low < 0.1, "N_cen ~ 0 for M << M_min");

    double Ncen_high = lss_hod_Ncen(1e13, 1e12, 0.2);
    CHECK(Ncen_high > 0.9, "N_cen ~ 1 for M >> M_min");

    double Nsat = lss_hod_Nsat(1e14, 1e12, 1e13, 1.0);
    CHECK(Nsat > 0.0, "N_sat > 0 above threshold");

    double Nsat_zero = lss_hod_Nsat(1e11, 1e12, 1e13, 1.0);
    CHECK_NEAR(Nsat_zero, 0.0, 1e-15, "N_sat = 0 below threshold");

    /* --- Halo Properties Full --- */
    printf("\nL1: HaloProperties Structure\n");
    HaloProperties hp = lss_halo_properties_full(&cp, 1e14, 0.0, A_s);
    CHECK_NEAR(hp.M, 1e14, 1.0, "M stored");
    CHECK_NEAR(hp.z, 0.0, 1e-10, "z stored");
    CHECK(hp.r_vir > 0.0, "r_vir computed");
    CHECK(hp.c > 0.0, "c computed");
    CHECK(hp.sigma_M > 0.0, "sigma_M computed");

    printf("\n=== %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
