/* tests/test_blackbody.c - Tests for CMB blackbody spectrum */
#include "cmb_blackbody.h"
#include <stdio.h>
#include <assert.h>
#include <math.h>

static int tests_run = 0;
static int tests_passed = 0;
#define TEST(name) do { tests_run++; printf("  %s... ", name); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)
#define CHECK(cond) do { if (!(cond)) { printf("FAIL at line %d: %s\n", __LINE__, #cond); return 1; } } while(0)

int test_planck_nu(void) {
    TEST("Planck B_nu at peak");
    double B = cmb_spectral_radiance_nu(160.23e9, 2.7255);
    CHECK(B > 0.0);
    CHECK(B < 1.0e-17);
    PASS();
    return 0;
}

int test_planck_limits(void) {
    TEST("Planck limits");
    double B_low = cmb_spectral_radiance_nu(1.0, 2.7255);
    double B_high = cmb_spectral_radiance_nu(1.0e15, 2.7255);
    CHECK(B_low >= 0.0);
    CHECK(B_high < 1.0e-30);
    PASS();
    return 0;
}

int test_stefan_boltzmann(void) {
    TEST("Stefan-Boltzmann law");
    double u = cmb_energy_density(2.7255);
    CHECK(u > 4.0e-14);
    CHECK(u < 4.3e-14);
    double u2 = cmb_energy_density(2.0);
    CHECK(u2 < u);
    PASS();
    return 0;
}

int test_photon_density(void) {
    TEST("Photon number density");
    double n = cmb_photon_number_density(2.7255);
    CHECK(n > 4.0e8);
    CHECK(n < 4.3e8);
    PASS();
    return 0;
}

int test_wien_law(void) {
    TEST("Wien displacement law");
    double lambda = cmb_wien_peak_wavelength(2.7255);
    double nu = cmb_wien_peak_frequency(2.7255);
    CHECK(lambda > 0.001);
    CHECK(lambda < 0.002);
    CHECK(nu > 1.5e11);
    CHECK(nu < 1.7e11);
    PASS();
    return 0;
}

int test_distortion_func(void) {
    TEST("Spectral distortion function");
    double g_null = cmb_spectral_distortion_func(3.83);
    CHECK(fabs(g_null) < 0.01);
    double g_low = cmb_spectral_distortion_func(0.1);
    CHECK(g_low < 0.0);
    PASS();
    return 0;
}

int test_blackbody_init(void) {
    TEST("CMB blackbody init");
    CMBBlackbody bb = cmb_blackbody_init();
    CHECK(fabs(bb.temperature - 2.7255) < 0.001);
    CHECK(bb.energy_density > 0.0);
    CHECK(bb.pressure > 0.0);
    PASS();
    return 0;
}

int test_temperature_redshift(void) {
    TEST("Temperature at redshift");
    double T1000 = cmb_temperature_at_redshift(1000.0);
    CHECK(T1000 > 2700.0);
    CHECK(T1000 < 2800.0);
    PASS();
    return 0;
}

int main(void) {
    printf("Running CMB blackbody tests...\n");
    test_planck_nu();
    test_planck_limits();
    test_stefan_boltzmann();
    test_photon_density();
    test_wien_law();
    test_distortion_func();
    test_blackbody_init();
    test_temperature_redshift();
    printf("\n%d/%d tests passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
