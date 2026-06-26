/**
 * @file test_inflation.c
 * @brief Comprehensive test suite for mini-inflation module.
 *
 * Tests cover all core APIs: slow-roll parameters, e-folds, potentials,
 * power spectra, spectral indices, CMB constraints, reheating, and
 * quantum fluctuations.
 *
 * Each test validates a specific physical prediction against known
 * analytic results or Planck 2018 data.
 */

#include "inflation.h"
#include "inflation_potentials.h"
#include "inflation_perturbations.h"
#include "inflation_observables.h"
#include <assert.h>
#include <stdio.h>
#include <math.h>
#include <stdlib.h>

#define M_PL_TEST 1.0  /* Work in reduced Planck units for tests */

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name, expr) do { \
    if (expr) { tests_passed++; } \
    else { fprintf(stderr, "FAIL: %s (line %d)\n", name, __LINE__); tests_failed++; } \
} while(0)

#define TEST_FEQ(name, val, ref, tol) do { \
    if (fabs((val) - (ref)) <= (tol)) { tests_passed++; } \
    else { \
        fprintf(stderr, "FAIL: %s: got %.6e, expected %.6e (line %d)\n", \
                name, (val), (ref), __LINE__); \
        tests_failed++; \
    } \
} while(0)

/* Wrapper globals for function pointer signature bridging */
static const InflatonPotential *test_pot = NULL;

static double test_wrap_V(double phi)  { return test_pot->V(phi, test_pot->params); }
static double test_wrap_dV(double phi) { return test_pot->dV(phi, test_pot->params); }

/* ============================================================================
 * L1: Constants Initialization
 * ============================================================================ */
static void test_constants(void)
{
    CosmoConstants c;
    cosmo_constants_init(&c);

    TEST("M_pl positive", c.M_pl > 0.0);
    TEST("M_pl correct order", fabs(c.M_pl - 2.435e18) < 1e16);
    TEST("H0 ~ 67.4", fabs(c.H0 - 67.4) < 1.0);
    TEST("Omega_L0 ~ 0.685", fabs(c.Omega_L0 - 0.685) < 0.01);
}

/* ============================================================================
 * L2: Slow-Roll Parameters — Analytic Checks
 * ============================================================================ */
static void test_slowroll(void)
{
    /* For V = ½m²φ² with m=1, M_pl=1:
     * ε = 2M_pl²/φ², η = 2M_pl²/φ² = ε */
    double V  = 0.5 * 1.0 * 10.0 * 10.0;  /* φ=10, m=1 */
    double dV = 1.0 * 1.0 * 10.0;          /* m²φ */
    double d2V = 1.0 * 1.0;                 /* m² */

    double eps = slow_roll_epsilon(V, dV, 1.0);
    double eta = slow_roll_eta(V, d2V, 1.0);

    /* Analytic: ε = 2/φ² = 2/100 = 0.02, η = 2/φ² = 0.02 */
    TEST_FEQ("epsilon quadratic", eps, 0.02, 1e-10);
    TEST_FEQ("eta quadratic", eta, 0.02, 1e-10);

    /* Spectral index: n_s = 1 - 6ε + 2η = 1 - 0.08 = 0.92 */
    double ns = spectral_index_ns(eps, eta);
    TEST_FEQ("n_s quadratic N=50", ns, 0.92, 1e-10);

    /* Tensor-to-scalar ratio: r = 16ε = 0.32 */
    double r = tensor_to_scalar_ratio(eps);
    TEST_FEQ("r quadratic", r, 0.32, 1e-10);

    /* Consistency relation: r = -8 n_T */
    double nt = tensor_spectral_index(eps);
    TEST_FEQ("n_T = -2ε", nt, -0.04, 1e-10);
    double cons = consistency_relation_residual(r, nt);
    TEST_FEQ("consistency relation", cons, 0.0, 1e-10);

    /* xi² for quadratic: V'''=0 → xi²=0 */
    double xi2 = slow_roll_xi2(V, dV, 0.0, 1.0);
    TEST_FEQ("xi2 quadratic", xi2, 0.0, 1e-10);
}

/* ============================================================================
 * L5: E-fold Formulas — Analytic vs Numerical
 * ============================================================================ */
static void test_efolds(void)
{
    double M = 1.0;
    double phi = 15.0;  /* super-Planckian, N ≈ 55 */

    /* Quadratic analytic: N = φ²/4 - 1/2 = 225/4 - 0.5 = 55.75 */
    double N_ana = e_folds_quadratic_analytic(phi, M);
    TEST_FEQ("e-folds quadratic analytic", N_ana, 55.75, 0.01);

    /* Numerical integration should match */
    double p[6] = {1.0, 0, 0, 0, 0, 0};
    InflatonPotential pot;
    inflaton_potential_create(POT_QUADRATIC, p, &pot);
    test_pot = &pot;

    double phi_end = end_of_inflation_field(phi, 0.1, test_wrap_V, test_wrap_dV, M, 1e-10, 100);
    double N_num = e_folds_slow_roll(phi, phi_end, test_wrap_V, test_wrap_dV, M, 500);
    TEST_FEQ("e-folds numerical vs analytic", N_num, N_ana, 0.1);

    /* Quartic: N = φ²/8 - 1 = 225/8 - 1 = 27.125 */
    double N_q_ana = e_folds_quartic_analytic(phi, M);
    TEST_FEQ("e-folds quartic analytic", N_q_ana, 27.125, 0.01);

    /* Field from e-folds should invert */
    double phi_back = field_from_efolds_quadratic(N_ana, M);
    TEST_FEQ("field from N quadratic", phi_back, phi, 0.01);
}

/* ============================================================================
 * L6: Inflaton Potentials
 * ============================================================================ */
static void test_potentials(void)
{
    double p[6];
    InflatonPotential pot;

    /* Quadratic: V = ½m²φ² with m=1, φ=2 → V=2 */
    p[0] = 1.0; p[1] = p[2] = p[3] = p[4] = p[5] = 0.0;
    inflaton_potential_create(POT_QUADRATIC, p, &pot);
    TEST("quadratic name", pot.name != NULL);
    double Vv, dVv, d2Vv;
    inflaton_potential_eval_all(&pot, 2.0, &Vv, &dVv, &d2Vv);
    TEST_FEQ("V quadratic φ=2", Vv, 2.0, 1e-10);
    TEST_FEQ("dV quadratic φ=2", dVv, 2.0, 1e-10);
    TEST_FEQ("d2V quadratic", d2Vv, 1.0, 1e-10);

    /* Quartic: V = λφ⁴/4 with λ=1, φ=2 → V=4 */
    p[0] = 1.0; /* λ */
    inflaton_potential_create(POT_QUARTIC, p, &pot);
    inflaton_potential_eval_all(&pot, 2.0, &Vv, &dVv, &d2Vv);
    TEST_FEQ("V quartic φ=2", Vv, 4.0, 1e-10);
    TEST_FEQ("dV quartic φ=2", dVv, 8.0, 1e-10);

    /* Starobinsky */
    p[0] = 1.0;  /* Λ */
    p[1] = 1.0;  /* M_pl scale */
    inflaton_potential_create(POT_STAROBINSKY, p, &pot);
    inflaton_potential_eval_all(&pot, 5.0, &Vv, &dVv, &d2Vv);
    TEST("V starobinsky > 0", Vv > 0.0);
    TEST("V starobinsky < Λ⁴", Vv < 1.0);

    /* Natural inflation at minimum: V(0) = 0 */
    p[0] = 1.0; p[1] = 10.0;
    inflaton_potential_create(POT_NATURAL, p, &pot);
    Vv = pot.V(0.0, pot.params);
    TEST_FEQ("V natural φ=0", Vv, 2.0, 1e-10);  /* Λ⁴(1+cos(0)) = 2Λ⁴=2 */

    /* α-attractor at origin: V(0) = 0 */
    p[0] = 1.0; p[1] = 1.0; p[2] = 1.0;
    inflaton_potential_create(POT_ALPHA_ATTRACTOR, p, &pot);
    Vv = pot.V(0.0, pot.params);
    TEST_FEQ("V alpha-attractor φ=0", Vv, 0.0, 1e-10);
}

/* ============================================================================
 * L2: Scalar Power Spectrum — Planck Normalization
 * ============================================================================ */
static void test_power_spectrum(void)
{
    PowerSpectrum ps;
    power_spectrum_init_planck2018(&ps);

    TEST("A_s > 0", ps.A_s > 0.0);
    TEST("n_s < 1 (red tilt)", ps.n_s < 1.0);
    TEST("n_s > 0.9", ps.n_s > 0.9);
    TEST("r initially 0 (no tensors)", ps.r == 0.0);

    /* P_R(k_pivot) should equal A_s */
    double Pk = scalar_power(&ps, ps.k_pivot);
    TEST_FEQ("P_R(k_pivot) = A_s", Pk, ps.A_s, 1e-15);

    /* Amplitude from slow-roll: V/ε sets A_s */
    double V = 1e-12;
    double eps = 0.01;
    double As = scalar_amplitude(V, eps, 1.0);
    TEST("scalar amplitude positive", As > 0.0);

    /* ln(10^10 A_s) */
    double lnAs = ln_10e10_As(V, eps, 1.0);
    TEST("ln(10^10 A_s) finite", isfinite(lnAs));

    /* Running: α_s sign */
    double a_s = running_spectral_index(0.01, 0.02, 0.001);
    /* α_s = -16*0.01*0.02 + 24*0.0001 + 2*0.001 = -0.0032+0.0024+0.002=0.0012 */
    TEST("alpha_s computed", isfinite(a_s));
}

/* ============================================================================
 * L7: CMB Constraints
 * ============================================================================ */
static void test_cmb_constraints(void)
{
    CMBConstraints cmb;
    cmb_constraints_planck2018(&cmb);

    TEST("Planck ns sigma finite", cmb.ns_sigma > 0.0);
    TEST("Planck r upper > 0", cmb.r_upper > 0.0);

    /* χ² for Planck best-fit should be 0 */
    double chi2 = chi2_ns(cmb.ns_mean, &cmb);
    TEST_FEQ("chi2 at best-fit", chi2, 0.0, 1e-10);

    /* 5σ deviation should give χ² ≈ 25 */
    double chi2_5sigma = chi2_ns(cmb.ns_mean + 5.0 * cmb.ns_sigma, &cmb);
    TEST_FEQ("chi2 at 5σ", chi2_5sigma, 25.0, 0.1);

    /* Check compatibility */
    PowerSpectrum ps;
    power_spectrum_init_planck2018(&ps);
    ps.n_s = 0.9649;
    ps.r   = 0.01;
    ps.has_tensors = 1;
    int compat = is_planck_compatible_1sigma(&ps, &cmb);
    TEST("Planck compatible at 1σ", compat == 1);

    /* Ruled-out r */
    ps.r = 0.5;
    int exceed = r_exceeds_bound(ps.r, &cmb);
    TEST("r=0.5 exceeds bound", exceed == 1);

    /* BK18 tighter r bound */
    cmb_constraints_bk18(&cmb);
    TEST("BK18 r upper < Planck", cmb.r_upper < 0.056);
}

/* ============================================================================
 * L4: Friedmann and Klein-Gordon
 * ============================================================================ */
static void test_friedmann(void)
{
    double M = 1.0;
    double rho = 1.0;
    double H = friedmann_hubble(rho, M);
    TEST_FEQ("H = sqrt(rho/3)", H, sqrt(1.0/3.0), 1e-10);

    /* During SR: p ≈ -ρ, ä/a > 0 */
    double acc = friedmann_acceleration(rho, -rho, M);
    TEST("acceleration positive for p=-rho", acc > 0.0);

    /* Non-accelerating: p = -rho/3 */
    acc = friedmann_acceleration(rho, -rho/3.0, M);
    TEST_FEQ("accel zero for p=-rho/3", acc, 0.0, 1e-10);

    /* Deceleration: p=0 (dust) */
    acc = friedmann_acceleration(rho, 0.0, M);
    TEST("accel negative for dust", acc < 0.0);
}

/* ============================================================================
 * L5: RK4 Integration
 * ============================================================================ */
static void test_rk4(void)
{
    double p[6] = {1.0, 0, 0, 0, 0, 0};
    InflatonPotential pot;
    inflaton_potential_create(POT_QUADRATIC, p, &pot);
    test_pot = &pot;

    double phi = 15.0;
    double phi_dot = -0.01;  /* small initial velocity */
    double phi_init = phi;

    inflaton_rk4_step(&phi, &phi_dot, 0.01, test_wrap_V, test_wrap_dV, 1.0);

    /* Field should decrease (roll down) */
    TEST("phi decreases (rolls down)", phi < phi_init);

    /* RK4 step should not crash */
    TEST("phi finite after RK4", isfinite(phi));
    TEST("phi_dot finite after RK4", isfinite(phi_dot));
}

/* ============================================================================
 * L7: Reheating
 * ============================================================================ */
static void test_reheating(void)
{
    /* Reheating temperature */
    double T_rh = reheating_temperature(1e-20, 106.75, 1.0);
    TEST("T_RH finitistic", isfinite(T_rh) && T_rh > 0.0);

    /* Max reheating temperature */
    double T_max = reheating_temperature_max(1e-12, 106.75);
    TEST("T_max > T_rh", T_max > T_rh);

    /* E-folds of reheating */
    double N_reh = reheating_efolds(1e-12, 1e-24, 0.0);
    TEST("N_reh positive", N_reh > 0.0);

    /* Pivot e-folds */
    double N_star = pivot_efolds_with_reheating(0.01, 1e16, 106.75, 0.0, 5.0);
    TEST("N_* ~ 50-60", N_star > 45.0 && N_star < 65.0);
}

/* ============================================================================
 * L3+L8: Quantum Fluctuations and Non-Gaussianity
 * ============================================================================ */
static void test_quantum(void)
{
    /* Quantum fluctuation */
    double dphi = quantum_fluctuation_rms(1.0);
    TEST("δφ = H/(2π)", fabs(dphi - 1.0/(2.0*M_PI)) < 1e-10);

    /* Curvature perturbation */
    double zeta = curvature_perturbation(1.0, dphi, -0.1);
    TEST("ζ finite", isfinite(zeta));

    /* Bunch-Davies mode at horizon crossing */
    double v_mag = bunch_davies_mode_magnitude(1.0, -1.0);
    TEST("|v_k| > 0 at horizon", v_mag > 0.0);

    /* f_NL local: single-field prediction */
    double fNL = fNL_local(0.965);
    TEST("fNL_local small", fabs(fNL) < 0.1);

    /* f_NL equilateral: canonical = small */
    double fNL_eq = fNL_equilateral(1.0);
    TEST("fNL_equil small for cs=1", fabs(fNL_eq) < 0.1);

    /* DBI: f_NL enhanced at low c_s */
    double fNL_dbi = fNL_equilateral(0.1);
    TEST("fNL_equil large for cs=0.1", fNL_dbi > 1.0);
}

/* ============================================================================
 * L8-L9: Eternal Inflation and Stochastic Effects
 * ============================================================================ */
static void test_eternal(void)
{
    /* Not eternal for slow-roll */
    int eternal = is_eternal_inflation(0.1, 0.01);
    TEST("not eternal for typical SR", eternal == 0);

    /* Large H, small V' → eternal */
    eternal = is_eternal_inflation(10.0, 1e-6);
    /* H/(2π) ≈ 1.59, |V'|/(3H²) = 1e-6/(300) ≈ 3.3e-9 → eternal! */
    TEST("eternal for large H", eternal == 1);

    /* Eternal from power spectrum */
    TEST("not eternal As~2e-9", eternal_from_power_spectrum(2e-9) == 0);
    TEST("eternal As>1", eternal_from_power_spectrum(5.0) == 1);

    /* Classicality */
    double C = classicality_parameter(0.05, -0.1);
    TEST("C large superhorizon", C > 1.0);

    /* Squeezing */
    double r_k = squeezing_parameter(0.05, -1.0);
    TEST("squeezing positive", r_k > 0.0);
}

/* ============================================================================
 * L5: Hamilton-Jacobi Formalism
 * ============================================================================ */
static void test_hamilton_jacobi(void)
{
    /* Test: V(φ) = 3M_pl² H² - 2M_pl⁴ H'²
     * For H = H₀ exp(-φ/√2): dH/dφ = -H/√2
     * V = 3H² - 2(H²/2) = 3H² - H² = 2H² → this gives exponential potential
     */
    double H = 1.0;
    double dH = -1.0 / sqrt(2.0);
    double V = potential_from_hubble(H, dH, 1.0);
    TEST_FEQ("HJ: V from H and H'", V, 2.0, 1e-10);

    /* dV/dφ */
    double d2H = H / 2.0;
    double dV = potential_derivative_from_hubble(H, dH, d2H, 1.0);
    TEST("dV from HJ finite", isfinite(dV));
}

/* ============================================================================
 * Main
 * ============================================================================ */
int main(void)
{
    printf("=== mini-inflation Test Suite ===\n\n");

    printf("[L1] Constants...\n");
    test_constants();

    printf("[L2] Slow-Roll Parameters...\n");
    test_slowroll();

    printf("[L4] Friedmann Equations...\n");
    test_friedmann();

    printf("[L5] E-Folds...\n");
    test_efolds();

    printf("[L5] RK4 Integration...\n");
    test_rk4();

    printf("[L5] Hamilton-Jacobi...\n");
    test_hamilton_jacobi();

    printf("[L6] Inflaton Potentials...\n");
    test_potentials();

    printf("[L2] Power Spectrum...\n");
    test_power_spectrum();

    printf("[L7] CMB Constraints...\n");
    test_cmb_constraints();

    printf("[L7] Reheating...\n");
    test_reheating();

    printf("[L8] Quantum Fluctuations & Non-Gaussianity...\n");
    test_quantum();

    printf("[L9] Eternal Inflation & Stochastic...\n");
    test_eternal();

    printf("\n=== Results: %d passed, %d failed ===\n",
           tests_passed, tests_failed);

    return tests_failed > 0 ? 1 : 0;
}
