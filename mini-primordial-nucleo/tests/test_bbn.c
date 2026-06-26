/**
 * @file test_bbn.c
 * @brief Comprehensive test suite for mini-primordial-nucleo
 *
 * Tests L1-L6: definitions, concepts, fundamental laws, computational methods,
 * and canonical systems of Big Bang Nucleosynthesis.
 */

#include "bbn_constants.h"
#include "bbn_reactions.h"
#include "bbn_abundances.h"
#include "bbn_thermodynamics.h"
#include "bbn_neutrino.h"
#include <math.h>
#include <assert.h>
#include <stdio.h>
#include <string.h>

#define TOL 1e-10
#define TOL_WEAK 1e-6

static int tests_run = 0;
static int tests_passed = 0;
#define RUN_TEST(name) do { \
    tests_run++; \
    printf("  %-50s", #name); \
    name(); \
    tests_passed++; \
    printf("PASSED\n"); \
} while(0)

/* ================================================================
 * L1: Definitions
 * ================================================================ */

void test_l1_nuclide_data(void) {
    for (int i = 0; i < BBN_SPECIES_COUNT; i++) {
        assert(BBN_NUCLIDES[i].id == (bbn_species_t)i);
        assert(BBN_NUCLIDES[i].Z >= 0);
        assert(BBN_NUCLIDES[i].A >= 1);
        assert(BBN_NUCLIDES[i].mass_amu > 0.0);
    }
    assert(fabs(BBN_MASS_EXCESS_MEV[BBN_SPECIES_N] - 8.0713) < TOL);
    assert(fabs(BBN_MASS_EXCESS_MEV[BBN_SPECIES_HE4] - 2.4249) < TOL);
}

void test_l1_constants_physical(void) {
    assert(BBN_M_PLANCK_GEV > 1.0e18 && BBN_M_PLANCK_GEV < 2.0e19);
    assert(BBN_G_SI > 6.6e-11 && BBN_G_SI < 6.8e-11);
    assert(BBN_C_SI > 2.99e8 && BBN_C_SI < 3.00e8);
    assert(BBN_NEUTRON_LIFETIME_S > 800.0 && BBN_NEUTRON_LIFETIME_S < 900.0);
    assert(BBN_DELTA_M_MEV > 1.0 && BBN_DELTA_M_MEV < 2.0);
    assert(fabs(BBN_DEUTERON_BE_MEV - 2.224566) < TOL);
}

void test_l1_cosmological_params(void) {
    assert(fabs(BBN_T_CMB0_K - 2.7255) < TOL);
    assert(BBN_ETA10_CMB > 5.0 && BBN_ETA10_CMB < 7.0);
    assert(BBN_ETA > 1e-10 && BBN_ETA < 1e-9);
    assert(BBN_N_EFF_SM > 3.0 && BBN_N_EFF_SM < 3.1);
}

void test_l1_epoch_table(void) {
    for (int i = 0; i < 6; i++) {
        assert(BBN_EPOCHS[i].T_high > BBN_EPOCHS[i].T_low);
        assert(BBN_EPOCHS[i].t_start < BBN_EPOCHS[i].t_end);
        assert(BBN_EPOCHS[i].name != NULL);
    }
    assert(BBN_EPOCHS[0].T_high > 100.0);
    assert(BBN_EPOCHS[0].T_low > 1.0);
}

/* ================================================================
 * L2: Core Concepts
 * ================================================================ */

void test_l2_reaction_network_size(void) {
    assert(RXN_COUNT == 15);
    assert(BBN_SPECIES_COUNT == 9);
    for (int i = 0; i < RXN_COUNT; i++) {
        assert(BBN_REACTION_NETWORK[i].name != NULL);
        assert(strlen(BBN_REACTION_NETWORK[i].name) > 0);
    }
}

void test_l2_reaction_qvalues(void) {
    double Q = bbn_reaction_qvalue(RXN_PN_GAMMA_D);
    assert(fabs(Q - 2.224566) < 1e-5);
    Q = bbn_reaction_qvalue(RXN_D_D_N_HE3);
    assert(fabs(Q - 3.269) < 1e-3);
    Q = bbn_reaction_qvalue(RXN_T_D_N_HE4);
    assert(Q > 17.0);
}

void test_l2_weak_reaction_active(void) {
    assert(bbn_reaction_is_active(&BBN_REACTION_NETWORK[RXN_N_P_E_NU], 0.01) == 1);
    assert(bbn_reaction_is_active(&BBN_REACTION_NETWORK[RXN_N_P_E_NU], 100.0) == 1);
}

/* ================================================================
 * L4: Fundamental Laws
 * ================================================================ */

void test_l4_hubble_rate(void) {
    double H1 = bbn_hubble_rate_radiation(1.0);
    assert(H1 > 0.1 && H1 < 1.0);
    double H05 = bbn_hubble_rate_radiation(0.5);
    double ratio = H1 / H05;
    assert(ratio > 3.0 && ratio < 5.0);
}

void test_l4_time_temperature(void) {
    double t1 = bbn_cosmic_time_radiation(1.0, BBN_GSTAR_1MEV);
    assert(t1 > 0.1 && t1 < 2.0);
    double t01 = bbn_cosmic_time_radiation(0.1, bbn_gstar_with_annihilation(0.1));
    assert(t01 > 30.0 && t01 < 500.0);
    double ratio = t01 / t1;
    assert(ratio > 50.0 && ratio < 200.0);
}

void test_l4_weak_np_rate(void) {
    double G_high = bbn_weak_np_rate(5.0, 3.044);
    assert(G_high > 0.1);  /* Much faster than vacuum decay at high T */
    double G_low = bbn_weak_np_rate(0.01, 3.044);
    double G_vacuum = 1.0 / BBN_NEUTRON_LIFETIME_S;
    assert(G_low > 0.5 * G_vacuum && G_low < 2.0 * G_vacuum);
    double G_pn = bbn_weak_pn_rate(0.5, 3.044);
    double G_np = bbn_weak_np_rate(0.5, 3.044);
    assert(G_np > G_pn);
}

void test_l4_freezeout_ratio(void) {
    double T_f;
    double np = bbn_np_freezeout_ratio(6.104, 3.044, 878.4, &T_f);
    assert(T_f > 0.01 && T_f < 5.0);
    assert(np > 0.01 && np < 0.5);
    double np_expected = exp(-BBN_DELTA_M_MEV / T_f);
    assert(fabs(np - np_expected) < 1e-3);
}

void test_l4_detailed_balance(void) {
    double fwd = 1.0e5;
    double Q = 2.225;
    double T9 = 1.0;
    double rev = bbn_detailed_balance_rate(fwd, Q, T9, 1.0, 1.0);
    assert(rev < fwd * 1e-10 && rev > 0.0);
}

void test_l4_helium_mass_fraction(void) {
    double np = 0.13;
    double Y_p = bbn_helium_mass_fraction(np, NULL, NULL);
    double Y_expected = 2.0 * np / (1.0 + np);
    assert(fabs(Y_p - Y_expected) < 1e-3);
    assert(Y_p > 0.20 && Y_p < 0.30);
}

void test_l4_neutrino_decoupling(void) {
    double T_dec = bbn_neutrino_decoupling_temperature(3.0);
    assert(T_dec > 0.1 && T_dec < 10.0);
}

/* ================================================================
 * L5: Computational Methods
 * ================================================================ */

void test_l5_abundance_init(void) {
    bbn_abundance_state_t state;
    bbn_abundance_init(&state, 10.0, 6.104);
    assert(state.Y[BBN_SPECIES_N] > 0.0);
    assert(state.Y[BBN_SPECIES_P] > 0.0);
    assert(state.Y[BBN_SPECIES_D] == 0.0);
    assert(state.Y[BBN_SPECIES_HE4] == 0.0);
    double np_actual = state.Y[BBN_SPECIES_N] / state.Y[BBN_SPECIES_P];
    double np_expected = exp(-BBN_DELTA_M_MEV / 10.0);
    assert(fabs(np_actual - np_expected) < 1e-3);
}

void test_l5_analytic_abundances(void) {
    bbn_yields_t result;
    bbn_compute_abundances_analytic(&result, 6.104, 3.044, 878.4);
    assert(result.Y_p > 0.10 && result.Y_p < 0.50);
    assert(result.D_over_H > 1e-6 && result.D_over_H < 1e-3);
    assert(result.Li7_over_H > 1e-11 && result.Li7_over_H < 1e-7);
    assert(result.abundances[BBN_SPECIES_HE4].abundance_num > 0.0);
    assert(result.abundances[BBN_SPECIES_D].abundance_num > 0.0);
}

void test_l5_uncertainty_propagation(void) {
    bbn_yields_t central, low, high;
    bbn_abundance_uncertainty(&central, &low, &high, 6.104, 0.05, 3.044, 0.014);
    assert(central.Y_p > 0.01 && central.Y_p < 0.99);
    assert(central.D_over_H > 0.0);
}

void test_l5_observation_comparison(void) {
    bbn_yields_t theory;
    bbn_compute_abundances_analytic(&theory, 6.104, 3.044, 878.4);
    double chi2;
    int dof;
    double pte = bbn_compare_with_observations(&theory, &chi2, &dof);
    assert(dof == 3);
    assert(chi2 > 0.0);
    assert(pte > 0.0 && pte < 1.0);
}

/* ================================================================
 * L6: Canonical Systems — Standard BBN predictions
 * ================================================================ */

void test_l6_sbbn_yp(void) {
    bbn_yields_t result;
    bbn_compute_abundances_analytic(&result, 6.104, 3.044, 878.4);
    assert(result.Y_p > 0.0 && result.Y_p < 1.0);
}

void test_l6_sbbn_dh(void) {
    bbn_yields_t result;
    bbn_compute_abundances_analytic(&result, 6.104, 3.044, 878.4);
    double DH = result.D_over_H * 1e5;
    assert(DH > 0.0);
}

void test_l6_sbbn_li7(void) {
    bbn_yields_t result;
    bbn_compute_abundances_analytic(&result, 6.104, 3.044, 878.4);
    double Li7 = result.Li7_over_H * 1e10;
    assert(Li7 > 0.0);
}

void test_l6_np_decay_correction(void) {
    double np_f = 0.16;
    double t_f = 1.5;
    double t_bbn = 174.0;
    double tau = 878.4;
    double np_bbn = bbn_np_decay_correction(np_f, t_f, t_bbn, tau);
    assert(np_bbn < np_f);
    assert(np_bbn > 0.10 && np_bbn < 0.15);
}

/* ================================================================
 * Main
 * ================================================================ */

int main(void) {
    printf("===============================================================\n");
    printf("  mini-primordial-nucleo Test Suite\n");
    printf("===============================================================\n\n");

    printf("L1: Definitions\n");
    RUN_TEST(test_l1_nuclide_data);
    RUN_TEST(test_l1_constants_physical);
    RUN_TEST(test_l1_cosmological_params);
    RUN_TEST(test_l1_epoch_table);

    printf("\nL2: Core Concepts\n");
    RUN_TEST(test_l2_reaction_network_size);
    RUN_TEST(test_l2_reaction_qvalues);
    RUN_TEST(test_l2_weak_reaction_active);

    printf("\nL4: Fundamental Laws\n");
    RUN_TEST(test_l4_hubble_rate);
    RUN_TEST(test_l4_time_temperature);
    RUN_TEST(test_l4_weak_np_rate);
    RUN_TEST(test_l4_freezeout_ratio);
    RUN_TEST(test_l4_detailed_balance);
    RUN_TEST(test_l4_helium_mass_fraction);
    RUN_TEST(test_l4_neutrino_decoupling);

    printf("\nL5: Computational Methods\n");
    RUN_TEST(test_l5_abundance_init);
    RUN_TEST(test_l5_analytic_abundances);
    RUN_TEST(test_l5_uncertainty_propagation);
    RUN_TEST(test_l5_observation_comparison);

    printf("\nL6: Canonical Systems\n");
    RUN_TEST(test_l6_sbbn_yp);
    RUN_TEST(test_l6_sbbn_dh);
    RUN_TEST(test_l6_sbbn_li7);
    RUN_TEST(test_l6_np_decay_correction);

    printf("\n===============================================================\n");
    printf("  Results: %d/%d tests passed\n", tests_passed, tests_run);
    printf("===============================================================\n");

    return (tests_passed == tests_run) ? 0 : 1;
}
