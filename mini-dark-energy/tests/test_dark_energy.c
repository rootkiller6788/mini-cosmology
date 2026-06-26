#include "dark_energy_model.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <stdlib.h>
#include <string.h>

#define ASSERT_NEAR(a,b,tol) assert(fabs((a)-(b))<(tol))

int main(void) {
    printf("=== mini-dark-energy Test Suite ===\n\n");

    printf("[TEST] Constants...\n");
    assert(C_LIGHT_MPS > 1e8);
    assert(H0_PLANCK_2018 > 60.0);
    assert(OMEGA_M_PLANCK > 0.2);
    printf("  PASS\n");

    printf("[TEST] Model names...\n");
    assert(strcmp(de_model_name(DE_MODEL_LCDM),"LambdaCDM")==0);
    printf("  PASS\n");

    printf("[TEST] CPL EoS...\n");
    ASSERT_NEAR(eos_cpl(1.0,-1.0,0.0),-1.0,1e-10);
    ASSERT_NEAR(eos_cpl(0.5,-1.0,0.5),-0.75,1e-10);
    printf("  PASS\n");

    printf("[TEST] Hubble evolution...\n");
    cosmology_params_t p;
    cosmology_params_flat_lcdm(&p);
    double E2 = hubble_squared_normalized(1.0,&p);
    ASSERT_NEAR(E2,1.0,0.01);
    double Hz0 = hubble_z(0.0,&p);
    ASSERT_NEAR(Hz0,p.h*100.0,0.1);
    printf("  PASS\n");

    printf("[TEST] Critical density...\n");
    double rho = critical_density_planck();
    assert(rho > 1e-28);
    printf("  PASS\n");

    printf("[TEST] Distance measures...\n");
    double DL = luminosity_distance(0.1,&p);
    assert(DL > 0.0);
    double mu = distance_modulus(0.1,&p);
    assert(mu > 30.0);
    printf("  PASS\n");

    printf("[TEST] Growth factor...\n");
    double D = growth_factor_D(1.0,&p);
    ASSERT_NEAR(D,1.0,0.2);
    printf("  PASS\n");

    printf("[TEST] Statefinder...\n");
    statefinder_t sf;
    statefinder_compute(1.0,&p,&sf);
    assert(fabs(sf.r-1.0) < 0.1);
    printf("  PASS\n");

    printf("[TEST] Quintessence...\n");
    double V = quintessence_potential(1.0,POTENTIAL_EXPONENTIAL,1.0,1.0);
    assert(V > 0.0);
    assert(is_phantom(-1.5)==1);
    printf("  PASS\n");

    printf("[TEST] Hubble tension...\n");
    hubble_tension_t ht = hubble_tension_compute(67.4,0.5,73.04,1.04);
    assert(ht.tension_sigma > 4.0);
    double S8 = S8_parameter(0.315,0.811);
    assert(S8 > 0.7 && S8 < 0.9);
    printf("  PASS\n");

    printf("[TEST] Statistics...\n");
    fisher_matrix_t *fm = fisher_alloc(3);
    assert(fm != NULL);
    fisher_free(fm);
    printf("  PASS\n");

    printf("[TEST] Cosmology params...\n");
    cosmology_params_planck2018(&p);
    assert(cosmology_params_validate(&p)==1);
    double age = age_of_universe(&p);
    assert(age > 10.0 && age < 20.0);
    printf("  PASS\n");

    printf("[TEST] Sound horizon...\n");
    double rd = sound_horizon_rd(&p);
    printf("  rd = %.2f Mpc\n", rd);
    assert(rd > 1.0 && rd < 10000.0);
    printf("  PASS\n");

    printf("[TEST] Transfer functions...\n");
    double T_bbks = transfer_function_bbks(0.1,&p);
    assert(T_bbks > 0.0 && T_bbks < 1.1);
    printf("  PASS\n");

    printf("[TEST] Advanced EoS...\n");
    double w_jbp = eos_jbp(0.5,-1.0,0.5);
    assert(w_jbp > -1.5 && w_jbp < 0.0);
    printf("  PASS\n");

    printf("\n=== ALL TESTS PASSED ===\n");
    return 0;
}
