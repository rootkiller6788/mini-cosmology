
/**
 * @file example_halo_mass_function.c
 * @brief Example: Computing the halo mass function and bias.
 *
 * Demonstrates:
 *   - Press-Schechter and Sheth-Tormen mass functions
 *   - Halo bias as a function of mass
 *   - Number density of halos above a mass threshold
 *   - Virial radii and concentrations
 */
#include <stdio.h>
#include <math.h>
#include "../include/lss_core.h"
#include "../include/lss_halo.h"

int main(void) {
    CosmologicalParameters cp = lss_params_planck2018();
    double A_s = 2.1e-9;

    printf("# Halo Mass Function: Press-Schechter vs Sheth-Tormen\n");
    printf("# Cosmology: Planck 2018 LCDM\n");
    printf("#\n");
    printf("# %12s %16s %16s %16s %16s %16s\n",
           "M [Msun/h]", "sigma(M)", "dn/dM(PS)", "dn/dM(ST)",
           "b_PS", "r_vir[Mpc/h]");

    double mass_range[] = {1e11, 3e11, 1e12, 3e12, 1e13, 3e13,
                           1e14, 3e14, 1e15, 3e15};

    for (int i = 0; i < 10; i++) {
        double M = mass_range[i];
        double sigma = lss_sigma_M(&cp, M, A_s);
        double dn_ps = lss_mass_function_PS(&cp, M, 0.0, A_s);
        double dn_st = lss_mass_function_ST(&cp, M, 0.0, A_s);
        double b_ps = lss_bias_PS(&cp, M, A_s);
        double rvir = lss_virial_radius(&cp, M, 0.0);

        printf("  %12.2e %16.6e %16.6e %16.6e %16.6f %16.4f\n",
               M, sigma, dn_ps, dn_st, b_ps, rvir);
    }

    /* Number density of clusters > 1e14 Msun/h (integral of dn/dM) */
    double n_cluster_ps = 0.0, n_cluster_st = 0.0;
    double logM_min = 14.0, logM_max = 16.0;
    int nM = 200;
    double dlogM = (logM_max - logM_min) / nM;

    for (int i = 0; i < nM; i++) {
        double logM = logM_min + (i + 0.5) * dlogM;
        double M = pow(10.0, logM);
        double dM = M * log(10.0) * dlogM;
        n_cluster_ps += lss_mass_function_PS(&cp, M, 0.0, A_s) * dM;
        n_cluster_st += lss_mass_function_ST(&cp, M, 0.0, A_s) * dM;
    }

    printf("\n# Galaxy cluster number density (M > 1e14 Msun/h):\n");
    printf("# n_cluster(PS) = %.4e h^3 Mpc^{-3}\n", n_cluster_ps);
    printf("# n_cluster(ST) = %.4e h^3 Mpc^{-3}\n", n_cluster_st);
    printf("# At z=0.5: n_cluster(ST) = %.4e h^3 Mpc^{-3}\n",
           n_cluster_st * pow(lss_growth_factor_D(&cp, 1.0/1.5) /
                              lss_growth_factor_D(&cp, 1.0), 2.0));

    return 0;
}
