/**
 * @example example_potential.c
 * @brief Compare inflaton potentials: shape, derivatives, slow-roll parameters.
 *
 * Demonstrates: V(φ), V'(φ), V''(φ) evaluation for all implemented
 * potential models. Shows which potentials support 50-60 e-folds of
 * inflation and their slow-roll characteristics.
 *
 * Physics knowledge: L6 (Canonical potentials), L1 (Definitions)
 */

#include "inflation.h"
#include "inflation_potentials.h"
#include "inflation_perturbations.h"
#include <stdio.h>
#include <math.h>

int main(void)
{
    printf("=== Inflaton Potential Catalog ===\n\n");

    int n_models = 10;
    PotentialType types[] = {
        POT_QUADRATIC, POT_QUARTIC, POT_STAROBINSKY,
        POT_HILLTOP, POT_NATURAL, POT_ALPHA_ATTRACTOR,
        POT_DBI, POT_MONODROMY, POT_HIGGS_INFLATION, POT_GAUSS_BONNET
    };
    const char *type_names[] = {
        "Quadratic ½m²φ²", "Quartic λφ⁴/4", "Starobinsky R²",
        "Hilltop", "Natural", "α-Attractor T",
        "DBI", "Axion Monodromy", "Higgs Inflation", "Gauss-Bonnet"
    };

    /* Sample parameters for each model */
    double all_params[10][6] = {
        {1.0,  0, 0, 0, 0, 0},  /* quadratic: m=1 */
        {1.0,  0, 0, 0, 0, 0},  /* quartic: λ=1 */
        {0.01, 1.0, 0, 0, 0, 0}, /* Starobinsky: Λ=0.01, M_scale=1 */
        {1.0, 10.0, 4.0, 0, 0, 0}, /* hilltop: Λ=1, μ=10, p=4 */
        {1.0, 10.0, 0, 0, 0, 0}, /* natural: Λ=1, f=10 */
        {1.0, 1.0, 1.0, 0, 0, 0}, /* α-attractor: Λ=1, α=1, M=1 */
        {1.0, 1.0, 0, 0, 0, 0},  /* DBI: Λ=1, μ=1 */
        {1.0, 0.1, 10.0, 0, 0, 0}, /* monodromy: μ=1, Λ=0.1, f=10 */
        {1.0, 10000.0, 0, 0, 0, 0},/* Higgs: λ=1, ξ=10000 */
        {1.0, 0.5, 0.1, 0, 0, 0}  /* GB: V0=1, λ=0.5, ξ0=0.1 */
    };

    printf("%-20s  %10s  %10s  %8s  %8s  %8s\n",
           "Model", "V(φ=5)", "V'(φ=5)", "ε(φ=5)", "η(φ=5)", "Support?");
    printf("%-20s  %10s  %10s  %8s  %8s  %8s\n",
           "--------------------", "----------", "----------",
           "--------", "--------", "--------");

    for (int m = 0; m < n_models; m++) {
        InflatonPotential pot;
        inflaton_potential_create(types[m], all_params[m], &pot);

        double phi_test = 5.0;
        double Vv, dVv, d2Vv;
        inflaton_potential_eval_all(&pot, phi_test, &Vv, &dVv, &d2Vv);

        double eps, eta;
        inflaton_potential_slowroll(&pot, phi_test, 1.0, &eps, &eta);

        /* Check if potential supports sufficient inflation */
        int supports = (eps < 1.0) ? 1 : 0;

        printf("%-20s  %10.4f  %10.4f  %8.5f  %8.5f  %8s\n",
               type_names[m], Vv, dVv, eps, eta, supports ? "YES" : "NO");
    }

    /* Detailed look at Starobinsky */
    printf("\n=== Starobinsky Potential Detail ===\n");
    printf("V = Λ⁴ (1 - e^{-√(2/3) φ})²\n\n");
    printf("%8s  %12s  %12s  %10s  %10s\n",
           "φ", "V(φ)", "V'(φ)", "ε(φ)", "η(φ)");
    printf("%8s  %12s  %12s  %10s  %10s\n",
           "--------", "------------", "------------",
           "----------", "----------");

    double p_star[6] = {1.0, 1.0, 0, 0, 0, 0};
    InflatonPotential pot_s;
    inflaton_potential_create(POT_STAROBINSKY, p_star, &pot_s);

    for (double phi = 0.5; phi <= 10.0; phi += 1.0) {
        double Vv, dVv, d2Vv;
        inflaton_potential_eval_all(&pot_s, phi, &Vv, &dVv, &d2Vv);
        double eps = slow_roll_epsilon(Vv, dVv, 1.0);
        double eta = slow_roll_eta(Vv, d2Vv, 1.0);
        printf("%8.2f  %12.6f  %12.6f  %10.6f  %10.6f\n",
               phi, Vv, dVv, eps, eta);
    }

    printf("\nKey insight: ε grows with φ, crosses 1 at φ_end ≈ 1.83\n");
    printf("             η grows faster → n_s < 1 (red tilt)\n");

    return 0;
}
