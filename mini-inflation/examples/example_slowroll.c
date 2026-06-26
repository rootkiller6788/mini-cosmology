/**
 * @example example_slowroll.c
 * @brief Compute slow-roll parameters and observables for canonical potentials.
 *
 * Demonstrates: slow-roll ε/η, n_s, r computation for quadratic, quartic,
 * and Starobinsky potentials. Shows how different potentials populate the
 * n_s-r plane and which survive Planck constraints.
 *
 * Physics knowledge: L2 (Slow-roll), L6 (Canonical potentials), L7 (Planck)
 */

#include "inflation.h"
#include "inflation_potentials.h"
#include "inflation_perturbations.h"
#include "inflation_observables.h"
#include <stdio.h>
#include <math.h>

/* Wrapper globals for function pointer compatibility */
static const InflatonPotential *g_pot = NULL;

static double wrap_V(double phi)   { return g_pot->V(phi, g_pot->params); }
static double wrap_dV(double phi)  { return g_pot->dV(phi, g_pot->params); }

int main(void)
{
    printf("=== Slow-Roll Inflation: Model Predictions ===\n\n");
    printf("Computing n_s and r for canonical potentials at N=50 and N=60...\n\n");

    double M_pl = 1.0;  /* Planck units */

    /* Initialize Planck 2018 constraints */
    CMBConstraints cmb;
    cmb_constraints_planck2018(&cmb);
    printf("Planck 2018: n_s = %.4f ± %.4f, r < %.3f (95%% CL)\n\n",
           cmb.ns_mean, cmb.ns_sigma, cmb.r_upper);

    printf("%-20s %5s  %8s  %8s  %s\n", "Model", "N", "n_s", "r", "Planck?");
    printf("%-20s %5s  %8s  %8s  %s\n", "--------------------", "-----",
           "--------", "--------", "-------");

    /* Pre-define all models to evaluate */
    struct {
        const char *name;
        PotentialType type;
        double params[6];
        double N_vals[3];
        int n_N;
    } models[] = {
        {"Quadratic (m²φ²/2)",  POT_QUADRATIC,       {1e-6, 0, 0, 0, 0, 0}, {50, 60}, 2},
        {"Quartic (λφ⁴/4)",    POT_QUARTIC,          {1e-13, 0, 0, 0, 0, 0},{50, 60}, 2},
        {"Starobinsky (R²)",   POT_STAROBINSKY,      {3e-3, 1.0, 0, 0, 0, 0},{50, 60}, 2},
        {"α-attractor α=1",    POT_ALPHA_ATTRACTOR,  {3e-3, 1.0, 1.0, 0, 0, 0},{50, 60}, 2},
        {"α-attractor α=0.1",  POT_ALPHA_ATTRACTOR,  {3e-3, 0.1, 1.0, 0, 0, 0},{55}, 1},
        {"Natural (f=10)",     POT_NATURAL,          {3e-3, 10.0, 0, 0, 0, 0},{55}, 1},
    };
    int n_models = 6;

    for (int m = 0; m < n_models; m++) {
        InflatonPotential pot;
        inflaton_potential_create(models[m].type, models[m].params, &pot);
        g_pot = &pot;

        for (int n = 0; n < models[m].n_N; n++) {
            double N_target = models[m].N_vals[n];

            /* Find φ_end by scanning */
            double phi_end = 1.0;
            for (double phi_scan = 20.0; phi_scan > 0.01; phi_scan -= 0.01) {
                double eps, eta;
                inflaton_potential_slowroll(&pot, phi_scan, M_pl, &eps, &eta);
                if (eps >= 1.0) { phi_end = phi_scan; break; }
            }

            /* Bisection for φ(N_target) */
            double phi_lo = phi_end * 1.001;
            double phi_hi = phi_end * 30.0;
            for (int iter = 0; iter < 50; iter++) {
                double phi_mid = 0.5 * (phi_lo + phi_hi);
                double N_mid = e_folds_slow_roll(phi_mid, phi_end,
                                                wrap_V, wrap_dV, M_pl, 200);
                if (N_mid < N_target) phi_lo = phi_mid;
                else phi_hi = phi_mid;
                if (fabs(phi_hi - phi_lo) < 1e-8) break;
            }
            double phi_star = 0.5 * (phi_lo + phi_hi);

            double eps, eta;
            inflaton_potential_slowroll(&pot, phi_star, M_pl, &eps, &eta);
            double ns = spectral_index_ns(eps, eta);
            double r  = tensor_to_scalar_ratio(eps);

            int ok = 0;
            if (fabs(ns - cmb.ns_mean) < cmb.ns_sigma && r < cmb.r_upper) ok = 1;

            printf("%-20s %5.0f  %8.4f  %8.4f  %s\n",
                   models[m].name, N_target, ns, r, ok ? "YES" : "NO");
        }
    }

    printf("\nConclusion: Only models with predictions inside Planck contours survive.\n");
    printf("Starobinsky/α-attractors are best-fitting. Quadratic & quartic are ruled out.\n");

    return 0;
}
