/**
 * @example example_cmb.c
 * @brief CMB constraint checking and n_s-r trajectory computation.
 *
 * Demonstrates how to check if an inflationary model is compatible with
 * Planck 2018 and BICEP/Keck constraints, and how to compute the
 * model's trajectory in the n_s-r plane.
 *
 * Physics knowledge: L7 (CMB Applications), L6 (Model testing)
 */

#include "inflation.h"
#include "inflation_potentials.h"
#include "inflation_perturbations.h"
#include "inflation_observables.h"
#include <stdio.h>
#include <math.h>

int main(void)
{
    printf("=== CMB Constraints and Model Selection ===\n\n");

    /* Initialize constraints */
    CMBConstraints planck, bk18, s4;
    cmb_constraints_planck2018(&planck);
    cmb_constraints_bk18(&bk18);
    cmb_constraints_s4_projection(&s4);

    printf("Observational Bounds:\n");
    printf("  Planck 2018:  n_s = %.4f ± %.4f, r < %.3f (95%% CL)\n",
           planck.ns_mean, planck.ns_sigma, planck.r_upper);
    printf("  BK18+Planck:  n_s = %.4f ± %.4f, r < %.3f (95%% CL)\n",
           bk18.ns_mean, bk18.ns_sigma, bk18.r_upper);
    printf("  CMB-S4 (proj): σ(n_s)=%.4f, σ(r)≈%.4f\n\n",
           s4.ns_sigma, s4.r_upper);

    /* Compute n_s-r trajectory for Starobinsky */
    double p[6] = {3.0e-3, 1.0, 0, 0, 0, 0};
    InflatonPotential pot;
    inflaton_potential_create(POT_STAROBINSKY, p, &pot);

    int N_pts = 21;
    double ns_arr[21], r_arr[21];
    compute_ns_r_trajectory(&pot, 40.0, 70.0, N_pts, 1.0, ns_arr, r_arr, NULL);

    printf("Starobinsky R² n_s-r trajectory (N = 40-70):\n");
    printf("%5s  %8s  %8s  %s\n", "N", "n_s", "r", "Planck?");
    printf("%5s  %8s  %8s  %s\n", "-----", "--------", "--------", "-------");
    for (int i = 0; i < N_pts; i++) {
        double N = 40.0 + (70.0 - 40.0) * i / (N_pts - 1);
        PowerSpectrum ps;
        ps.n_s = ns_arr[i];
        ps.r   = r_arr[i];
        ps.has_tensors = 1;
        ps.A_s = 2.1e-9;
        int compat = is_planck_compatible_1sigma(&ps, &planck);
        printf("%5.1f  %8.4f  %8.4f  %s\n",
               N, ns_arr[i], r_arr[i], compat ? "YES" : "NO");
    }

    /* χ² analysis */
    printf("\nχ² analysis for Starobinsky at N=55:\n");
    double ns_55 = ns_arr[N_pts / 2];  /* roughly N=55 */
    double chi2 = chi2_ns(ns_55, &planck);
    printf("  n_s(N=55) = %.4f  →  χ² = %.2f (ν=1)\n", ns_55, chi2);
    printf("  (Planck central: %.4f ± %.4f)\n", planck.ns_mean, planck.ns_sigma);

    /* Compare with quadratic (excluded) */
    printf("\nQuadratic m²φ²/2 at N=50:\n");
    /* Analytic: n_s = 1 - 2/N = 0.96, r = 8/N = 0.16 */
    double ns_q = 1.0 - 2.0/50.0;
    double r_q  = 8.0/50.0;
    chi2 = chi2_ns(ns_q, &planck);
    int r_ok = r_exceeds_bound(r_q, &planck) ? 0 : 1;
    printf("  n_s = %.4f (χ²=%.2f), r = %.3f (r<%.3f? %s)\n",
           ns_q, chi2, r_q, planck.r_upper, r_ok ? "YES" : "NO");
    printf("  → Quadratic is ruled out by r constraint (r=0.16 > 0.056)\n");

    return 0;
}
