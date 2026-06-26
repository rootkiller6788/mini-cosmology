/* ============================================================================
 * example_parameter_estimation.c - MCMC and Fisher Matrix Forecasting
 * ============================================================================
 *
 * L7 Application: Demonstrates cosmological parameter estimation using:
 *   1. MCMC Metropolis-Hastings sampling of a toy posterior
 *   2. Fisher matrix forecasting for future BAO and SN surveys
 *   3. Hubble tension visualization
 *
 * Knowledge: L1-L7 (Bayesian inference, MCMC, Fisher, survey forecasts)
 *
 * Reference: Trotta (2008), Verde (2010), Dodelson & Schmidt (2020) Ch. 13
 * ============================================================================ */

#include "cosmology.h"
#include "distance_measures.h"
#include "parameter_estimation.h"
#include "large_scale_structure.h"
#include <stdio.h>
#include <math.h>

/* ============================================================================
 * Toy posterior: constrain H0 and Omega_m from "SNe Ia data"
 * ============================================================================
 *
 * Simulated data:
 *   mu(z) = 5*log10(dL(z; H0=70, Om=0.3)/10pc) + noise
 *
 * Parameters: (H0, Omega_m), with priors:
 *   H0 ~ N(70, 5) km/s/Mpc
 *   Omega_m ~ N(0.3, 0.1)
 */

typedef struct {
    const double *z_data;
    const double *mu_data;
    const double *mu_err;
    int n_data;
    double H0_prior_mu;
    double H0_prior_sigma;
    double Om_prior_mu;
    double Om_prior_sigma;
} SNIaPosteriorParams;

static double snia_log_posterior(const double *theta, void *params) {
    SNIaPosteriorParams *sp = (SNIaPosteriorParams *)params;

    double H0 = theta[0];
    double Om = theta[1];

    if (H0 <= 0.0 || Om <= 0.0 || Om >= 1.0) return -1e30;

    /* Build temporary cosmology */
    CosmoParams cp = cosmo_params_planck2018();
    cp.H0 = H0;
    cp.Omega_m = Om;
    cp.Omega_lambda = 1.0 - Om;
    cp.Omega_k = 0.0;

    /* Compute model prediction */
    double chi2 = 0.0;
    for (int i = 0; i < sp->n_data; i++) {
        double mu_model = cosmo_distance_modulus(&cp, sp->z_data[i]);
        double diff = sp->mu_data[i] - mu_model;
        chi2 += (diff * diff) / (sp->mu_err[i] * sp->mu_err[i]);
    }

    /* Gaussian priors */
    double chi2_prior = 0.0;
    double diff_H0 = H0 - sp->H0_prior_mu;
    chi2_prior += (diff_H0 * diff_H0) / (sp->H0_prior_sigma * sp->H0_prior_sigma);
    double diff_Om = Om - sp->Om_prior_mu;
    chi2_prior += (diff_Om * diff_Om) / (sp->Om_prior_sigma * sp->Om_prior_sigma);

    return -(chi2 + chi2_prior) / 2.0;
}

int main(void) {
    printf("\n");
    printf("============================================================\n");
    printf("  Cosmological Parameter Estimation\n");
    printf("  MCMC Sampling + Fisher Matrix Forecasts\n");
    printf("============================================================\n\n");

    CosmoParams p_ref = cosmo_params_planck2018();

    /* ================================================================
     * Part 1: Generate Mock SN Ia Data and Run MCMC
     * ================================================================ */

    printf("--- Part 1: Mock SN Ia Data ---\n\n");

    /* 20 SNe Ia redshifts from 0.01 to 1.5 */
    int n_sn = 20;
    double z_sn[20];
    double mu_sn[20];
    double mu_err_sn[20];

    for (int i = 0; i < n_sn; i++) {
        z_sn[i] = 0.01 + 1.5 * (double)i / (double)(n_sn - 1);
        mu_sn[i] = cosmo_distance_modulus(&p_ref, z_sn[i]);
        /* Add 0.15 mag scatter (typical SN Ia intrinsic dispersion) */
        mu_err_sn[i] = 0.15;
        /* Add a small random perturbation (deterministic for reproducibility) */
        double noise = (double)((i * 137 + 42) % 100) / 100.0 - 0.5;
        mu_sn[i] += noise * 0.05;
    }

    printf("  Mock data: %d SNe Ia with 0.15 mag errors\n", n_sn);
    printf("  Truth: H0=%.1f, Omega_m=%.3f\n", p_ref.H0, p_ref.Omega_m);

    /* Set up posterior */
    SNIaPosteriorParams sp;
    sp.z_data = z_sn;
    sp.mu_data = mu_sn;
    sp.mu_err = mu_err_sn;
    sp.n_data = n_sn;
    sp.H0_prior_mu = 70.0;
    sp.H0_prior_sigma = 5.0;
    sp.Om_prior_mu = 0.3;
    sp.Om_prior_sigma = 0.1;

    /* Run MCMC */
    printf("\n  Running MCMC (Metropolis-Hastings, 500 steps)...\n");

    PE_MCMCChain chain = pe_mcmc_chain_init(2, 500);
    double start[2] = {70.0, 0.3};
    double step_size[2] = {2.0, 0.05};

    pe_mcmc_metropolis_hastings(&chain, snia_log_posterior,
                                 &sp, start, step_size, 500, 12345);

    printf("  Chain length: %d samples\n", chain.n_samples);
    printf("  Acceptance rate: %.1f%%\n", chain.acceptance_rate * 100.0);

    /* Compute parameter summaries */
    double cl_lower, cl_upper, cl_lower95, cl_upper95;

    pe_confidence_intervals(chain.chain, chain.n_samples, 2, 0,
                             &cl_lower, &cl_upper, &cl_lower95, &cl_upper95);
    printf("\n  H0 constraints:\n");
    printf("    68%% CI: [%.1f, %.1f] km/s/Mpc\n", cl_lower, cl_upper);
    printf("    95%% CI: [%.1f, %.1f] km/s/Mpc\n", cl_lower95, cl_upper95);

    pe_confidence_intervals(chain.chain, chain.n_samples, 2, 1,
                             &cl_lower, &cl_upper, &cl_lower95, &cl_upper95);
    printf("  Omega_m constraints:\n");
    printf("    68%% CI: [%.3f, %.3f]\n", cl_lower, cl_upper);
    printf("    95%% CI: [%.3f, %.3f]\n", cl_lower95, cl_upper95);

    pe_mcmc_chain_free(&chain);

    /* ================================================================
     * Part 2: Fisher Matrix Forecasts
     * ================================================================ */

    printf("\n--- Part 2: Fisher Matrix Forecasts ---\n\n");

    /* Forecast: how well can we measure (Omega_m, w) with 1000 SNe Ia? */
    int n_data = 10;
    int n_params = 2;

    /* Derivatives dm/dtheta at each redshift
     * Approximate: mu(z) = 5*log10(dL(z)/10pc) + 25
     * d(mu)/d(Omega_m) and d(mu)/d(w) at selected redshifts */
    double derivs[20];  /* 10 data points × 2 parameters */
    double z_fish[] = {0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.3, 1.6, 2.0, 2.5};

    for (int i = 0; i < n_data; i++) {
        double z = z_fish[i];
        /* Numerical derivatives via central difference */
        double delta = 0.01;

        CosmoParams p_plus = p_ref;
        p_plus.Omega_m += delta;
        p_plus.Omega_lambda = 1.0 - p_plus.Omega_m;
        double mu_plus = cosmo_distance_modulus(&p_plus, z);

        CosmoParams p_minus = p_ref;
        p_minus.Omega_m -= delta;
        p_minus.Omega_lambda = 1.0 - p_minus.Omega_m;
        double mu_minus = cosmo_distance_modulus(&p_minus, z);

        derivs[i * 2 + 0] = (mu_plus - mu_minus) / (2.0 * delta);

        /* d(mu)/d(w): vary w */
        CosmoParams pw_plus = p_ref;
        pw_plus.w = -1.0 + delta;
        double mu_wplus = cosmo_distance_modulus(&pw_plus, z);

        CosmoParams pw_minus = p_ref;
        pw_minus.w = -1.0 - delta;
        double mu_wminus = cosmo_distance_modulus(&pw_minus, z);

        derivs[i * 2 + 1] = (mu_wplus - mu_wminus) / (2.0 * delta);
    }

    double fisher[4], fisher_inv[4];
    pe_fisher_matrix(derivs, n_data, n_params, fisher, fisher_inv);

    printf("  Fisher matrix (Omega_m, w) from %d SNe Ia:\n", n_data);
    printf("    F = [[%.2e, %.2e],\n", fisher[0], fisher[1]);
    printf("         [%.2e, %.2e]]\n", fisher[2], fisher[3]);

    double errors[2];
    pe_fisher_errors(fisher_inv, n_params, errors);
    printf("  Forecasted uncertainties:\n");
    printf("    sigma(Omega_m) = %.4f\n", errors[0]);
    printf("    sigma(w)        = %.4f\n", errors[1]);

    double fom = pe_detf_fom(fisher_inv, n_params, 0, 1);
    printf("  DETF Figure of Merit = %.2f\n", fom);

    /* ================================================================
     * Part 3: Survey Forecasts
     * ================================================================ */

    printf("\n--- Part 3: Survey Forecasts ---\n\n");

    /* Vera Rubin / LSST: 18,000 sq deg, 10 year survey */
    double lsst_area = 18000.0;
    double lsst_depth = 10.0;
    double sn_rate = 1e-4;  /* SN Ia per Mpc^3 per year */
    double N_sn = pe_snia_survey_yield(&p_ref, lsst_area, lsst_depth, 1.5, sn_rate);
    printf("  LSST forecast (18000 sq deg, z_max=1.5):\n");
    printf("    Expected SNe Ia ≈ %.0f (with rate=%.1e/Mpc^3/yr)\n", N_sn, sn_rate);

    /* DESI BAO forecast */
    double z_desi[] = {0.35, 0.57, 0.85, 1.2, 1.8};
    printf("\n  DESI BAO forecast:\n");
    printf("  %8s  %15s\n", "z", "sigma_DV/DV");
    printf("  --------  ---------------\n");
    for (int i = 0; i < 5; i++) {
        double z = z_desi[i];
        double vol = 10.0;  /* ~10 Gpc^3 per redshift bin */
        double nbar = 1e-3; /* galaxies per Mpc^3 */
        double err = pe_bao_forecast_error(&p_ref, z, vol, nbar);
        printf("  %8.2f  %15.4f\n", z, err);
    }

    /* Hubble Tension Note */
    printf("\n--- Part 4: The Hubble Tension ---\n\n");
    printf("  Planck 2018 (CMB):      H0 = %.1f km/s/Mpc  (late-time LCDM)\n",
           p_ref.H0);
    printf("  SH0ES 2019 (SNe Ia):    H0 = 74.0 km/s/Mpc  (distance ladder)\n");
    printf("  Difference:             Delta_H0 = %.1f km/s/Mpc (%.1f sigma)\n",
           74.0 - p_ref.H0, (74.0 - p_ref.H0) / 0.5);

    /* Expected H0 from standard sirens */
    double dL_siren = dm_standard_siren_distance(30.0, 100.0, 0.1);
    printf("\n  Standard siren (LIGO):\n");
    printf("    dL = %.1f Mpc (for M_chirp=30 M_sun)\n", dL_siren);

    printf("\n============================================================\n");
    printf("  Parameter estimation and survey forecasts complete.\n");
    printf("============================================================\n\n");

    return 0;
}
