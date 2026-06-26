#ifndef PARAMETER_ESTIMATION_H
#define PARAMETER_ESTIMATION_H

#include "cosmology.h"

/* ============================================================================
 * Cosmological Parameter Estimation
 * ============================================================================
 *
 * L1: Likelihood, posterior, prior definitions
 * L2: Bayes theorem in cosmology
 * L3: Fisher information matrix, covariance
 * L4: Markov Chain Monte Carlo (MCMC)
 * L5: Metropolis-Hastings algorithm, convergence diagnostics
 * L6: Hubble tension, S_8 tension as parameter estimation problems
 * L7: Forecasts for future surveys (DESI, Euclid, Vera Rubin)
 *
 * Reference: Trotta, Contemp. Phys. 49, 71 (2008)
 *            Verde, Lect. Notes Phys. 800, 147 (2010)
 *            Dodelson & Schmidt (2020) Ch. 13
 * ============================================================================ */

/* --- L1: Statistical Definitions --- */

/**
 * Gaussian likelihood:
 *
 * L(theta) = (2*pi)^{-N/2} * |C|^{-1/2} * exp[-0.5*(d-m)^T * C^{-1} * (d-m)]
 *
 * where d = data vector, m(theta) = model prediction, C = covariance matrix.
 *
 * -2*ln(L) = chi^2 = (d-m)^T * C^{-1} * (d-m) + ln|C| + N*ln(2*pi)
 *
 * L1: Likelihood function — probability of data given parameters.
 */
double pe_chi_squared(const double *data, const double *model,
                       const double *inv_cov, int n_data);

/**
 * Compute chi^2 for a diagonal covariance matrix.
 *
 * chi^2 = sum_i (data_i - model_i)^2 / sigma_i^2
 */
double pe_chi_squared_diag(const double *data, const double *model,
                            const double *errors, int n_data);

/**
 * Gaussian log-posterior (including prior):
 *
 * -2*ln(P) = chi^2(data, model) + sum_i (theta_i - mu_i)^2/sigma_i^2
 *
 * assuming Gaussian priors with mean mu_i and width sigma_i.
 */
double pe_log_posterior(const double *data, const double *model,
                         const double *errors, int n_data,
                         const double *theta, const double *prior_mu,
                         const double *prior_sigma, int n_params);

/* --- L3: Fisher Matrix --- */

/**
 * Fisher information matrix.
 *
 * F_{ij} = -<d^2 ln L / d theta_i d theta_j >
 *
 * For Gaussian likelihood:
 *   F_{ij} = sum_k (1/sigma_k^2) * (dm_k/dtheta_i)*(dm_k/dtheta_j)
 *
 * L3: Fisher matrix sets the best possible parameter constraints
 * (Cramer-Rao bound): sigma_{theta_i} >= sqrt{(F^{-1})_{ii}}).
 *
 * Used for forecasting: how well will DESI measure w? etc.
 *
 * Reference: Fisher, Phil. Trans. R. Soc. A 222, 309 (1922)
 *            Tegmark, Taylor & Heavens, ApJ 480, 22 (1997)
 */
int pe_fisher_matrix(const double *derivatives, int n_data, int n_params,
                      double *fisher, double *fisher_inv);

/**
 * Compute figure of merit (FoM) for dark energy.
 *
 * FoM = 1 / sqrt(det(Cov(w0, wa))) = 1 / (sigma_w0 * sigma_wa * sqrt(1-rho^2))
 *
 * where Cov is the 2x2 covariance submatrix for (w0, wa).
 * DETF (Dark Energy Task Force) figure of merit.
 */
double pe_detf_fom(const double *fisher_inv, int n_params,
                    int idx_w0, int idx_wa);

/**
 * Parameter forecast: predicted error bars from Fisher matrix.
 *
 * sigma_i = sqrt((F^{-1})_{ii})
 */
void pe_fisher_errors(const double *fisher_inv, int n_params,
                       double *errors);

/* --- L5: MCMC Sampling --- */

/**
 * MCMC state: holds the Markov chain.
 */
typedef struct {
    int n_params;          /**< Number of parameters */
    int n_samples;         /**< Number of samples in chain */
    int max_samples;       /**< Allocated size */
    double *chain;         /**< Chain data: n_samples × n_params, row-major */
    double *log_prob;      /**< Log-posterior for each sample */
    double acceptance_rate;/**< Fraction of proposed steps accepted */
} PE_MCMCChain;

/**
 * Initialize MCMC chain with capacity.
 */
PE_MCMCChain pe_mcmc_chain_init(int n_params, int max_samples);

/**
 * Free MCMC chain memory.
 */
void pe_mcmc_chain_free(PE_MCMCChain *chain);

/**
 * Metropolis-Hastings MCMC sampler.
 *
 * L5: The workhorse of cosmological parameter estimation.
 * Generates samples from the posterior distribution P(theta|data).
 *
 * Algorithm (Metropolis+ 1953, Hastings 1970):
 *   1. Propose theta' ~ q(theta'|theta_i)  (proposal distribution)
 *   2. Compute alpha = min(1, P(theta')/P(theta) * q(theta|theta')/q(theta'|theta))
 *   3. Accept theta_{i+1}=theta' with probability alpha, else theta_{i+1}=theta_i
 *
 * @param chain        MCMC chain to append to
 * @param log_prob_fn  Function computing log-posterior
 * @param params       Parameters for log_prob_fn
 * @param start        Starting parameter values
 * @param step_size    Proposal step sizes (Gaussian proposal)
 * @param n_steps      Number of MCMC steps to run
 * @param seed         Random seed
 */
void pe_mcmc_metropolis_hastings(
    PE_MCMCChain *chain,
    double (*log_prob_fn)(const double *theta, void *params),
    void *fn_params,
    const double *start,
    const double *step_size,
    int n_steps,
    unsigned int seed);

/**
 * Gelman-Rubin convergence diagnostic.
 *
 * R_hat = sqrt((n-1)/n + B/(n*W)) * (d+3)/(d+1)
 *
 * where B = between-chain variance, W = within-chain variance.
 * Convergence: R_hat < 1.1 for all parameters.
 *
 * Reference: Gelman & Rubin, Stat. Sci. 7, 457 (1992)
 */
double pe_gelman_rubin(const double *chains, int n_chains,
                        int n_samples, int n_params);

/**
 * Compute 68% and 95% confidence intervals from MCMC chain.
 *
 * @param chain   MCMC samples (n_samples × n_params)
 * @param n_samples Number of samples
 * @param param_idx  Which parameter to compute interval for
 * @param cl_lower   Output: lower bound of 68% CI
 * @param cl_upper   Output: upper bound of 68% CI
 * @param cl_lower95 Output: lower bound of 95% CI
 * @param cl_upper95 Output: upper bound of 95% CI
 */
void pe_confidence_intervals(const double *chain, int n_samples,
                              int n_params, int param_idx,
                              double *cl_lower, double *cl_upper,
                              double *cl_lower95, double *cl_upper95);

/**
 * Simple linear regression for y = a + b*x.
 *
 * L5: Fitting Hubble diagram at low-z to measure H0.
 *
 * Reference: Press+ 1992, Numerical Recipes §15.2
 */
int pe_linear_fit(const double *x, const double *y, int n,
                   double *a, double *b,
                   double *sigma_a, double *sigma_b,
                   double *chi2);

/* --- L7: Survey Forecasts --- */

/**
 * Predict number of SNe Ia observed by a survey.
 *
 * N_SN = survey_area * time_depth * integral R_SN(z) * dV/dz/(1+z) dz
 *
 * where R_SN(z) is the SN Ia rate per comoving volume.
 *
 * L7: Vera Rubin (LSST) will discover ~10^6 SNe Ia over 10 years.
 */
double pe_snia_survey_yield(const CosmoParams *p,
                             double area_sq_deg, double survey_depth,
                             double z_max, double rate_SNIa);

/**
 * BAO survey forecast: predicted error on D_V(z)/r_d.
 *
 * sigma_DV/DV ≈ [V_survey/V_0]^{-0.5} * [n*P_0.2/(1+n*P_0.2)]^{0.5}
 *
 * where n*P is the shot-noise-to-signal ratio.
 *
 * L7: DESI will measures BAO to ~0.3% precision at z~1.
 */
double pe_bao_forecast_error(const CosmoParams *p, double z,
                              double volume_Gpc3, double n_bar);

#endif /* PARAMETER_ESTIMATION_H */
