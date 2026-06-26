/* ============================================================================
 * parameter_estimation.c - Cosmological Parameter Estimation
 * ============================================================================
 *
 * Implements: chi-squared, Fisher matrix, MCMC Metropolis-Hastings,
 * confidence intervals, Gelman-Rubin convergence, survey forecasts.
 *
 * Knowledge Levels: L1-L7
 *
 * Reference: Trotta (2008), Verde (2010), Dodelson & Schmidt (2020) Ch. 13
 * ============================================================================ */

#include "parameter_estimation.h"
#include "large_scale_structure.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* Simple pseudo-random number generator (Linear Congruential Generator)
 *
 * X_{n+1} = (a*X_n + c) mod m
 * a = 1664525, c = 1013904223, m = 2^32
 *
 * Returns uniform [0, 1). */
static unsigned int lcg_state = 123456789;

static void lcg_seed(unsigned int seed) {
    lcg_state = seed;
}

static double lcg_uniform(void) {
    lcg_state = lcg_state * 1664525u + 1013904223u;
    return (double)lcg_state / 4294967296.0;
}

/* Box-Muller transform: generate Gaussian random variable */
static double rand_gaussian(double mu, double sigma) {
    double u1 = lcg_uniform();
    double u2 = lcg_uniform();
    if (u1 < 1e-30) u1 = 1e-30;
    double z = sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
    return mu + sigma * z;
}

/* ============================================================================
 * L1: Chi-Squared and Likelihood
 * ============================================================================ */

double pe_chi_squared(const double *data, const double *model,
                       const double *inv_cov, int n_data)
{
    if (!data || !model || !inv_cov || n_data <= 0) return 0.0;

    double chi2 = 0.0;
    double *diff = (double *)malloc((size_t)n_data * sizeof(double));
    if (!diff) return 0.0;

    for (int i = 0; i < n_data; i++) {
        diff[i] = data[i] - model[i];
    }

    /* chi^2 = sum_{i,j} diff_i * inv_cov_{ij} * diff_j */
    for (int i = 0; i < n_data; i++) {
        for (int j = 0; j < n_data; j++) {
            chi2 += diff[i] * inv_cov[i * n_data + j] * diff[j];
        }
    }

    free(diff);
    return chi2;
}

double pe_chi_squared_diag(const double *data, const double *model,
                            const double *errors, int n_data)
{
    if (!data || !model || !errors || n_data <= 0) return 0.0;

    double chi2 = 0.0;

    for (int i = 0; i < n_data; i++) {
        if (errors[i] <= 0.0) continue;
        double diff = data[i] - model[i];
        chi2 += (diff * diff) / (errors[i] * errors[i]);
    }

    return chi2;
}

double pe_log_posterior(const double *data, const double *model,
                         const double *errors, int n_data,
                         const double *theta, const double *prior_mu,
                         const double *prior_sigma, int n_params)
{
    if (!data || !model || !errors || n_data <= 0) return -1e30;

    double chi2_data = pe_chi_squared_diag(data, model, errors, n_data);

    /* Add Gaussian prior contributions */
    double chi2_prior = 0.0;

    if (theta && prior_mu && prior_sigma) {
        for (int i = 0; i < n_params; i++) {
            if (prior_sigma[i] <= 0.0) continue;
            double diff = theta[i] - prior_mu[i];
            chi2_prior += (diff * diff) / (prior_sigma[i] * prior_sigma[i]);
        }
    }

    /* -2*ln(P) = chi2_data + chi2_prior */
    return -(chi2_data + chi2_prior) / 2.0;
}

/* ============================================================================
 * L3: Fisher Matrix
 * ============================================================================
 *
 * Fisher information matrix for Gaussian likelihood with derivatives:
 *
 * F_{ij} = sum_k (1/sigma_k^2) * (dm_k/dtheta_i) * (dm_k/dtheta_j)
 *
 * derivatives is stored as [n_data × n_params] matrix (row-major).
 * Each row k contains [dm_k/dtheta_0, dm_k/dtheta_1, ..., dm_k/dtheta_{p-1}].
 *
 * Fisher matrix F is n_params × n_params, also row-major.
 */

int pe_fisher_matrix(const double *derivatives, int n_data, int n_params,
                      double *fisher, double *fisher_inv)
{
    if (!derivatives || !fisher || n_data <= 0 || n_params <= 0) return -1;

    /* Zero out fisher */
    memset(fisher, 0, (size_t)(n_params * n_params) * sizeof(double));

    /* Build Fisher: F_{ij} = sum_k deriv_{ki} * deriv_{kj}
     * (assuming unit errors for generality; scale factors can be incorporated
     *  into the derivative matrix by the caller) */
    for (int k = 0; k < n_data; k++) {
        const double *dk = derivatives + k * n_params;
        for (int i = 0; i < n_params; i++) {
            for (int j = 0; j < n_params; j++) {
                fisher[i * n_params + j] += dk[i] * dk[j];
            }
        }
    }

    /* Invert Fisher matrix (Gauss-Jordan elimination).
     * Assumes symmetric positive definite. */
    if (fisher_inv) {
        /* Copy Fisher to work matrix */
        int p = n_params;
        double *a = (double *)malloc((size_t)(p * p) * sizeof(double));
        if (!a) return -1;

        memcpy(a, fisher, (size_t)(p * p) * sizeof(double));

        /* Initialize inverse as identity */
        memset(fisher_inv, 0, (size_t)(p * p) * sizeof(double));
        for (int i = 0; i < p; i++) fisher_inv[i * p + i] = 1.0;

        /* Gauss-Jordan */
        for (int i = 0; i < p; i++) {
            /* Find pivot */
            double pivot = a[i * p + i];
            if (fabs(pivot) < 1e-30) {
                free(a);
                return -1;  /* Singular matrix */
            }

            /* Scale row i */
            for (int j = 0; j < p; j++) {
                a[i * p + j] /= pivot;
                fisher_inv[i * p + j] /= pivot;
            }

            /* Eliminate other rows */
            for (int k = 0; k < p; k++) {
                if (k == i) continue;
                double factor = a[k * p + i];
                for (int j = 0; j < p; j++) {
                    a[k * p + j] -= factor * a[i * p + j];
                    fisher_inv[k * p + j] -= factor * fisher_inv[i * p + j];
                }
            }
        }

        free(a);
    }

    return 0;
}

double pe_detf_fom(const double *fisher_inv, int n_params,
                    int idx_w0, int idx_wa)
{
    if (!fisher_inv || n_params <= 0) return 0.0;
    if (idx_w0 < 0 || idx_w0 >= n_params || idx_wa < 0 || idx_wa >= n_params)
        return 0.0;

    /* Extract 2×2 submatrix for (w0, wa) */
    double cov00 = fisher_inv[idx_w0 * n_params + idx_w0];
    double cov01 = fisher_inv[idx_w0 * n_params + idx_wa];
    double cov10 = fisher_inv[idx_wa * n_params + idx_w0];
    double cov11 = fisher_inv[idx_wa * n_params + idx_wa];

    double det = cov00 * cov11 - cov01 * cov10;
    if (det <= 0.0) return 0.0;

    /* FoM = 1/sqrt(det) */
    return 1.0 / sqrt(det);
}

void pe_fisher_errors(const double *fisher_inv, int n_params,
                       double *errors)
{
    if (!fisher_inv || !errors || n_params <= 0) return;

    for (int i = 0; i < n_params; i++) {
        double var = fisher_inv[i * n_params + i];
        errors[i] = (var > 0.0) ? sqrt(var) : 0.0;
    }
}

/* ============================================================================
 * L5: MCMC Sampling (Metropolis-Hastings)
 * ============================================================================ */

PE_MCMCChain pe_mcmc_chain_init(int n_params, int max_samples) {
    PE_MCMCChain chain;
    chain.n_params = n_params;
    chain.n_samples = 0;
    chain.max_samples = max_samples;
    chain.acceptance_rate = 0.0;

    size_t sz = (size_t)(n_params * max_samples);
    chain.chain = (double *)malloc(sz * sizeof(double));
    chain.log_prob = (double *)malloc((size_t)max_samples * sizeof(double));

    if (chain.chain) memset(chain.chain, 0, sz * sizeof(double));
    if (chain.log_prob) memset(chain.log_prob, 0, (size_t)max_samples * sizeof(double));

    return chain;
}

void pe_mcmc_chain_free(PE_MCMCChain *chain) {
    if (!chain) return;
    free(chain->chain);
    free(chain->log_prob);
    chain->chain = NULL;
    chain->log_prob = NULL;
    chain->n_samples = 0;
}

void pe_mcmc_metropolis_hastings(
    PE_MCMCChain *chain,
    double (*log_prob_fn)(const double *theta, void *params),
    void *fn_params,
    const double *start,
    const double *step_size,
    int n_steps,
    unsigned int seed)
{
    if (!chain || !log_prob_fn || !start || !step_size || n_steps <= 0) return;

    lcg_seed(seed);

    int n_p = chain->n_params;
    double *current = (double *)malloc((size_t)n_p * sizeof(double));
    double *proposed = (double *)malloc((size_t)n_p * sizeof(double));
    if (!current || !proposed) {
        free(current);
        free(proposed);
        return;
    }

    /* Initialize */
    memcpy(current, start, (size_t)n_p * sizeof(double));
    double log_prob_current = log_prob_fn(current, fn_params);

    int accepted = 0;
    int total = 0;
    int idx = chain->n_samples * n_p;

    for (int step = 0; step < n_steps && chain->n_samples < chain->max_samples;
         step++)
    {
        /* Propose new point: theta' ~ N(theta, step_size^2) */
        for (int i = 0; i < n_p; i++) {
            proposed[i] = rand_gaussian(current[i], step_size[i]);
        }

        double log_prob_proposed = log_prob_fn(proposed, fn_params);

        /* Metropolis-Hastings acceptance ratio
         * (symmetric proposal, so q ratio = 1) */
        double log_alpha = log_prob_proposed - log_prob_current;
        double alpha = exp(log_alpha);
        if (alpha > 1.0) alpha = 1.0;

        /* Accept/reject */
        if (lcg_uniform() < alpha) {
            memcpy(current, proposed, (size_t)n_p * sizeof(double));
            log_prob_current = log_prob_proposed;
            accepted++;
        }

        /* Store current state */
        if (step >= 20) { /* Skip burn-in (first 20 steps) */
            if (chain->n_samples < chain->max_samples) {
                memcpy(chain->chain + idx, current, (size_t)n_p * sizeof(double));
                chain->log_prob[chain->n_samples] = log_prob_current;
                chain->n_samples++;
                idx += n_p;
            }
        }
        total++;
    }

    if (total > 0) {
        chain->acceptance_rate = (double)accepted / (double)total;
    }

    free(current);
    free(proposed);
}

/* ============================================================================
 * L5: Gelman-Rubin Convergence Diagnostic
 * ============================================================================
 *
 * R_hat = sqrt( (V_hat / W) * (df / (df - 2)) )
 *
 * where:
 *   W = mean of within-chain variances
 *   B/n = variance of chain means
 *   V_hat = (n-1)/n * W + B/n (pooled variance estimate)
 *   df = degrees of freedom
 *
 * R_hat → 1 as chains converge.
 * R_hat < 1.1 is typical convergence criterion.
 */

double pe_gelman_rubin(const double *chains, int n_chains,
                        int n_samples, int n_params)
{
    if (!chains || n_chains < 2 || n_samples < 2 || n_params <= 0) return 1e10;

    /* Compute for each parameter, return max R_hat */
    double max_R = 0.0;

    for (int p = 0; p < n_params; p++) {
        /* Extract parameter p across all chains */
        double *chain_mean = (double *)malloc((size_t)n_chains * sizeof(double));
        double grand_mean = 0.0;

        for (int c = 0; c < n_chains; c++) {
            double sum = 0.0;
            for (int s = 0; s < n_samples; s++) {
                sum += chains[(c * n_samples + s) * n_params + p];
            }
            chain_mean[c] = sum / (double)n_samples;
            grand_mean += chain_mean[c];
        }
        grand_mean /= (double)n_chains;

        /* Within-chain variance W */
        double W = 0.0;
        for (int c = 0; c < n_chains; c++) {
            double var = 0.0;
            for (int s = 0; s < n_samples; s++) {
                double dev = chains[(c * n_samples + s) * n_params + p]
                              - chain_mean[c];
                var += dev * dev;
            }
            var /= (double)(n_samples - 1);
            W += var;
        }
        W /= (double)n_chains;

        /* Between-chain variance B/n */
        double B_over_n = 0.0;
        for (int c = 0; c < n_chains; c++) {
            double dev = chain_mean[c] - grand_mean;
            B_over_n += dev * dev;
        }
        B_over_n /= (double)(n_chains - 1);

        /* V_hat = (n-1)/n * W + B/n */
        double V_hat = (double)(n_samples - 1) / (double)n_samples * W + B_over_n;
        double R_hat = (W > 0.0) ? sqrt(V_hat / W) : 1e10;

        if (R_hat > max_R) max_R = R_hat;

        free(chain_mean);
    }

    return max_R;
}

/* ============================================================================
 * L5: Confidence Intervals from MCMC
 * ============================================================================
 *
 * To compute CIs, sort the marginal samples and find the values
 * that bracket the desired probability mass.
 */

static int compare_double(const void *a, const void *b) {
    double da = *(const double *)a;
    double db = *(const double *)b;
    return (da > db) - (da < db);
}

void pe_confidence_intervals(const double *chain, int n_samples,
                              int n_params, int param_idx,
                              double *cl_lower, double *cl_upper,
                              double *cl_lower95, double *cl_upper95)
{
    if (!chain || n_samples <= 0 || param_idx < 0 || param_idx >= n_params) {
        if (cl_lower) *cl_lower = 0.0;
        if (cl_upper) *cl_upper = 0.0;
        if (cl_lower95) *cl_lower95 = 0.0;
        if (cl_upper95) *cl_upper95 = 0.0;
        return;
    }

    /* Extract parameter values */
    double *values = (double *)malloc((size_t)n_samples * sizeof(double));
    if (!values) return;

    for (int i = 0; i < n_samples; i++) {
        values[i] = chain[i * n_params + param_idx];
    }

    /* Sort */
    qsort(values, (size_t)n_samples, sizeof(double), compare_double);

    /* 68% CI: [16%, 84%] */
    int idx16 = (int)(0.16 * (double)n_samples);
    int idx84 = (int)(0.84 * (double)n_samples);
    int idx2p5 = (int)(0.025 * (double)n_samples);
    int idx97p5 = (int)(0.975 * (double)n_samples);

    if (idx16 < 0) idx16 = 0;
    if (idx84 >= n_samples) idx84 = n_samples - 1;
    if (idx2p5 < 0) idx2p5 = 0;
    if (idx97p5 >= n_samples) idx97p5 = n_samples - 1;

    if (cl_lower) *cl_lower = values[idx16];
    if (cl_upper) *cl_upper = values[idx84];
    if (cl_lower95) *cl_lower95 = values[idx2p5];
    if (cl_upper95) *cl_upper95 = values[idx97p5];

    free(values);
}

/* ============================================================================
 * L5: Linear Regression
 * ============================================================================ */

int pe_linear_fit(const double *x, const double *y, int n,
                   double *a, double *b,
                   double *sigma_a, double *sigma_b,
                   double *chi2)
{
    if (!x || !y || n < 2) return -1;

    double S = 0.0, Sx = 0.0, Sy = 0.0, Sxx = 0.0, Sxy = 0.0;

    for (int i = 0; i < n; i++) {
        S += 1.0;
        Sx += x[i];
        Sy += y[i];
        Sxx += x[i] * x[i];
        Sxy += x[i] * y[i];
    }

    double Delta = S * Sxx - Sx * Sx;
    if (fabs(Delta) < 1e-30) return -1;

    if (a) *a = (Sxx * Sy - Sx * Sxy) / Delta;
    if (b) *b = (S * Sxy - Sx * Sy) / Delta;

    /* Standard errors (assuming unit variance in y) */
    if (sigma_a) {
        double resid_var = 0.0;
        if (chi2 && a && b) {
            for (int i = 0; i < n; i++) {
                double r = y[i] - (*a + *b * x[i]);
                resid_var += r * r;
            }
            resid_var /= (double)(n - 2);
        } else {
            resid_var = 1.0;
        }
        *sigma_a = sqrt(resid_var * Sxx / Delta);
    }
    if (sigma_b) {
        double resid_var = 0.0;
        if (chi2 && a && b) {
            for (int i = 0; i < n; i++) {
                double r = y[i] - (*a + *b * x[i]);
                resid_var += r * r;
            }
            resid_var /= (double)(n - 2);
        } else {
            resid_var = 1.0;
        }
        *sigma_b = sqrt(resid_var * S / Delta);
    }

    if (chi2 && a && b) {
        *chi2 = 0.0;
        for (int i = 0; i < n; i++) {
            double r = y[i] - (*a + *b * x[i]);
            *chi2 += r * r;
        }
    }

    return 0;
}

/* ============================================================================
 * L7: Survey Forecasts
 * ============================================================================ */

double pe_snia_survey_yield(const CosmoParams *p,
                             double area_sq_deg, double survey_depth,
                             double z_max, double rate_SNIa)
{
    if (!p || area_sq_deg <= 0.0 || z_max <= 0.0) return 0.0;

    /* Area in steradians: Omega = area * (pi/180)^2 */
    double omega_sr = area_sq_deg * (M_PI / 180.0) * (M_PI / 180.0);

    /* SN Ia volumetric rate [yr^{-1} Mpc^{-3}] at z~0 is ~10^{-4} h^3/Mpc^3/yr
     * rate_SNIa is the comoving rate density. */

    /* Integrate dV/dz/(1+z) * rate_SNIa(z) dz.
     * The factor 1/(1+z) accounts for cosmic time dilation.
     *
     * Simplified: N ~ rate_SNIa * V_survey * T_survey
     */

    /* Survey volume out to z_max */
    double volume = 0.0;
    int n_steps = 100;
    double dz = z_max / (double)n_steps;

    for (int i = 0; i < n_steps; i++) {
        double z = (i + 0.5) * dz;
        double dVdzdOmega = cosmo_comoving_volume_dVdzdOmega(p, z);
        volume += dVdzdOmega * dz / (1.0 + z);
    }

    volume *= omega_sr;  /* Mpc^3 */

    /* SN rate per Mpc^3 per year */
    double n_SN = volume * rate_SNIa * survey_depth;

    (void)survey_depth;
    return n_SN;
}

double pe_bao_forecast_error(const CosmoParams *p, double z,
                              double volume_Gpc3, double n_bar)
{
    if (!p) return 0.0;

    /* BAO precision forecast (Seo & Eisenstein 2007):
     *
     * sigma_ln(D_V) ~ [V/V_0]^{-0.5} * [1 + 1/(n*P_0.2)]^{0.5}
     *
     * where:
     *   V = survey volume
     *   V_0 = reference volume (~1 Gpc^3)
     *   n = number density of galaxies
     *   P_0.2 = power spectrum amplitude at k=0.2 h/Mpc
     *
     * DESI forecast: sigma_DV/DV ~ 0.3% at z~1 for 14,000 sq.deg.
     */

    double k_ref = 0.2;
    double P_ref = lss_linear_power_spectrum(p, k_ref, z);
    double V_ref = 1.0;  /* Gpc^3 */

    double shot_noise = 1.0 / (n_bar * P_ref);
    double sample_var = pow(volume_Gpc3 / V_ref, -0.5);

    return sample_var * sqrt(1.0 + shot_noise);
}
