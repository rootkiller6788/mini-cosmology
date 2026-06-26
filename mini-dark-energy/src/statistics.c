
#include "dark_energy_model.h"
#include <math.h>
#include <stdlib.h>
#include <stdio.h>

double chi2_supernova(const supernova_point_t *data, int n, const cosmology_params_t *p) {
    double chi2 = 0.0;
    for (int i = 0; i < n; i++) {
        double mu_th = distance_modulus(data[i].z, p);
        double diff = data[i].mu_obs - mu_th;
        double sigma2 = data[i].mu_err * data[i].mu_err;
        if (sigma2 > 1e-60) chi2 += diff*diff/sigma2;
    }
    return chi2;
}

double chi2_bao(const bao_point_t *data, int n, const cosmology_params_t *p) {
    double chi2 = 0.0;
    for (int i = 0; i < n; i++) {
        double DV_rd_th = D_V(data[i].z_eff, p)/sound_horizon_rd(p);
        double diff = data[i].D_V_over_rd - DV_rd_th;
        double sigma2 = data[i].D_V_over_rd_err * data[i].D_V_over_rd_err;
        if (sigma2 > 1e-60) chi2 += diff*diff/sigma2;
    }
    return chi2;
}

double total_chi2(double chi2_sn, double chi2_bao, double chi2_cmb) {
    return chi2_sn + chi2_bao + chi2_cmb;
}

void chi2_result_init(chi2_result_t *r, double chi2, int dof, int n_data) {
    r->chi2 = chi2;
    r->dof = dof;
    r->chi2_reduced = (dof > 0) ? chi2/dof : chi2;
    r->ln_likelihood = -0.5*chi2;
    int k = n_data - dof;
    if (k < 1) k = 1;
    r->aic = 2.0*k - 2.0*r->ln_likelihood;
    r->bic = k*log(n_data) - 2.0*r->ln_likelihood;
    r->delta_aic = 0.0;
    r->delta_bic = 0.0;
}

fisher_matrix_t *fisher_alloc(int n_params) {
    fisher_matrix_t *f = (fisher_matrix_t*)malloc(sizeof(fisher_matrix_t));
    f->n_params = n_params;
    f->F = (double**)malloc(n_params*sizeof(double*));
    f->inv_F = (double**)malloc(n_params*sizeof(double*));
    f->sigma = (double*)malloc(n_params*sizeof(double));
    for (int i = 0; i < n_params; i++) {
        f->F[i] = (double*)calloc(n_params, sizeof(double));
        f->inv_F[i] = (double*)calloc(n_params, sizeof(double));
        f->sigma[i] = 0.0;
    }
    return f;
}

void fisher_free(fisher_matrix_t *f) {
    if (!f) return;
    for (int i = 0; i < f->n_params; i++) {
        free(f->F[i]); free(f->inv_F[i]);
    }
    free(f->F); free(f->inv_F); free(f->sigma);
    free(f);
}

double fisher_forecast_error(const fisher_matrix_t *f, int i) {
    if (i < 0 || i >= f->n_params) return 0.0;
    double var = f->inv_F[i][i];
    return (var > 0) ? sqrt(var) : 1e6;
}

static void invert_matrix_2x2(double a, double b, double c, double d, double *out) {
    double det = a*d - b*c;
    if (fabs(det) < 1e-60) { out[0]=out[1]=out[2]=out[3]=0; return; }
    out[0] = d/det; out[1] = -b/det;
    out[2] = -c/det; out[3] = a/det;
}

int fisher_matrix_dark_energy(fisher_matrix_t *f, const supernova_point_t *data, int n, const cosmology_params_t *p) {
    double eps = 1e-4;
    double F_OO = 0, F_OW0 = 0, F_OWA = 0, F_W0W0 = 0, F_W0WA = 0, F_WAWA = 0;
    for (int i = 0; i < n; i++) {
        double z = data[i].z;
        double sigma2 = data[i].mu_err * data[i].mu_err;
        if (sigma2 < 1e-60) continue;
        cosmology_params_t pp = *p;
        double mu0 = distance_modulus(z, &pp);
        pp.Omega_m += eps; pp.Omega_de = 1.0 - pp.Omega_m - pp.Omega_r;
        double dmu_dOm = (distance_modulus(z, &pp) - mu0)/eps;
        pp = *p; pp.w0 += eps;
        double dmu_dw0 = (distance_modulus(z, &pp) - mu0)/eps;
        pp = *p; pp.wa += eps;
        double dmu_dwa = (distance_modulus(z, &pp) - mu0)/eps;
        F_OO += dmu_dOm*dmu_dOm/sigma2;
        F_OW0 += dmu_dOm*dmu_dw0/sigma2;
        F_OWA += dmu_dOm*dmu_dwa/sigma2;
        F_W0W0 += dmu_dw0*dmu_dw0/sigma2;
        F_W0WA += dmu_dw0*dmu_dwa/sigma2;
        F_WAWA += dmu_dwa*dmu_dwa/sigma2;
    }
    f->F[0][0] = F_OO; f->F[0][1] = F_OW0; f->F[0][2] = F_OWA;
    f->F[1][0] = F_OW0; f->F[1][1] = F_W0W0; f->F[1][2] = F_W0WA;
    f->F[2][0] = F_OWA; f->F[2][1] = F_W0WA; f->F[2][2] = F_WAWA;
    double inv[4];
    invert_matrix_2x2(F_W0W0, F_W0WA, F_W0WA, F_WAWA, inv);
    f->inv_F[1][1] = inv[0]; f->inv_F[1][2] = inv[1];
    f->inv_F[2][1] = inv[2]; f->inv_F[2][2] = inv[3];
    f->sigma[1] = sqrt(inv[0]); f->sigma[2] = sqrt(inv[3]);
    return 0;
}

double detf_fom(const fisher_matrix_t *f) {
    if (f->n_params < 3) return 0.0;
    double det_cov = f->inv_F[1][1]*f->inv_F[2][2] - f->inv_F[1][2]*f->inv_F[2][1];
    if (det_cov <= 0) return 1e6;
    return 1.0/sqrt(det_cov);
}

double cpl_figure_of_merit(const fisher_matrix_t *f) {
    if (f->n_params < 3) return 0.0;
    double s_w0 = f->sigma[1];
    double s_wa = f->sigma[2];
    if (s_w0 < 1e-60 || s_wa < 1e-60) return 0.0;
    return 1.0/(s_w0*s_wa);
}

double inverse_variance_weighted_mean(double x1, double sigma1, double x2, double sigma2) {
    double w1 = 1.0/(sigma1*sigma1);
    double w2 = 1.0/(sigma2*sigma2);
    return (w1*x1 + w2*x2)/(w1 + w2);
}

double gaussian_ln_likelihood(double x, double mu, double sigma) {
    double diff = (x - mu)/sigma;
    return -0.5*diff*diff - 0.5*log(2.0*M_PI*sigma*sigma);
}

double chi2_pvalue(double chi2, int dof) {
    if (dof <= 0) return 0.0;
    double x = chi2/2.0;
    double sum = 0.0, term = 1.0;
    for (int k = 0; k < dof/2; k++) {
        if (k > 0) term *= x/k;
        sum += term;
    }
    double p = 1.0 - sum*exp(-x);
    if (p < 0) p = 0; if (p > 1) p = 1;
    return p;
}

double aic_criterion(int n_params, double ln_likelihood) {
    return 2.0*n_params - 2.0*ln_likelihood;
}

double bic_criterion(int n_params, int n_data, double ln_likelihood) {
    return n_params*log(n_data) - 2.0*ln_likelihood;
}

double bayes_factor_jeffreys(double ln_B) {
    return exp(ln_B);
}

double bayes_factor_interpretation(double B) {
    double lnB = log(fabs(B)+1e-60);
    if (lnB < 1.0) return 0;
    if (lnB < 2.5) return 1;
    if (lnB < 5.0) return 2;
    return 3;
}

double savage_dickey_density_ratio(double post_mode, double post_sd, double prior_mean, double prior_sd) {
    double post_dens = exp(-0.5*pow((0-prior_mean)/post_sd,2))/(post_sd*sqrt(2*M_PI));
    double prior_dens = exp(-0.5*pow((0-prior_mean)/prior_sd,2))/(prior_sd*sqrt(2*M_PI));
    if (prior_dens < 1e-300) return 0;
    return post_dens/prior_dens;
}

double box_muller(double u1, double u2) {
    return sqrt(-2.0*log(u1))*cos(2.0*M_PI*u2);
}

int metropolis_hastings_accept(double ln_L_current, double ln_L_proposed) {
    double alpha = exp(ln_L_proposed - ln_L_current);
    if (alpha >= 1.0) return 1;
    double r = (double)rand()/RAND_MAX;
    return (r < alpha) ? 1 : 0;
}

double gelman_rubin(double *chain_means, double *chain_vars, int n_chains, int n_samples) {
    double mean_of_means = 0, mean_of_vars = 0;
    for (int i = 0; i < n_chains; i++) { mean_of_means += chain_means[i]; mean_of_vars += chain_vars[i]; }
    mean_of_means /= n_chains; mean_of_vars /= n_chains;
    double B = 0;
    for (int i = 0; i < n_chains; i++) { double d = chain_means[i]-mean_of_means; B += d*d; }
    B *= n_samples/(n_chains-1.0);
    double W = mean_of_vars;
    double V = (n_samples-1.0)/n_samples*W + B/n_samples;
    return sqrt(V/W);
}


double chi2_per_data_point(double chi2, int n) {
    return (n > 0) ? chi2/n : chi2;
}

double chi2_difference_significance(double chi2_1, int dof_1, double chi2_2, int dof_2) {
    double delta_chi2 = chi2_1 - chi2_2;
    int delta_dof = dof_1 - dof_2;
    if (delta_dof <= 0) return 0.0;
    double x = delta_chi2/2.0;
    double sum = 0.0, term = 1.0;
    for (int k = 0; k < delta_dof/2; k++) {
        if (k > 0) term *= x/k;
        sum += term;
    }
    double p = 1.0 - sum*exp(-x);
    if (p < 0) p = 0; if (p > 1) p = 1;
    return p;
}

void fisher_prior_add(fisher_matrix_t *f, int i, double prior_sigma) {
    if (i >= 0 && i < f->n_params) {
        f->F[i][i] += 1.0/(prior_sigma*prior_sigma);
    }
}

void fisher_marginalize(fisher_matrix_t *f, int i_marg) {
    int n = f->n_params;
    if (i_marg < 0 || i_marg >= n) return;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            if (i != i_marg && j != i_marg) {
                f->F[i][j] -= f->F[i][i_marg]*f->F[i_marg][j]/f->F[i_marg][i_marg];
            }
        }
    }
    for (int i = 0; i < n; i++) {
        f->F[i][i_marg] = 0; f->F[i_marg][i] = 0;
    }
}

double ln_likelihood_gaussian(double x, double mu, double sigma) {
    double chi = (x-mu)/sigma;
    return -0.5*chi*chi - log(sigma*sqrt(2.0*M_PI));
}

void covariance_from_fisher(const fisher_matrix_t *f, double *cov) {
    for (int i = 0; i < f->n_params; i++)
        for (int j = 0; j < f->n_params; j++)
            cov[i*f->n_params+j] = f->inv_F[i][j];
}

double correlation_coefficient(const fisher_matrix_t *f, int i, int j) {
    double cov_ij = f->inv_F[i][j];
    double var_i = f->inv_F[i][i];
    double var_j = f->inv_F[j][j];
    if (var_i < 1e-60 || var_j < 1e-60) return 0.0;
    return cov_ij/sqrt(var_i*var_j);
}

double chi2_linear_combination(const double *data, const double *model, const double *icov, int n) {
    double chi2 = 0.0;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double diff_i = data[i] - model[i];
            double diff_j = data[j] - model[j];
            chi2 += diff_i * icov[i*n+j] * diff_j;
        }
    }
    return chi2;
}

double degrees_of_freedom_effective(const double *chi2_chain, int n_samples) {
    double mean = 0.0, var = 0.0;
    for (int i = 0; i < n_samples; i++) mean += chi2_chain[i];
    mean /= n_samples;
    for (int i = 0; i < n_samples; i++) { double d = chi2_chain[i]-mean; var += d*d; }
    var /= (n_samples-1.0);
    return (var > 0) ? 2.0*mean*mean/var : 0.0;
}

double waic_from_chain(const double *lnL_chain, int n_samples) {
    double mean_lnL = 0.0, var_lnL = 0.0;
    for (int i = 0; i < n_samples; i++) mean_lnL += lnL_chain[i];
    mean_lnL /= n_samples;
    for (int i = 0; i < n_samples; i++) {
        double d = lnL_chain[i]-mean_lnL;
        var_lnL += d*d;
    }
    var_lnL /= (n_samples-1.0);
    return -2.0*(mean_lnL - var_lnL);
}

double dic_from_chain(const double *lnL_chain, int n_samples) {
    double mean_lnL = 0.0;
    for (int i = 0; i < n_samples; i++) mean_lnL += lnL_chain[i];
    mean_lnL /= n_samples;
    return -4.0*mean_lnL + 2.0*log(n_samples*1.0);
}

double aic_delta_threshold(double delta_aic) {
    if (delta_aic < 2.0) return 0;
    if (delta_aic < 6.0) return 1;
    return 2;
}

double bic_delta_threshold(double delta_bic) {
    if (delta_bic < 2.0) return 0;
    if (delta_bic < 6.0) return 1;
    return 2;
}

int model_selection_consensus(double delta_aic, double delta_bic, double ln_B) {
    int aic_vote = (delta_aic > 2.0) ? 1 : 0;
    int bic_vote = (delta_bic > 2.0) ? 1 : 0;
    int bayes_vote = (fabs(ln_B) > 2.5) ? 1 : 0;
    return (aic_vote + bic_vote + bayes_vote >= 2) ? 1 : 0;
}

double profile_likelihood_max(const double *chi2_grid, int n_grid) {
    double min_chi2 = chi2_grid[0];
    for (int i = 1; i < n_grid; i++) {
        if (chi2_grid[i] < min_chi2) min_chi2 = chi2_grid[i];
    }
    return -0.5*min_chi2;
}

void marginalize_over_nuisance(double *F_reduced, const double *F_full, int n_total, int n_nuisance) {
    int n_cosmo = n_total - n_nuisance;
    for (int i = 0; i < n_cosmo; i++) {
        for (int j = 0; j < n_cosmo; j++) {
            F_reduced[i*n_cosmo+j] = F_full[i*n_total+j];
        }
    }
}

double kullback_leibler_divergence(double mu1, double sigma1, double mu2, double sigma2) {
    double ratio = sigma1/sigma2;
    double diff = mu1 - mu2;
    return log(1.0/ratio) + (sigma1*sigma1 + diff*diff)/(2.0*sigma2*sigma2) - 0.5;
}

double ks_test_statistic(const double *sample1, int n1, const double *sample2, int n2) {
    double max_diff = 0.0;
    for (double x = -5.0; x <= 5.0; x += 0.1) {
        int count1 = 0, count2 = 0;
        for (int i = 0; i < n1; i++) if (sample1[i] <= x) count1++;
        for (int i = 0; i < n2; i++) if (sample2[i] <= x) count2++;
        double diff = fabs((double)count1/n1 - (double)count2/n2);
        if (diff > max_diff) max_diff = diff;
    }
    return max_diff;
}
