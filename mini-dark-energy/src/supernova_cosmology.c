
#include "dark_energy_model.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static supernova_point_t pantheon_sample_data[] = {
    {0.010, 34.5, 0.15}, {0.020, 35.3, 0.14}, {0.030, 35.8, 0.13},
    {0.050, 36.5, 0.12}, {0.070, 37.0, 0.11}, {0.100, 37.5, 0.10},
    {0.150, 38.2, 0.10}, {0.200, 38.8, 0.09}, {0.250, 39.3, 0.09},
    {0.300, 39.7, 0.08}, {0.350, 40.1, 0.08}, {0.400, 40.5, 0.08},
    {0.450, 40.8, 0.07}, {0.500, 41.1, 0.07}, {0.550, 41.4, 0.07},
    {0.600, 41.7, 0.06}, {0.650, 41.9, 0.06}, {0.700, 42.1, 0.06},
    {0.750, 42.3, 0.06}, {0.800, 42.5, 0.06}, {0.850, 42.7, 0.06},
    {0.900, 42.9, 0.06}, {0.950, 43.1, 0.06}, {1.000, 43.3, 0.06},
    {1.100, 43.6, 0.07}, {1.200, 43.9, 0.07}, {1.300, 44.1, 0.08},
    {1.400, 44.3, 0.08}, {1.500, 44.5, 0.09}, {1.600, 44.7, 0.10},
    {1.700, 44.9, 0.11}, {1.800, 45.1, 0.12}, {1.900, 45.3, 0.13},
    {2.000, 45.4, 0.14}
};
static int pantheon_n = 34;

int generate_mock_supernova_data(supernova_point_t **data_out, int *n_out) {
    *n_out = pantheon_n;
    *data_out = (supernova_point_t*)malloc(pantheon_n*sizeof(supernova_point_t));
    for (int i = 0; i < pantheon_n; i++) {
        (*data_out)[i] = pantheon_sample_data[i];
    }
    return 0;
}

double supernova_hubble_residual(double z, const cosmology_params_t *p) {
    cosmology_params_t lcdm;
    cosmology_params_flat_lcdm(&lcdm);
    return distance_modulus(z,p) - distance_modulus(z,&lcdm);
}

int fit_supernova_cpl(const supernova_point_t *data, int n, double *w0_out, double *wa_out, double *chi2_out) {
    cosmology_params_t p;
    cosmology_params_flat_lcdm(&p);
    double best_w0 = -1.0, best_wa = 0.0, best_chi2 = 1e30;
    for (int iw = 0; iw < 21; iw++) {
        double w0 = -1.5 + iw*0.1;
        for (int ia = 0; ia < 21; ia++) {
            double wa = -1.0 + ia*0.1;
            p.w0 = w0; p.wa = wa;
            double c2 = chi2_supernova(data,n,&p);
            if (c2 < best_chi2) { best_chi2 = c2; best_w0 = w0; best_wa = wa; }
        }
    }
    *w0_out = best_w0; *wa_out = best_wa; *chi2_out = best_chi2;
    return 0;
}

double hubble_diagram_slope(const supernova_point_t *data, int n) {
    double sum_x=0, sum_y=0, sum_xy=0, sum_xx=0;
    for (int i = 0; i < n; i++) {
        double logz = log10(data[i].z);
        sum_x += logz; sum_y += data[i].mu_obs;
        sum_xy += logz*data[i].mu_obs; sum_xx += logz*logz;
    }
    return (n*sum_xy - sum_x*sum_y)/(n*sum_xx - sum_x*sum_x);
}

double distance_modulus_residuals_rms(const supernova_point_t *data, int n, const cosmology_params_t *p) {
    double sum_sq = 0.0;
    for (int i = 0; i < n; i++) {
        double res = data[i].mu_obs - distance_modulus(data[i].z,p);
        double sigma = data[i].mu_err;
        if (sigma > 1e-60) sum_sq += (res/sigma)*(res/sigma);
    }
    return sqrt(sum_sq/n);
}


double absolute_magnitude_from_distance_modulus(double mu, double DL_Mpc) {
    return mu - 5.0*log10(DL_Mpc) - 25.0;
}

double sn_standardizable_residual(double stretch, double color, double alpha, double beta, double M0) {
    return M0 + alpha*stretch - beta*color;
}

double tripp_estimator(double mu_obs, double stretch, double color, double alpha, double beta, double M0) {
    return mu_obs - alpha*stretch + beta*color - M0;
}

double hubble_constant_from_sn_absolute_mag(double M_B, double sigma_M) {
    double H0_70 = 70.0;
    return H0_70*pow(10.0, -(M_B + 19.3)/5.0);
}

double peculiar_velocity_error(double z, double v_pec) {
    return 5.0*v_pec/(C_LIGHT_MPS*log(10.0)*z);
}

double lensing_dispersion_holz(double z) {
    return 0.088*z;
}

int sn_quality_cut(double z, double mu_err, double stretch_err, double z_min, double mu_err_max) {
    if (z < z_min) return 0;
    if (mu_err > mu_err_max) return 0;
    return 1;
}

double sn_redshift_distribution_mode(const supernova_point_t *data, int n) {
    double max_z = 0.0; int max_count = 0;
    double hist_z[20]; int hist_n[20];
    for (int i = 0; i < 20; i++) { hist_z[i] = 0.05*i; hist_n[i] = 0; }
    for (int i = 0; i < n; i++) {
        int bin = (int)(data[i].z/0.05);
        if (bin >= 0 && bin < 20) hist_n[bin]++;
        if (hist_n[bin] > max_count) { max_count = hist_n[bin]; max_z = hist_z[bin]; }
    }
    return max_z;
}

double sn_magnitude_dispersion(const supernova_point_t *data, int n) {
    double mean = 0.0;
    for (int i = 0; i < n; i++) mean += data[i].mu_obs;
    mean /= n;
    double var = 0.0;
    for (int i = 0; i < n; i++) { double d = data[i].mu_obs-mean; var += d*d; }
    return sqrt(var/(n-1.0));
}

double sn_redshift_coverage(const supernova_point_t *data, int n) {
    double z_min = 1e10, z_max = 0.0;
    for (int i = 0; i < n; i++) {
        if (data[i].z < z_min) z_min = data[i].z;
        if (data[i].z > z_max) z_max = data[i].z;
    }
    return z_max - z_min;
}
