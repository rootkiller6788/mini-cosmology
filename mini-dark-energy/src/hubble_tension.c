
#include "dark_energy_model.h"
#include <math.h>
#include <stdio.h>

hubble_tension_t hubble_tension_compute(double H0_early, double sigma_early, double H0_late, double sigma_late) {
    hubble_tension_t ht;
    ht.H0_early = H0_early; ht.sigma_early = sigma_early;
    ht.H0_late = H0_late; ht.sigma_late = sigma_late;
    double diff = H0_late - H0_early;
    double sigma_diff = sqrt(sigma_early*sigma_early + sigma_late*sigma_late);
    ht.tension_sigma = fabs(diff)/sigma_diff;
    double w_early = 1.0/(sigma_early*sigma_early);
    double w_late = 1.0/(sigma_late*sigma_late);
    ht.H0_combined = (w_early*H0_early + w_late*H0_late)/(w_early + w_late);
    ht.sigma_combined = sqrt(1.0/(w_early + w_late));
    return ht;
}

double hubble_tension_pvalue(double tension_sigma) {
    double x = tension_sigma/sqrt(2.0);
    double erfc_approx = 1.0 - (x >= 0 ?
        (1.0 - 1.0/(1.0 + 0.278393*x + 0.230389*x*x + 0.000972*x*x*x + 0.078108*x*x*x*x)) :
        0.0);
    if (erfc_approx < 0) erfc_approx = 0;
    return erfc_approx;
}

double H0_from_cmb(double theta_star, double r_d, double D_M_star) {
    return theta_star * r_d / D_M_star;
}

double H0_distance_ladder(double mu_host, double z_host, double mu_calibrator, double z_calibrator) {
    double dL_host = pow(10.0, (mu_host-25.0)/5.0);
    double dL_cal = pow(10.0, (mu_calibrator-25.0)/5.0);
    double H0_est = C_LIGHT_MPS*1000.0*z_host/(dL_host*Mpc_TO_M);
    return H0_est;
}

double ede_fraction(double z, double f_ede_max, double z_c, double sigma_z) {
    return f_ede_max * exp(-(z-z_c)*(z-z_c)/(2.0*sigma_z*sigma_z));
}

double hubble_z_ede(double z, const cosmology_params_t *p, double f_ede_max, double z_c) {
    double H = hubble_z(z,p);
    double f_ede = ede_fraction(z, f_ede_max, z_c, 200.0);
    return H * sqrt(1.0 + f_ede);
}

double S8_parameter(double Omega_m, double sigma8) {
    return sigma8 * sqrt(Omega_m/0.3);
}

double s8_tension(double S8_1, double sig_S8_1, double S8_2, double sig_S8_2) {
    double diff = S8_1 - S8_2;
    double sigma = sqrt(sig_S8_1*sig_S8_1 + sig_S8_2*sig_S8_2);
    return fabs(diff)/sigma;
}

double hubble_z_interacting_de(double z, const cosmology_params_t *p, double xi) {
    double H_std = hubble_z(z,p);
    double a = 1.0/(1.0+z);
    double correction = 1.0 + xi*(1.0 - a*a*a)/(3.0*(p->w0+1e-30));
    if (correction < 0) correction = 1.0;
    return H_std * sqrt(correction);
}

double hubble_z_ddm(double z, const cosmology_params_t *p, double Gamma_ddm, double f_ddm) {
    double H_std = hubble_z(z,p);
    double t = cosmic_time(z,p)*1e9*31556952.0;
    double decay_factor = 1.0 - f_ddm*(1.0 - exp(-Gamma_ddm*t));
    if (decay_factor < 0.1) decay_factor = 0.1;
    return H_std * sqrt(decay_factor);
}


double hubble_tension_significance_planck_sh0es(void) {
    double H0_cmb = 67.4, sig_cmb = 0.5;
    double H0_sn = 73.04, sig_sn = 1.04;
    double diff = H0_sn - H0_cmb;
    double sigma = sqrt(sig_cmb*sig_cmb + sig_sn*sig_sn);
    return diff/sigma;
}

double hubble_tension_early_late_combined(double *H0_vals, double *sigma_vals, int n_early, int n_late) {
    double w_sum = 0.0, h_sum = 0.0;
    for (int i = 0; i < n_early + n_late; i++) {
        double w = 1.0/(sigma_vals[i]*sigma_vals[i]);
        w_sum += w;
        h_sum += w*H0_vals[i];
    }
    return h_sum/w_sum;
}

int resolution_model_ranking(double delta_chi2_ede, double delta_chi2_interacting, double delta_chi2_ddm) {
    if (delta_chi2_ede > delta_chi2_interacting && delta_chi2_ede > delta_chi2_ddm) return 1;
    if (delta_chi2_interacting > delta_chi2_ede && delta_chi2_interacting > delta_chi2_ddm) return 2;
    return 3;
}

double combined_h0_error(double sigma_early, double sigma_late) {
    double w_early = 1.0/(sigma_early*sigma_early);
    double w_late = 1.0/(sigma_late*sigma_late);
    return sqrt(1.0/(w_early + w_late));
}

double tension_gaussian_pvalue(double tension_sigma) {
    double x = fabs(tension_sigma);
    double t = 1.0/(1.0 + 0.2316419*x);
    double phi = exp(-0.5*x*x)/sqrt(2.0*M_PI);
    double cdf = 1.0 - phi*(0.3193815*t - 0.3565638*t*t + 1.7814779*t*t*t - 1.821256*t*t*t*t + 1.3302744*t*t*t*t*t);
    return 2.0*(1.0 - cdf);
}

double hubble_tension_quantile(double alpha, const hubble_tension_t *ht) {
    double diff = ht->H0_late - ht->H0_early;
    double sigma = sqrt(ht->sigma_early*ht->sigma_early + ht->sigma_late*ht->sigma_late);
    return diff/sigma;
}

double modified_gravity_hubble(double z, double mu0, double Sigma0, const cosmology_params_t *p) {
    double H_std = hubble_z(z, p);
    double a = 1.0/(1.0+z);
    double mu = 1.0 + mu0*a*a*a;
    double Sigma = 1.0 + Sigma0*a*a*a;
    double correction = mu/Sigma;
    if (correction < 0.1) correction = 0.1;
    return H_std*sqrt(correction);
}

double effective_gravitational_constant(double z, double mu0, double G_N) {
    double a = 1.0/(1.0+z);
    return G_N*(1.0 + mu0*a*a*a);
}

double sigma8_tension_prediction(double H0, double Omega_m, double sigma8) {
    return sigma8*sqrt(Omega_m/0.3);
}

int is_tension_significant(double tension_sigma, double threshold) {
    return (tension_sigma > threshold) ? 1 : 0;
}

double tension_covariance_ellipse_area(double sigma_w0, double sigma_wa, double rho) {
    double det = sigma_w0*sigma_w0*sigma_wa*sigma_wa*(1.0-rho*rho);
    if (det < 0) return 0;
    return M_PI*sqrt(det);
}

double figure_of_merit_area(double sigma_w0, double sigma_wa, double rho) {
    double det = sigma_w0*sigma_w0*sigma_wa*sigma_wa*(1.0-rho*rho);
    if (det < 0) return 0;
    return 1.0/sqrt(det);
}

double w0_wa_contour_area_68cl(double sigma_w0, double sigma_wa, double rho) {
    double delta_chi2 = 2.3;
    return M_PI*delta_chi2*sqrt(sigma_w0*sigma_w0*sigma_wa*sigma_wa*(1.0-rho*rho));
}

double w0_wa_contour_area_95cl(double sigma_w0, double sigma_wa, double rho) {
    double delta_chi2 = 5.99;
    return M_PI*delta_chi2*sqrt(sigma_w0*sigma_w0*sigma_wa*sigma_wa*(1.0-rho*rho));
}

double dark_energy_task_force_stage(double sigma_w0, double sigma_wa, double rho) {
    double fom = figure_of_merit_area(sigma_w0, sigma_wa, rho);
    if (fom > 200) return 4;
    if (fom > 100) return 3;
    if (fom > 50) return 2;
    return 1;
}
