
#include "dark_energy_model.h"
#include <stdio.h>
#include <math.h>

void cosmology_params_planck2018(cosmology_params_t *p) {
    p->h = 0.674; p->Omega_m = 0.3153; p->Omega_Lambda = 0.6847;
    p->Omega_r = 9.0e-5; p->Omega_k = 0.0007; p->Omega_b = 0.0493;
    p->w0 = -1.0; p->wa = 0.0; p->sigma8 = 0.811; p->n_s = 0.9649;
    p->A_s = 2.100e-9; p->tau_reio = 0.0544; p->T_cmb = 2.7255;
    p->N_eff = 3.046; p->sum_mnu = 0.06; p->Omega_de = p->Omega_Lambda;
}

void cosmology_params_flat_lcdm(cosmology_params_t *p) {
    cosmology_params_planck2018(p);
    p->Omega_k = 0.0; p->w0 = -1.0; p->wa = 0.0;
    p->Omega_de = 1.0 - p->Omega_m - p->Omega_r;
}

void cosmology_params_wcdm(cosmology_params_t *p, double w, double Om) {
    cosmology_params_flat_lcdm(p);
    p->w0 = w; p->Omega_m = Om;
    p->Omega_de = 1.0 - Om - p->Omega_r;
}

void cosmology_params_cpl(cosmology_params_t *p, double w0, double wa, double Om) {
    cosmology_params_flat_lcdm(p);
    p->w0 = w0; p->wa = wa; p->Omega_m = Om;
    p->Omega_de = 1.0 - Om - p->Omega_r;
}

int cosmology_params_validate(const cosmology_params_t *p) {
    if (p->Omega_m < 0.0 || p->Omega_m > 2.0) return 0;
    if (p->Omega_Lambda < 0.0 || p->Omega_Lambda > 2.0) return 0;
    if (p->h <= 0.0 || p->h > 2.0) return 0;
    if (p->T_cmb <= 0.0) return 0;
    if (p->sigma8 <= 0.0) return 0;
    return 1;
}

void cosmology_params_print(const cosmology_params_t *p) {
    printf("H0=%.2f km/s/Mpc  Om=%.4f  OL=%.4f  Ok=%.4f  w0=%.4f  wa=%.4f  s8=%.4f\n",
           p->h*100.0, p->Omega_m, p->Omega_Lambda, p->Omega_k, p->w0, p->wa, p->sigma8);
}

double cosmology_params_derived(cosmology_params_t *p) {
    double Omega_total = p->Omega_m + p->Omega_Lambda + p->Omega_r;
    p->Omega_k = 1.0 - Omega_total;
    p->Omega_de = p->Omega_Lambda;
    return p->Omega_k;
}

double age_of_universe(const cosmology_params_t *p) {
    double H0_kmsMpc = p->h * 100.0;
    double t_H_Gyr = (Mpc_TO_M/1000.0)/H0_kmsMpc/31556952.0/1e9;
    int n = 2000; double a_min = 1e-6; double da = (1.0-a_min)/n;
    double integral = 0.0;
    for (int i = 0; i <= n; i++) {
        double a = a_min + i*da;
        double E = sqrt(hubble_squared_normalized(a,p));
        double fi = 1.0/(a*E);
        double w = (i==0||i==n) ? 1.0 : (i%2==0?2.0:4.0);
        integral += w*fi;
    }
    integral *= da/3.0;
    return t_H_Gyr * integral;
}

double acceleration_redshift(const cosmology_params_t *p) {
    if (p->w0 == -1.0 && p->wa == 0.0) {
        double a_acc = pow(p->Omega_m/(2.0*p->Omega_Lambda), 1.0/3.0);
        return 1.0/a_acc - 1.0;
    }
    double z_lo = 0.0, z_hi = 10.0;
    for (int iter = 0; iter < 50; iter++) {
        double z_mid = (z_lo+z_hi)/2.0;
        double a_mid = 1.0/(1.0+z_mid);
        double E2 = hubble_squared_normalized(a_mid,p);
        double Om_a = p->Omega_m/(a_mid*a_mid*a_mid*E2);
        double w_a = p->w0 + p->wa*(1.0-a_mid);
        double exponent = -3.0*(1.0+p->w0+p->wa)*log(a_mid)+3.0*p->wa*(a_mid-1.0);
        double Ode_a = p->Omega_de*exp(exponent)/E2;
        double q = 0.5*Om_a + 0.5*(1.0+3.0*w_a)*Ode_a;
        if (q > 0) z_lo = z_mid; else z_hi = z_mid;
    }
    return (z_lo+z_hi)/2.0;
}

double Omega_m_a(double a, const cosmology_params_t *p) {
    double E2 = hubble_squared_normalized(a,p);
    return p->Omega_m/(a*a*a*E2);
}

double Omega_de_a(double a, const cosmology_params_t *p) {
    double E2 = hubble_squared_normalized(a,p);
    double w0=p->w0, wa=p->wa;
    double exponent = -3.0*(1.0+w0+wa)*log(a) + 3.0*wa*(a-1.0);
    return p->Omega_de*exp(exponent)/E2;
}


#include "dark_energy_model.h"
#include <stdio.h>
#include <math.h>

void cosmology_params_wmap9(cosmology_params_t *p) {
    p->h=0.700; p->Omega_m=0.279; p->Omega_Lambda=0.721;
    p->Omega_r=8.5e-5; p->Omega_k=-0.001; p->Omega_b=0.0463;
    p->w0=-1.0; p->wa=0.0; p->sigma8=0.821; p->n_s=0.972;
    p->A_s=2.43e-9; p->tau_reio=0.089; p->T_cmb=2.72548;
    p->N_eff=3.046; p->sum_mnu=0.0; p->Omega_de=p->Omega_Lambda;
}

void cosmology_params_desi2024(cosmology_params_t *p) {
    p->h=0.680; p->Omega_m=0.295; p->Omega_Lambda=0.705;
    p->Omega_r=9.0e-5; p->Omega_k=0.0; p->Omega_b=0.048;
    p->w0=-0.99; p->wa=-0.10; p->sigma8=0.805; p->n_s=0.965;
    p->A_s=2.10e-9; p->tau_reio=0.055; p->T_cmb=2.7255;
    p->N_eff=3.046; p->sum_mnu=0.06; p->Omega_de=p->Omega_Lambda;
}

void cosmology_params_euclid_fiducial(cosmology_params_t *p) {
    p->h=0.67; p->Omega_m=0.32; p->Omega_Lambda=0.68;
    p->Omega_r=9.0e-5; p->Omega_k=0.0; p->Omega_b=0.05;
    p->w0=-1.0; p->wa=0.0; p->sigma8=0.83; p->n_s=0.96;
    p->A_s=2.1e-9; p->tau_reio=0.06; p->T_cmb=2.7255;
    p->N_eff=3.046; p->sum_mnu=0.06; p->Omega_de=p->Omega_Lambda;
}

double H0_to_si(const cosmology_params_t *p) {
    return p->h * 100.0 * 1000.0 / Mpc_TO_M;
}

double hubble_distance_Mpc(const cosmology_params_t *p) {
    return C_LIGHT_MPS/(p->h*100.0*1000.0/Mpc_TO_M)/Mpc_TO_M;
}

void physical_densities(const cosmology_params_t *p, double *omch2, double *ombh2, double *onuh2) {
    double h2 = p->h*p->h;
    *ombh2 = p->Omega_b*h2;
    *omch2 = (p->Omega_m - p->Omega_b)*h2;
    *onuh2 = p->sum_mnu/93.14;
}

double recombination_redshift(const cosmology_params_t *p) {
    double ombh2 = p->Omega_b*p->h*p->h;
    double ommh2 = p->Omega_m*p->h*p->h;
    double g1 = 0.0783*pow(ombh2,-0.238)/(1.0+39.5*pow(ombh2,0.763));
    double g2 = 0.560/(1.0+21.1*pow(ombh2,1.81));
    return 1048.0*(1.0+0.00124*pow(ombh2,-0.738))*(1.0+g1*pow(ommh2,g2));
}

double equality_redshift(const cosmology_params_t *p) {
    return p->Omega_m/p->Omega_r - 1.0;
}

double optical_depth_to_reionization(const cosmology_params_t *p, double z_reion) {
    double c = C_LIGHT_MPS/1000.0;
    double H0 = p->h*100.0;
    double n_H0 = p->Omega_b*RHO_CRIT0_SI/(1.673e-27);
    double sigma_T = 6.652458e-29;
    double tau = 0.0;
    int n_steps = 1000;
    double dz = z_reion/n_steps;
    for (int i = 0; i <= n_steps; i++) {
        double z = i*dz;
        double a = 1.0/(1.0+z);
        double n_e = n_H0/(a*a*a)*0.88;
        double E = sqrt(hubble_squared_normalized(a,p));
        double dt_dz = 1.0/(H0*(1.0+z)*E);
        double w = (i==0||i==n_steps)?1.0:(i%2==0?2.0:4.0);
        tau += w*n_e*sigma_T*c*dt_dz;
    }
    return tau*dz/3.0;
}

double planck_optical_depth(void) { return 0.0544; }
double reionization_redshift_mean(const cosmology_params_t *p) { return 7.67; }

double thomson_scattering_rate(double z, const cosmology_params_t *p) {
    double n_e0 = p->Omega_b * RHO_CRIT0_SI / 1.673e-27;
    double a = 1.0/(1.0+z);
    double n_e = n_e0/(a*a*a) * 0.88;
    return n_e * 6.652458e-29 * C_LIGHT_MPS;
}

double visibility_function_peak(const cosmology_params_t *p) {
    double zd = drag_epoch_zd(p);
    double z_rec = recombination_redshift(p);
    return (zd + z_rec)/2.0;
}

double planck_h0_68cl_lower(void) { return 66.9; }
double planck_h0_68cl_upper(void) { return 67.9; }
double sh0es_h0_68cl_lower(void) { return 72.0; }
double sh0es_h0_68cl_upper(void) { return 74.1; }
double des_h0_68cl_mean(void) { return 67.5; }
double kids_h0_68cl_mean(void) { return 68.0; }

double planck_s8_68cl_mean(void) { return 0.832; }
double kids_s8_68cl_mean(void) { return 0.759; }
double des_s8_68cl_mean(void) { return 0.776; }

double parameter_prior_volume_ratio(double prior_min_1, double prior_max_1, double prior_min_2, double prior_max_2) {
    double vol1 = prior_max_1 - prior_min_1;
    double vol2 = prior_max_2 - prior_min_2;
    if (vol2 < 1e-60) return 1e10;
    return vol1/vol2;
}
