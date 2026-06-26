
#include "dark_energy_model.h"
#include <math.h>
#include <stdio.h>

double sound_horizon_rd(const cosmology_params_t *p) {
    double z_drag = drag_epoch_zd(p);
    double c = C_LIGHT_MPS/1000.0;
    double H0 = p->h*100.0;
    double z_max = 1e5;
    int n = 2000;
    double dz = (z_max - z_drag)/n;
    double integral = 0.0;
    for (int i = 0; i <= n; i++) {
        double z = z_drag + i*dz;
        double a = 1.0/(1.0+z);
        double R_val = 3.0*p->Omega_b/(4.0*p->Omega_r)*a;
        double cs_sq = 1.0/(3.0*(1.0+R_val));
        double cs = c*sqrt(cs_sq);
        double E = sqrt(hubble_squared_normalized(a,p));
        double fi = cs/(H0*E);
        double w = (i==0||i==n) ? 1.0 : (i%2==0?2.0:4.0);
        integral += w*fi;
    }
    integral *= dz/3.0;
    return integral;
}

double drag_epoch_zd(const cosmology_params_t *p) {
    double ombh2 = p->Omega_b*p->h*p->h;
    double ommh2 = p->Omega_m*p->h*p->h;
    double b1 = 0.313*pow(ommh2,-0.419)*(1.0+0.607*pow(ommh2,0.674));
    double b2 = 0.238*pow(ommh2,0.223);
    double zd = 1291.0*pow(ommh2,0.251)/(1.0+0.659*pow(ommh2,0.828))*(1.0+b1*pow(ombh2,b2));
    return zd;
}

double cpl_pivot_redshift_gauss(const supernova_point_t *data, int n) {
    double sum_wz = 0, sum_w = 0;
    for (int i = 0; i < n; i++) {
        double w = 1.0/(data[i].mu_err*data[i].mu_err);
        sum_wz += w*data[i].z;
        sum_w += w;
    }
    return (sum_w > 0) ? sum_wz/sum_w : 0.3;
}

/* cpl_figure_of_merit and detf_fom are defined in statistics.c */


double friedmann_first_derivative_H(double a, const cosmology_params_t *p) {
    double E2 = hubble_squared_normalized(a, p);
    double E = sqrt(E2);
    double H0 = p->h*100.0;
    double dE2_da = -3.0*p->Omega_m/(a*a*a*a) - 4.0*p->Omega_r/(a*a*a*a*a) - 2.0*p->Omega_k/(a*a*a);
    double w0 = p->w0, wa = p->wa;
    double exponent = -3.0*(1.0+w0+wa)*log(a) + 3.0*wa*(a-1.0);
    double rho_de_ratio = exp(exponent);
    dE2_da += p->Omega_de*rho_de_ratio*(-3.0*(1.0+w0+wa)/a + 3.0*wa);
    return H0*dE2_da/(2.0*E);
}

double expansion_rate_ratio(double z1, double z2, const cosmology_params_t *p) {
    double H1 = hubble_z(z1, p);
    double H2 = hubble_z(z2, p);
    if (H2 < 1e-30) return 1e10;
    return H1/H2;
}

double ricci_scalar_evolution(double a, const cosmology_params_t *p) {
    double H0_si = p->h*100.0*1000.0/Mpc_TO_M;
    double E2 = hubble_squared_normalized(a, p);
    double H = H0_si*sqrt(E2);
    double dH_dt = -1.5*H*H*(1.0 + effective_w(1.0/a-1.0, p)*Omega_de_a(a, p));
    return -6.0*(dH_dt + 2.0*H*H);
}

double weyl_tensor_magnitude(double a, const cosmology_params_t *p) {
    double Om_a = Omega_m_a(a, p);
    double H0_si = p->h*100.0*1000.0/Mpc_TO_M;
    double E2 = hubble_squared_normalized(a, p);
    double H_sq = H0_si*H0_si*E2;
    return H_sq*Om_a/a;
}

double friedmann_acceleration(double a, const cosmology_params_t *p) {
    double E2 = hubble_squared_normalized(a, p);
    double Om_a = p->Omega_m/(a*a*a*E2);
    double Ode_a = Omega_de_a(a, p);
    double w_a = p->w0 + p->wa*(1.0-a);
    double H0_si = p->h*100.0*1000.0/Mpc_TO_M;
    double H_si = H0_si*sqrt(E2);
    return -0.5*H_si*H_si*a*(Om_a + (1.0+3.0*w_a)*Ode_a);
}

double friedmann_third_derivative(double a, const cosmology_params_t *p) {
    double E2 = hubble_squared_normalized(a, p);
    double E = sqrt(E2);
    double H0 = p->h*100.0;
    double Om = p->Omega_m;
    double Ode = p->Omega_de;
    double w0 = p->w0, wa = p->wa;
    double w_a = w0 + wa*(1.0-a);
    double rho_de_ratio = dark_energy_density_ratio(a, p);
    double term1 = -3.0*Om/(a*a*a*a) - 12.0*p->Omega_r/(a*a*a*a*a);
    double term2 = Ode*rho_de_ratio*(-3.0*(1.0+w0+wa)/a + 3.0*wa);
    double term3 = (term1 + term2)/(2.0*E);
    return H0*H0*H0*term3;
}

double cmb_shift_parameter(double z_star, const cosmology_params_t *p) {
    double DM = transverse_comoving_distance(z_star, p);
    double DH = hubble_distance_Mpc(p);
    double R = sqrt(p->Omega_m)*DM/DH;
    return R;
}

double cmb_acoustic_scale(double z_star, const cosmology_params_t *p) {
    double DM = transverse_comoving_distance(z_star, p);
    double rs = sound_horizon_rd(p);
    double theta_star = rs/DM;
    return theta_star;
}

double bao_alpha_parallel(double z, const cosmology_params_t *p) {
    cosmology_params_t fid;
    cosmology_params_planck2018(&fid);
    return D_H(z, p)/D_H(z, &fid);
}

double bao_alpha_perp(double z, const cosmology_params_t *p) {
    cosmology_params_t fid;
    cosmology_params_planck2018(&fid);
    return D_M(z, p)/D_M(z, &fid);
}

double bao_alpha_iso(double z, const cosmology_params_t *p) {
    cosmology_params_t fid;
    cosmology_params_planck2018(&fid);
    return D_V(z, p)/D_V(z, &fid);
}

double bao_alpha_ap(double z, const cosmology_params_t *p) {
    double alpha_par = bao_alpha_parallel(z, p);
    double alpha_perp = bao_alpha_perp(z, p);
    return pow(alpha_par, 1.0/3.0)*pow(alpha_perp, 2.0/3.0);
}

double bao_epsilon(double z, const cosmology_params_t *p) {
    double alpha_par = bao_alpha_parallel(z, p);
    double alpha_perp = bao_alpha_perp(z, p);
    return pow(alpha_par/alpha_perp, 1.0/3.0);
}

double bao_chi2_isotropic(double DV_obs, double DV_err, double z, const cosmology_params_t *p) {
    double DV_model = D_V(z, p);
    double diff = DV_obs - DV_model;
    return diff*diff/(DV_err*DV_err);
}

double cmb_theta_mc(double z_star, const cosmology_params_t *p) {
    double DM = transverse_comoving_distance(z_star, p);
    double rs = sound_horizon_rd(p);
    if (DM < 1e-30) return 0.0;
    return rs/DM;
}

double cmb_l_a(double z_star, const cosmology_params_t *p) {
    double DM = transverse_comoving_distance(z_star, p);
    double rs = sound_horizon_rd(p);
    if (rs < 1e-30) return 0.0;
    return M_PI*DM/rs;
}

double cmb_omega_b_h2_planck(void) {
    return OMEGA_B_PLANCK * 0.674*0.674;
}
