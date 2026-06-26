
#include "dark_energy_model.h"
#include <math.h>

double growth_factor_D(double a, const cosmology_params_t *p) {
    if (a < 1e-5) return a;
    int n = 1000;
    double a_start = 1e-5;
    double da = (a - a_start)/n;
    double D = a_start;
    double dD_da = 1.0;
    for (int i = 0; i < n; i++) {
        double a_i = a_start + i*da;
        double a_mid = a_i + 0.5*da;
        double E2 = hubble_squared_normalized(a_mid,p);
        if (E2 < 1e-30) E2 = 1e-30;
        double Om_a = p->Omega_m/(a_mid*a_mid*a_mid*E2);
        double gamma = 2.0 + 0.5*(1.0/E2)*
            (-3.0*p->Omega_m/(a_mid*a_mid*a_mid*a_mid)
             + 3.0*p->Omega_de/(E2)*dark_energy_density_ratio(a_mid,p)
             *(p->w0+p->wa*(1.0-a_mid)));
        double coeff = 1.5*Om_a/(a_mid*a_mid);
        double k1a = dD_da;
        double k1b = -(gamma/a_mid)*dD_da + coeff*D;
        double k2a = dD_da + 0.5*da*k1b;
        double k2b = -(gamma/(a_mid+0.5*da))*(dD_da+0.5*da*k1b) + coeff*(D+0.5*da*k1a);
        double k3a = dD_da + 0.5*da*k2b;
        double k3b = -(gamma/(a_mid+0.5*da))*(dD_da+0.5*da*k2b) + coeff*(D+0.5*da*k2a);
        double k4a = dD_da + da*k3b;
        double k4b = -(gamma/(a_mid+da))*(dD_da+da*k3b) + coeff*(D+da*k3a);
        D += da*(k1a+2.0*k2a+2.0*k3a+k4a)/6.0;
        dD_da += da*(k1b+2.0*k2b+2.0*k3b+k4b)/6.0;
    }
    double D_norm = D;
    if (D_norm < 1e-30) D_norm = 1e-30;
    return D/D_norm;
}

double growth_rate_f(double a, const cosmology_params_t *p) {
    double da = 1e-5;
    double D_plus = growth_factor_D(a,p);
    double D_minus = growth_factor_D(a-da,p);
    if (D_plus < 1e-30) D_plus = 1e-30;
    return a * (D_plus - D_minus)/(da * D_plus);
}

double growth_index_gamma(double a, const cosmology_params_t *p) {
    double f_val = growth_rate_f(a,p);
    double E2 = hubble_squared_normalized(a,p);
    double Om_a = p->Omega_m/(a*a*a*E2);
    if (Om_a < 1e-30 || f_val < 1e-30) return 0.55;
    return log(f_val)/log(Om_a);
}

double sigma_rz(double R, double z, const cosmology_params_t *p) {
    double D_z = growth_factor_D(1.0/(1.0+z),p);
    double D_0 = growth_factor_D(1.0,p);
    double D_norm = D_z/D_0;
    double sigma_R0 = p->sigma8 * pow(R/8.0, -0.1*(p->n_s-1.0));
    return sigma_R0 * D_norm;
}

double f_sigma8(double z, const cosmology_params_t *p) {
    double a = 1.0/(1.0+z);
    double f_val = growth_rate_f(a,p);
    double sig8z = sigma_rz(8.0,z,p);
    return f_val * sig8z;
}

double sigma8_z0(const cosmology_params_t *p) {
    return p->sigma8;
}

double transfer_function_bbks(double k, const cosmology_params_t *p) {
    double Gamma_eff = p->Omega_m * p->h;
    double q = k/(Gamma_eff);
    double T = log(1.0+2.34*q)/(2.34*q);
    double denom = 1.0 + 3.89*q + pow(16.1*q,2) + pow(5.46*q,3) + pow(6.71*q,4);
    T /= pow(denom, 0.25);
    return T;
}

double transfer_function_eh(double k, const cosmology_params_t *p) {
    double omh2 = p->Omega_m * p->h * p->h;
    double obh2 = p->Omega_b * p->h * p->h;
    double s = 44.5*log(9.83/omh2)/sqrt(1.0+10.0*pow(obh2,0.75));
    double alpha = 1.0 - 0.328*log(431.0*omh2)*obh2/omh2 + 0.38*log(22.3*omh2)*pow(obh2/omh2,2);
    double Gamma = p->Omega_m*p->h*(alpha+(1.0-alpha)/(1.0+pow(0.43*k*s,4)));
    double q = k/Gamma;
    double L0 = log(2.0*exp(1.0)+1.8*q);
    double C0 = 14.2 + 731.0/(1.0+62.5*q);
    double T = L0/(L0+C0*q*q);
    return T;
}

double dimensionless_power(double k, double z, const cosmology_params_t *p) {
    double D_z = growth_factor_D(1.0/(1.0+z),p);
    double D_0 = growth_factor_D(1.0,p);
    double T_k = transfer_function_bbks(k,p);
    double k_pivot = 0.05;
    double Delta2 = p->A_s * pow(k/k_pivot, p->n_s-1.0) * T_k*T_k * (D_z*D_z)/(D_0*D_0);
    return Delta2;
}

double growth_index_ode(double a, const cosmology_params_t *p) {
    double E2 = hubble_squared_normalized(a,p);
    double Om_a = p->Omega_m/(a*a*a*E2);
    double w_a = p->w0 + p->wa*(1.0-a);
    double term1 = Om_a > 1e-30 ? pow(Om_a, 0.55) : 0.0;
    double term2 = (3.0*0.55 - 1.0 + w_a*(1.0-Om_a));
    if (fabs(Om_a-1.0) < 1e-10) return 0.55;
    return 0.55 + (term1 - term2)*0.1;
}


double growth_suppression_factor(double z, const cosmology_params_t *p) {
    double D_LCDM = growth_factor_D(1.0/(1.0+z), p);
    cosmology_params_t lcdm;
    cosmology_params_flat_lcdm(&lcdm);
    double D_ref = growth_factor_D(1.0/(1.0+z), &lcdm);
    if (D_ref < 1e-30) return 1.0;
    return D_LCDM/D_ref;
}

double growth_factor_log_derivative(double a, const cosmology_params_t *p) {
    double f_val = growth_rate_f(a, p);
    return f_val/a;
}

double sigma8_evolution(double z, const cosmology_params_t *p) {
    return sigma_rz(8.0, z, p);
}

double matter_power_spectrum_normalization(double z, const cosmology_params_t *p) {
    double D_z = growth_factor_D(1.0/(1.0+z), p);
    double D_0 = growth_factor_D(1.0, p);
    double norm = (D_z*D_z)/(D_0*D_0);
    return norm;
}

double effective_spectral_index(double k, const cosmology_params_t *p) {
    double dk = 0.01*k;
    double P1 = dimensionless_power(k-dk, 0.0, p);
    double P2 = dimensionless_power(k+dk, 0.0, p);
    if (P1 < 1e-60 || P2 < 1e-60) return p->n_s;
    return log(P2/P1)/log((k+dk)/(k-dk));
}

double nonlinear_scale(double z, const cosmology_params_t *p) {
    double k_nl = 0.1;
    for (int iter = 0; iter < 20; iter++) {
        double Delta2 = dimensionless_power(k_nl, z, p);
        if (Delta2 > 1.0) k_nl *= 0.9;
        else k_nl *= 1.1;
    }
    return k_nl;
}

double sigma_r_tophat(double R, double z, const cosmology_params_t *p) {
    return sigma_rz(R, z, p);
}

double window_function_tophat(double kR) {
    if (kR < 1e-30) return 1.0;
    return 3.0*(sin(kR) - kR*cos(kR))/(kR*kR*kR);
}

double correlation_function_xi(double r, double z, const cosmology_params_t *p) {
    double xi = 0.0;
    int nk = 500;
    double k_min = 1e-4, k_max = 10.0;
    double dlnk = (log(k_max)-log(k_min))/nk;
    for (int i = 0; i <= nk; i++) {
        double k = k_min*exp(i*dlnk);
        double P = dimensionless_power(k, z, p)/(k*k*k)*2.0*M_PI*M_PI;
        double sinc_kr = (k*r > 1e-30) ? sin(k*r)/(k*r) : 1.0;
        double w = (i==0||i==nk)?1.0:(i%2==0?2.0:4.0);
        xi += w*P*sinc_kr*k;
    }
    return xi*dlnk/3.0/(2.0*M_PI*M_PI);
}

double bao_wavelength(double z, const cosmology_params_t *p) {
    double rd = sound_horizon_rd(p);
    return rd;
}

double bao_perp_scale(double z, const cosmology_params_t *p) {
    double DM = transverse_comoving_distance(z, p);
    double rd = sound_horizon_rd(p);
    return DM/rd;
}

double bao_par_scale(double z, const cosmology_params_t *p) {
    double DH = D_H(z, p);
    double rd = sound_horizon_rd(p);
    return DH/rd;
}

double rsd_beta_parameter(double z, const cosmology_params_t *p, double b_gal) {
    double f_val = growth_rate_f(1.0/(1.0+z), p);
    if (b_gal < 1e-30) return 0.0;
    return f_val/b_gal;
}

double linear_bias_approx(double z, double b0) {
    return b0*sqrt(1.0+z);
}

double zeldovich_approx_displacement(double z, const cosmology_params_t *p) {
    double D = growth_factor_D(1.0/(1.0+z), p);
    double D0 = growth_factor_D(1.0, p);
    return (D > 1e-30) ? D/D0 : 1.0;
}

double streaming_model_kernel(double r, double sigma_v) {
    return exp(-0.5*r*r/(sigma_v*sigma_v));
}

double kaiser_effect_power(double mu, double beta) {
    return (1.0+beta*mu*mu)*(1.0+beta*mu*mu);
}

double finger_of_god_damping(double k, double mu, double sigma_v, double a, double H) {
    double sigma_p = sigma_v/(a*H);
    return exp(-0.5*k*k*mu*mu*sigma_p*sigma_p);
}

double galaxy_power_spectrum_multipole(double k, double P_m, double b, double f, int ell) {
    double beta = f/b;
    if (ell == 0) return (b*b + 2.0/3.0*b*f + 0.2*f*f)*P_m;
    if (ell == 2) return (4.0/3.0*b*f + 4.0/7.0*f*f)*P_m;
    if (ell == 4) return (8.0/35.0*f*f)*P_m;
    return 0.0;
}

double hubble_drag_friction_term(double a, const cosmology_params_t *p) {
    double E2 = hubble_squared_normalized(a, p);
    double E = sqrt(E2);
    double H0 = p->h*100.0;
    double dE_da = -0.5*(3.0*p->Omega_m/(a*a*a*a) + 4.0*p->Omega_r/(a*a*a*a*a))/E;
    return H0*(E/a + dE_da);
}

double poisson_equation_source(double k, double a, double delta_m, const cosmology_params_t *p) {
    double Om_a = Omega_m_a(a, p);
    double H0_si = p->h*100.0*1000.0/Mpc_TO_M;
    double rho_m = Om_a*RHO_CRIT0_SI/(a*a*a);
    return -4.0*M_PI*G_NEWTON_M3KG1S2*rho_m*delta_m/(k*k);
}
