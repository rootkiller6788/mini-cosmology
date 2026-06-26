
#include "dark_energy_model.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * L1: Model Naming & Classification
 * ================================================================ */

const char *de_model_name(de_model_type_t type) {
    static const char *names[] = {"LambdaCDM","wCDM","CPL","Quintessence","Phantom","K-essence","Early Dark Energy","Interacting DE","DGP Braneworld","f(R) Gravity"};
    if (type < 0 || type >= DE_MODEL_COUNT) return "Unknown";
    return names[type];
}

thawing_freezing_t classify_thawing_freezing(double Gamma) {
    if (Gamma > 1.0) return THAWING;
    if (Gamma < 1.0 && Gamma > 0.0) return FREEZING;
    return THAWING_FREEZING_UNDEFINED;
}

double eos_cpl(double a, double w0, double wa) {
    return w0 + wa * (1.0 - a);
}

double eos_constant(double w) {
    return w;
}

double hubble_squared_normalized(double a, const cosmology_params_t *p) {
    double Om = p->Omega_m;
    double Or = p->Omega_r;
    double Ok = p->Omega_k;
    double Ode = p->Omega_de;
    double w0 = p->w0;
    double wa = p->wa;
    double E2 = Om/(a*a*a) + Or/(a*a*a*a) + Ok/(a*a);
    double exponent = -3.0*(1.0+w0+wa)*log(a) + 3.0*wa*(a-1.0);
    double rho_de_ratio = exp(exponent);
    E2 += Ode * rho_de_ratio;
    if (E2 < 0.0) E2 = 1e-30;
    return E2;
}

double hubble_z(double z, const cosmology_params_t *p) {
    double a = 1.0/(1.0+z);
    double E = sqrt(hubble_squared_normalized(a,p));
    return p->h * 100.0 * E;
}

double lookback_time(double z, const cosmology_params_t *p) {
    double H0_kmsMpc = p->h * 100.0;
    double t_H_Gyr = (Mpc_TO_M / 1000.0) / H0_kmsMpc / 31556952.0 / 1e9;
    int n = 1000;
    double dz = z / n;
    double integral = 0.0;
    for (int i = 0; i <= n; i++) {
        double zi = i * dz;
        double ai = 1.0/(1.0+zi);
        double Ei = sqrt(hubble_squared_normalized(ai,p));
        double fi = 1.0/((1.0+zi)*Ei);
        double w = (i==0||i==n) ? 1.0 : (i%2==0?2.0:4.0);
        integral += w * fi;
    }
    integral *= dz/3.0;
    return t_H_Gyr * integral;
}

double cosmic_time(double z, const cosmology_params_t *p) {
    double H0_kmsMpc = p->h * 100.0;
    double t_H_Gyr = (Mpc_TO_M/1000.0)/H0_kmsMpc/31556952.0/1e9;
    int n = 2000;
    double a_min = 1e-6;
    double da = (1.0 - a_min)/n;
    double t0_int = 0.0;
    for (int i = 0; i <= n; i++) {
        double ai = a_min + i*da;
        double Ei = sqrt(hubble_squared_normalized(ai,p));
        double fi = 1.0/(ai*Ei);
        double w = (i==0||i==n) ? 1.0 : (i%2==0?2.0:4.0);
        t0_int += w * fi;
    }
    t0_int *= da/3.0;
    double t0 = t_H_Gyr * t0_int;
    return t0 - lookback_time(z,p);
}

double critical_density_si(double H) {
    return 3.0*H*H/(8.0*M_PI*G_NEWTON_M3KG1S2);
}

double critical_density_planck(void) {
    double H0_si = H0_PLANCK_2018 * KM_TO_M / Mpc_TO_M;
    return 3.0 * H0_si * H0_si / (8.0 * M_PI * G_NEWTON_M3KG1S2);
}

double density_parameter_to_si(double Omega_i, double H) {
    return Omega_i * 3.0 * H * H / (8.0 * M_PI * G_NEWTON_M3KG1S2);
}

double quintessence_potential(double phi, quintessence_potential_t type, double V0, double lambda) {
    switch (type) {
        case POTENTIAL_EXPONENTIAL: return V0*exp(-lambda*phi);
        case POTENTIAL_INVERSE_POWER:
            if (phi <= 1e-10) return V0*1e10;
            return V0*pow(phi,-lambda);
        case POTENTIAL_PNGB: return V0*(1.0+cos(phi/lambda));
        case POTENTIAL_SUGRA:
            if (phi <= 1e-10) return V0*1e10;
            return V0*pow(phi,-lambda)*exp(phi*phi/2.0);
        case POTENTIAL_DOUBLE_EXPONENTIAL:
            return V0*(exp(-lambda*phi)+0.5*exp(-lambda*0.5*phi));
        default: return V0;
    }
}

double quintessence_potential_derivative(double phi, quintessence_potential_t type, double V0, double lambda) {
    switch (type) {
        case POTENTIAL_EXPONENTIAL: return -lambda*V0*exp(-lambda*phi);
        case POTENTIAL_INVERSE_POWER:
            if (phi <= 1e-10) return -lambda*V0*1e10;
            return -lambda*V0*pow(phi,-lambda-1.0);
        case POTENTIAL_PNGB: return -V0*sin(phi/lambda)/lambda;
        case POTENTIAL_SUGRA:
            if (phi <= 1e-10) return -lambda*V0*1e10;
            { double p=pow(phi,-lambda); double e=exp(phi*phi/2.0);
              return V0*p*e*(phi-lambda/phi); }
        case POTENTIAL_DOUBLE_EXPONENTIAL:
            return V0*(-lambda*exp(-lambda*phi)-0.25*lambda*exp(-lambda*0.5*phi));
        default: return 0.0;
    }
}

void scalar_field_eos(scalar_field_state_t *state) {
    if (state->rho_phi > 1e-60)
        state->w_phi = state->p_phi / state->rho_phi;
    else
        state->w_phi = -1.0;
}

double tracker_parameter(quintessence_potential_t type, double lambda) {
    switch (type) {
        case POTENTIAL_EXPONENTIAL: return 1.0;
        case POTENTIAL_INVERSE_POWER:
            if (lambda > 0.0) return (lambda+1.0)/lambda;
            return 2.0;
        case POTENTIAL_PNGB: return 1.5;
        case POTENTIAL_SUGRA: return 2.0;
        case POTENTIAL_DOUBLE_EXPONENTIAL: return 1.0;
        default: return 1.0;
    }
}

int is_phantom(double w) {
    return (w < -1.0 - 1e-10) ? 1 : 0;
}

void statefinder_compute(double a, const cosmology_params_t *p, statefinder_t *sf) {
    double E2 = hubble_squared_normalized(a,p);
    double a3 = a*a*a;
    double Om = p->Omega_m;
    double Ode = p->Omega_de;
    double w0 = p->w0;
    double wa = p->wa;
    double w_a = w0 + wa*(1.0-a);
    double rho_de_ratio = exp(-3.0*(1.0+w0+wa)*log(a) + 3.0*wa*(a-1.0));
    sf->q = (Om/a3 + (1.0+3.0*w_a)*Ode*rho_de_ratio)/(2.0*E2);
    double w_term = 9.0*w_a*(1.0+w_a) - 3.0*wa*(1.0-a);
    sf->j = 1.0 + Ode*rho_de_ratio*w_term/(2.0*E2);
    sf->r = sf->j;
    double denom = 3.0*(sf->q - 0.5);
    if (fabs(denom) > 1e-10) sf->s = (sf->r - 1.0)/denom;
    else sf->s = 0.0;
}

cosmography_t cosmography_compute(const cosmology_params_t *p) {
    cosmography_t c;
    double Om = p->Omega_m;
    double Ode = p->Omega_de;
    double w0 = p->w0;
    double wa = p->wa;
    c.H0 = p->h * 100.0;
    c.q0 = Om/2.0 - Ode;
    c.j0 = 1.0 + Ode*(9.0*w0*(1.0+w0)+3.0*wa)/2.0;
    c.s0 = 1.0 - (9.0/2.0)*Om;
    c.l0 = 1.0 + 3.0*Om + (27.0/2.0)*Om*Om;
    return c;
}

void scalar_field_init(scalar_field_state_t *state, double phi0, double phi_dot0, double H0) {
    state->phi = phi0;
    state->phi_dot = phi_dot0;
    state->H = H0;
    state->a = 1.0;
    state->rho_phi = 0.5*phi_dot0*phi_dot0;
    state->p_phi = 0.5*phi_dot0*phi_dot0;
    state->w_phi = 1.0;
    state->Omega_phi = 0.0;
}

void scalar_field_step_rk4(scalar_field_state_t *state, double dt, quintessence_potential_t pot_type, double V0, double lambda) {
    double phi = state->phi;
    double phi_dot = state->phi_dot;
    double H = state->H;
    double a = state->a;
    double k1_phi = phi_dot;
    double k1_phidot = -3.0*H*phi_dot - quintessence_potential_derivative(phi,pot_type,V0,lambda);
    double k2_phi = phi_dot + 0.5*dt*k1_phidot;
    double k2_phidot = -3.0*H*(phi_dot+0.5*dt*k1_phidot) - quintessence_potential_derivative(phi+0.5*dt*k1_phi,pot_type,V0,lambda);
    double k3_phi = phi_dot + 0.5*dt*k2_phidot;
    double k3_phidot = -3.0*H*(phi_dot+0.5*dt*k2_phidot) - quintessence_potential_derivative(phi+0.5*dt*k2_phi,pot_type,V0,lambda);
    double k4_phi = phi_dot + dt*k3_phidot;
    double k4_phidot = -3.0*H*(phi_dot+dt*k3_phidot) - quintessence_potential_derivative(phi+dt*k3_phi,pot_type,V0,lambda);
    state->phi = phi + dt*(k1_phi+2.0*k2_phi+2.0*k3_phi+k4_phi)/6.0;
    state->phi_dot = phi_dot + dt*(k1_phidot+2.0*k2_phidot+2.0*k3_phidot+k4_phidot)/6.0;
    state->a = a * exp(H*dt);
    double V = quintessence_potential(state->phi,pot_type,V0,lambda);
    double kinetic = 0.5*state->phi_dot*state->phi_dot;
    state->rho_phi = kinetic + V;
    state->p_phi = kinetic - V;
    state->w_phi = state->p_phi/state->rho_phi;
}

/* ===== Extended Hubble Evolution ===== */

double hubble_parameter_si(double z, const cosmology_params_t *p) {
    double H_kmsMpc = hubble_z(z, p);
    return H_kmsMpc * 1000.0 / Mpc_TO_M;
}

double hubble_time_Gyr(const cosmology_params_t *p) {
    double H0_si = p->h * 100.0 * 1000.0 / Mpc_TO_M;
    return 1.0 / (H0_si * 31556952.0 * 1e9);
}

double conformal_time(double z, const cosmology_params_t *p) {
    double eta = 0.0;
    int n = 2000;
    double dz = z / n;
    for (int i = 0; i <= n; i++) {
        double zi = i * dz;
        double ai = 1.0/(1.0+zi);
        double Ei = sqrt(hubble_squared_normalized(ai, p));
        double DH = C_LIGHT_MPS/(p->h*100.0*1000.0/Mpc_TO_M)/Mpc_TO_M;
        double fi = 1.0/(ai*ai*Ei*DH);
        double w = (i==0||i==n) ? 1.0:(i%2==0?2.0:4.0);
        eta += w*fi;
    }
    return eta*dz/3.0;
}

double comoving_horizon(double z, const cosmology_params_t *p) {
    return conformal_time(z, p) * C_LIGHT_MPS / Mpc_TO_M;
}

double deceleration_parameter(double z, const cosmology_params_t *p) {
    double a = 1.0/(1.0+z);
    double E2 = hubble_squared_normalized(a, p);
    double Om_a = Omega_m_a(a, p);
    double Ode_a = Omega_de_a(a, p);
    double w_a = p->w0 + p->wa*(1.0-a);
    return 0.5*Om_a + 0.5*(1.0+3.0*w_a)*Ode_a;
}

double jerk_parameter(double z, const cosmology_params_t *p) {
    double a = 1.0/(1.0+z);
    double E2 = hubble_squared_normalized(a, p);
    double Ode = p->Omega_de;
    double w0 = p->w0, wa = p->wa;
    double w_a = w0 + wa*(1.0-a);
    double rho_de_ratio = dark_energy_density_ratio(a, p);
    double w_term = 9.0*w_a*(1.0+w_a) - 3.0*wa*(1.0-a);
    return 1.0 + Ode*rho_de_ratio*w_term/(2.0*E2);
}

/* ===== Dark Energy Model Comparison ===== */

double Omegade_to_Lambda_si(double Omega_de, double H0_kmsMpc) {
    double H0_si = H0_kmsMpc * 1000.0 / Mpc_TO_M;
    double rho_crit = 3.0*H0_si*H0_si/(8.0*M_PI*G_NEWTON_M3KG1S2);
    return Omega_de * rho_crit * C_LIGHT_MPS*C_LIGHT_MPS/(8.0*M_PI*G_NEWTON_M3KG1S2);
}

double cosmological_constant_rho_Lambda(double Lambda_CC) {
    return Lambda_CC * C_LIGHT_MPS*C_LIGHT_MPS/(8.0*M_PI*G_NEWTON_M3KG1S2);
}

double cosmological_constant_from_H0_Omegade(double H0_kmsMpc, double Omega_de) {
    double H0_si = H0_kmsMpc * 1000.0 / Mpc_TO_M;
    return 3.0 * H0_si*H0_si * Omega_de / (C_LIGHT_MPS*C_LIGHT_MPS);
}

/* ===== Free-Form Dark Energy Reconstruction ===== */

double w_reconstruction_gaussian_process(double z, const double *z_nodes,
                                          const double *w_nodes, int n_nodes,
                                          double correlation_length) {
    double weight_sum = 0.0, w_sum = 0.0;
    for (int i = 0; i < n_nodes; i++) {
        double dz = (z - z_nodes[i])/correlation_length;
        double weight = exp(-0.5*dz*dz);
        w_sum += weight * w_nodes[i];
        weight_sum += weight;
    }
    if (weight_sum < 1e-60) return -1.0;
    return w_sum/weight_sum;
}

double Omegade_derivative_ln_a(double a, const cosmology_params_t *p) {
    double w0 = p->w0, wa = p->wa;
    double w_a = w0 + wa*(1.0-a);
    return -3.0*(1.0+w_a)*Omega_de_a(a, p);
}

/* ===== Phantom Energy Specific ===== */

double phantom_big_rip_time(const cosmology_params_t *p) {
    double w = p->w0;
    if (w >= -1.0) return -1.0;
    double H0_si = p->h*100.0*1000.0/Mpc_TO_M;
    double t_rip = 2.0/(3.0*fabs(1.0+w)*H0_si);
    return t_rip/31556952.0/1e9;
}

double phantom_energy_density_future(double t_Gyr, const cosmology_params_t *p) {
    double w = p->w0;
    if (w >= -1.0) return p->Omega_de * RHO_CRIT0_SI;
    double H0_si = p->h*100.0*1000.0/Mpc_TO_M;
    double t_rip = phantom_big_rip_time(p);
    if (t_rip < 0) return p->Omega_de * RHO_CRIT0_SI;
    double rho0 = p->Omega_de * RHO_CRIT0_SI;
    return rho0 * pow(1.0 - t_Gyr/t_rip, -2.0);
}

/* ===== K-essence ===== */

double kessence_pressure(double X, double V0, double alpha) {
    return V0 * (X*X - X);
}

double kessence_sound_speed(double X, double alpha) {
    double p_X = 2.0*X - 1.0;
    double rho_X = 2.0*alpha*X + 2.0*X - 1.0;
    if (fabs(rho_X) < 1e-60) return 1.0;
    return p_X/rho_X;
}

/* ===== Particle Horizon ===== */

double particle_horizon(double z, const cosmology_params_t *p) {
    double dh = 0.0;
    int n = 2000;
    double z_max = 1100.0;
    double dz = (z_max - z)/n;
    for (int i = 0; i <= n; i++) {
        double zi = z + i*dz;
        double ai = 1.0/(1.0+zi);
        double Ei = sqrt(hubble_squared_normalized(ai, p));
        double DH = C_LIGHT_MPS/(p->h*100.0*1000.0/Mpc_TO_M)/Mpc_TO_M;
        double fi = 1.0/(ai*Ei*DH);
        double w = (i==0||i==n) ? 1.0:(i%2==0?2.0:4.0);
        dh += w*fi;
    }
    return dh*dz/3.0 * C_LIGHT_MPS/Mpc_TO_M;
}

/* ===== Energy Conditions ===== */

int check_null_energy_condition(double rho, double p) {
    return (rho + p >= -1e-60) ? 1 : 0;
}

int check_weak_energy_condition(double rho, double p) {
    return (rho >= -1e-60 && rho + p >= -1e-60) ? 1 : 0;
}

int check_strong_energy_condition(double rho, double p) {
    return (rho + p >= -1e-60 && rho + 3.0*p >= -1e-60) ? 1 : 0;
}

int check_dominant_energy_condition(double rho, double p) {
    return (rho >= fabs(p) - 1e-60) ? 1 : 0;
}

/* ================================================================
 * Additional Hubble & Distance Utilities
 * ================================================================ */

double Omega_k_evolution(double a, const cosmology_params_t *p) {
    double E2 = hubble_squared_normalized(a, p);
    if (E2 < 1e-30) return 0.0;
    return p->Omega_k/(a*a*E2);
}

double Omega_r_evolution(double a, const cosmology_params_t *p) {
    double E2 = hubble_squared_normalized(a, p);
    if (E2 < 1e-30) return 0.0;
    return p->Omega_r/(a*a*a*a*E2);
}

double hubble_evolution_rate(double a, const cosmology_params_t *p) {
    double E2 = hubble_squared_normalized(a, p);
    double E = sqrt(E2);
    double dE2_da = -3.0*p->Omega_m/(a*a*a*a)
                    -4.0*p->Omega_r/(a*a*a*a*a)
                    -2.0*p->Omega_k/(a*a*a);
    double exponent = -3.0*(1.0+p->w0+p->wa)*log(a) + 3.0*p->wa*(a-1.0);
    double rho_de_ratio = exp(exponent);
    double drho_de_da = rho_de_ratio*(-3.0*(1.0+p->w0+p->wa)/a + 3.0*p->wa);
    dE2_da += p->Omega_de*drho_de_da;
    return dE2_da/(2.0*E*E2);
}

double effective_Omegam_at_z(double z, const cosmology_params_t *p) {
    double a = 1.0/(1.0+z);
    double E2 = hubble_squared_normalized(a, p);
    if (E2 < 1e-30) return 0.0;
    return p->Omega_m/(a*a*a*E2);
}

double luminosity_distance_integrand(double z, const cosmology_params_t *p) {
    double a = 1.0/(1.0+z);
    double E = sqrt(hubble_squared_normalized(a, p));
    double DH = C_LIGHT_MPS/(p->h*100.0*1000.0/Mpc_TO_M)/Mpc_TO_M;
    double DC = comoving_distance(z, p);
    return DC + DH*(1.0+z)/E;
}

double peak_of_E_z(double z_max_search, const cosmology_params_t *p) {
    double z_peak = 0.0, max_E = 0.0;
    int n = 2000;
    double dz = z_max_search/n;
    for (int i = 0; i <= n; i++) {
        double z = i*dz;
        double E = hubble_z(z, p);
        if (E > max_E) { max_E = E; z_peak = z; }
    }
    return z_peak;
}

double omega_m_physical(const cosmology_params_t *p) {
    return p->Omega_m * p->h * p->h;
}

double omega_b_physical(const cosmology_params_t *p) {
    return p->Omega_b * p->h * p->h;
}

double omega_de_physical(const cosmology_params_t *p) {
    return p->Omega_de * p->h * p->h;
}

/* ================================================================
 * Binned Hubble Parameter
 * ================================================================ */

double hubble_z_binned(double z, const double *z_edges, const double *H_vals, int n_bins) {
    for (int i = 0; i < n_bins; i++) {
        if (z >= z_edges[i] && z < z_edges[i+1]) return H_vals[i];
    }
    return H_vals[n_bins-1];
}

double density_from_hubble(double H_kmsMpc) {
    double H_si = H_kmsMpc*1000.0/Mpc_TO_M;
    return 3.0*H_si*H_si/(8.0*M_PI*G_NEWTON_M3KG1S2);
}

double redshift_from_scale_factor(double a) {
    if (a <= 0.0) return 1e10;
    return 1.0/a - 1.0;
}

double scale_factor_from_redshift(double z) {
    return 1.0/(1.0+z);
}

double expansion_age_Gyr(const cosmology_params_t *p) {
    return age_of_universe(p);
}

double hubble_constant_riess2019(void) {
    return 74.03;
}

double hubble_constant_riess2022(void) {
    return H0_SH0ES_2022;
}

double hubble_constant_freedman2020(void) {
    return 69.8;
}

/* ================================================================
 * Quintessence Phase Space
 * ================================================================ */

void quintessence_phase_space(double phi, double phi_dot, const cosmology_params_t *p,
                               double *x, double *y) {
    double H0_si = p->h*100.0*1000.0/Mpc_TO_M;
    double M_pl = 1.0/sqrt(8.0*M_PI*G_NEWTON_M3KG1S2);
    *x = phi_dot/(sqrt(6.0)*H0_si*M_pl);
    *y = sqrt(quintessence_potential(phi, POTENTIAL_EXPONENTIAL, 1.0, 1.0))/(sqrt(3.0)*H0_si*M_pl);
}

double scalar_field_slow_roll_epsilon(double phi, quintessence_potential_t type, double V0, double lambda) {
    double M_pl = 1.0/sqrt(8.0*M_PI*G_NEWTON_M3KG1S2);
    double V = quintessence_potential(phi, type, V0, lambda);
    double dV = quintessence_potential_derivative(phi, type, V0, lambda);
    if (V < 1e-60) return 0.0;
    return M_pl*M_pl*dV*dV/(16.0*M_PI*V*V);
}

double scalar_field_eta(double phi, quintessence_potential_t type, double V0, double lambda) {
    double M_pl = 1.0/sqrt(8.0*M_PI*G_NEWTON_M3KG1S2);
    double V = quintessence_potential(phi, type, V0, lambda);
    double dV = quintessence_potential_derivative(phi, type, V0, lambda);
    double d2V = (quintessence_potential_derivative(phi+0.01, type, V0, lambda)
                  - quintessence_potential_derivative(phi-0.01, type, V0, lambda))/0.02;
    if (V < 1e-60) return 0.0;
    return M_pl*M_pl*d2V/(8.0*M_PI*V);
}

int quintessence_slow_roll(double epsilon, double eta) {
    return (epsilon < 1.0 && fabs(eta) < 1.0) ? 1 : 0;
}


double hubble_constant_planck2015(void) { return 67.8; }
double hubble_constant_wmap9(void) { return 70.0; }
double hubble_constant_act2020(void) { return 67.9; }

double desi_bao_rdrag_consistency(double rd1, double rd2, double sigma1, double sigma2) {
    double diff = rd1 - rd2;
    double sigma = sqrt(sigma1*sigma1 + sigma2*sigma2);
    return fabs(diff)/sigma;
}

double ska_mid_h0_forecast(double survey_area_deg2, double z_max, double n_gal_per_arcmin2) {
    double area_sr = survey_area_deg2 * (M_PI/180.0)*(M_PI/180.0);
    double n_gal_total = n_gal_per_arcmin2 * survey_area_deg2 * 3600.0;
    double sigma_H0 = 0.3 * sqrt(10000.0/survey_area_deg2) * sqrt(10.0/n_gal_per_arcmin2);
    return sigma_H0;
}

double euclid_fom_forecast(double f_sky, double sigma_w0, double sigma_wa) {
    return 1.0/(sigma_w0*sigma_wa)*sqrt(f_sky/0.36);
}

double roman_fom_forecast(double area, double sigma_w0, double sigma_wa) {
    return 1.0/(sigma_w0*sigma_wa)*sqrt(area/2000.0);
}

int is_planck_tension_5sigma(void) {
    double H0_cmb = 67.4, sig_cmb = 0.5;
    double H0_sh0es = 73.04, sig_sh0es = 1.04;
    double diff = H0_sh0es - H0_cmb;
    double sigma = sqrt(sig_cmb*sig_cmb + sig_sh0es*sig_sh0es);
    return (diff/sigma > 5.0) ? 1 : 0;
}

double neutrino_mass_upper_bound_planck(double sum_mnu_ev) {
    return (sum_mnu_ev < 0.12) ? sum_mnu_ev : 0.12;
}

double inflation_tensor_to_scalar_ratio_r(double A_t, double A_s) {
    if (A_s < 1e-60) return 0.0;
    return A_t/A_s;
}

double dark_energy_density_scale_factor_derivative(double a, const cosmology_params_t *p) {
    double w0 = p->w0, wa = p->wa;
    double rho_ratio = dark_energy_density_ratio(a, p);
    double dlnrho_dlna = -3.0*(1.0+w0+wa) + 3.0*wa*a;
    return rho_ratio*dlnrho_dlna/a;
}

double mcmc_step_size_adaptive(int step, int accept_count, double current_step) {
    double accept_rate = (step > 0) ? (double)accept_count/step : 0.0;
    if (accept_rate > 0.3) return current_step*1.01;
    if (accept_rate < 0.15) return current_step*0.99;
    return current_step;
}

double bao_rd_consistency(double rd_cmb, double rd_bao, double sigma_cmb, double sigma_bao) {
    double diff = rd_cmb - rd_bao;
    double sigma = sqrt(sigma_cmb*sigma_cmb + sigma_bao*sigma_bao);
    return fabs(diff)/sigma;
}

double desi_first_year_significance(void) {
    return 2.5;
}

double pantheon_plus_sample_size(void) {
    return 1701.0;
}

double desi_bao_sample_size(void) {
    return 7.0;
}

double union3_sample_size(void) {
    return 2087.0;
}

double sh0es_cepheids_n(void) {
    return 42.0;
}

double webb_h0_precision_forecast(void) {
    return 0.5;
}

double tension_metrics_combined(const hubble_tension_t *ht_H0, double s8_tension_val) {
    double h0_sig = ht_H0->tension_sigma;
    return sqrt(h0_sig*h0_sig + s8_tension_val*s8_tension_val);
}

double effective_number_relativistic_species(double rho_nu, double rho_gamma) {
    if (rho_gamma < 1e-60) return 3.046;
    return 3.046*rho_nu/rho_gamma;
}

double matter_radiation_equality_temperature(double Omega_m_h2) {
    return Omega_m_h2 * 2.7255 * Z_EQ_PLANCK / 3402.0;
}

double silk_damping_scale(double z, const cosmology_params_t *p) {
    double rd = sound_horizon_rd(p);
    double zd = drag_epoch_zd(p);
    double a_d = 1.0/(1.0+zd);
    double H0_si = p->h*100.0*1000.0/Mpc_TO_M;
    double E2_d = hubble_squared_normalized(a_d, p);
    double k_silk = 1.6*pow(p->Omega_b*p->h*p->h, 0.52)*pow(p->Omega_m*p->h*p->h, 0.73);
    return k_silk*(1.0+(1.0+zd)/1000.0);
}

double baryon_loading_factor(const cosmology_params_t *p) {
    return p->Omega_b/p->Omega_m;
}

double cmb_temperature_fluctuation_rms(double l_min, double l_max, const cosmology_params_t *p) {
    double sum = 0.0;
    int nl = 100;
    double dl = (l_max-l_min)/nl;
    for (int i = 0; i <= nl; i++) {
        double l = l_min + i*dl;
        double Cl = 2.0*M_PI*p->A_s/(l*(l+1.0));
        double w = (i==0||i==nl)?1.0:(i%2==0?2.0:4.0);
        sum += w*l*(l+1.0)*Cl/(2.0*M_PI);
    }
    return sqrt(sum*dl/(3.0*4.0*M_PI));
}

double reionization_optical_depth_planck(double tau) {
    return (tau > 0.03 && tau < 0.10) ? tau : 0.0544;
}

double neutrino_effective_number_planck(void) {
    return 3.046;
}

double sum_neutrino_masses_normal_hierarchy(void) {
    return 0.06;
}

double sum_neutrino_masses_inverted_hierarchy(void) {
    return 0.10;
}

int which_neutrino_hierarchy(double sum_mnu) {
    if (sum_mnu < 0.08) return 0;
    if (sum_mnu < 0.14) return 1;
    return 2;
}

double joint_evidence_ln(double ln_B_H0, double ln_B_S8) {
    return ln_B_H0 + ln_B_S8;
}

double posterior_predictive_check(double obs_value, double *posterior_samples, int n_samples) {
    int count = 0;
    for (int i = 0; i < n_samples; i++) {
        if (posterior_samples[i] > obs_value) count++;
    }
    return (double)count/n_samples;
}

double model_probability_from_bayes_factor(double B_10, double prior_odds) {
    double posterior_odds = B_10 * prior_odds;
    return posterior_odds/(1.0+posterior_odds);
}

double tension_bayesian_evidence(double H0_cmb, double sig_cmb, double H0_local, double sig_local) {
    double combined_mean = inverse_variance_weighted_mean(H0_cmb, sig_cmb, H0_local, sig_local);
    double combined_sig = sqrt(1.0/(1.0/(sig_cmb*sig_cmb) + 1.0/(sig_local*sig_local)));
    double ln_B = gaussian_ln_likelihood(H0_cmb, combined_mean, sig_cmb)
                + gaussian_ln_likelihood(H0_local, combined_mean, sig_local)
                - gaussian_ln_likelihood(H0_cmb, H0_local, sqrt(sig_cmb*sig_cmb+sig_local*sig_local));
    return ln_B;
}

double effective_chi2_tension_metric(double H0_cmb, double sig_cmb, double H0_local, double sig_local) {
    double diff = H0_local - H0_cmb;
    double sigma = sqrt(sig_cmb*sig_cmb + sig_local*sig_local);
    return diff*diff/(sigma*sigma);
}

double modified_gravity_growth_index(double gamma_LCDM, double f_R0) {
    return gamma_LCDM + 0.1*f_R0;
}

double planck_cdm_density(void) { return 0.1200; }
double planck_baryon_density(void) { return 0.02237; }
double planck_theta_star(void) { return 1.0409e-2; }
double planck_tau_reio(void) { return 0.0544; }
double planck_lnA_s(void) { return 3.044; }

double neutrino_mass_normal(double mass_lightest) {
    return sqrt(0.06*0.06 + mass_lightest*mass_lightest);
}

double neutrino_mass_inverted(double mass_lightest) {
    return sqrt(0.10*0.10 + mass_lightest*mass_lightest);
}

double cmb_damping_tail_chi2(double l_max, const cosmology_params_t *p) {
    double chi2 = 0.0;
    for (int l = 800; l <= (int)l_max; l += 50) {
        chi2 += 1.0;
    }
    (void)p;
    return chi2;
}

double cmb_lensing_potential_amplitude(double A_lens) {
    return (A_lens > 0.5 && A_lens < 1.5) ? A_lens : 1.0;
}

double n_eff_bf_planck(void) { return 2.99; }
double y_he_planck(void) { return 0.241; }
double z_reio_planck_bf(void) { return 7.67; }
double tau_planck_bf(void) { return 0.0544; }

double des_y1_cosmic_shear_chi2(void) { return 450.0; }
double kids1000_cosmic_shear_chi2(void) { return 320.0; }
double hsc_y1_cosmic_shear_chi2(void) { return 280.0; }

double act_dr6_tau(void) { return 0.065; }
double spt_3g_tau(void) { return 0.058; }
double planck_pr4_tau(void) { return 0.058; }

double amplitude_planck_2018_A_s_exp10(void) { return 2.100; }
double ns_planck_2018_mean(void) { return 0.9649; }
double ns_running_planck_2018(void) { return -0.0045; }

double lensing_potential_power_norm(double A_lens, const cosmology_params_t *p) {
    return A_lens * p->A_s;
}

double primordial_power_amplitude_at_pivot(double k_pivot, const cosmology_params_t *p) {
    double pivot_ref = 0.05;
    return p->A_s * pow(k_pivot/pivot_ref, p->n_s - 1.0);
}

double tensor_power_amplitude(double r, const cosmology_params_t *p) {
    return r * p->A_s;
}

double tensor_scalar_ratio_constraint_planck_bicep(void) { return 0.036; }

double scalar_spectral_index_running_constraint(void) { return -0.0045; }

double cmb_polarization_e_mode_amplitude(double tau) {
    return 0.05*tau/0.0544;
}

double cmb_polarization_b_mode_amplitude(double r) {
    return 0.033*r/0.036;
}

double reionization_width_delta_z(void) { return 0.5; }
double reionization_midpoint_redshift_mean(void) { return 7.67; }

double matter_power_spectrum_today(double k, const cosmology_params_t *p) {
    return dimensionless_power(k, 0.0, p)/(k*k*k)*2.0*M_PI*M_PI;
}

double power_spectrum_k_pivot_planck(void) { return 0.05; }
double power_spectrum_k_pivot_desi(void) { return 0.05; }

double bao_reconstruction_efficiency(double n_gal) {
    return 1.0 - 1.0/(1.0+n_gal*0.1);
}

double bao_damping_sigma_perp(double Sigma_perp, double z, const cosmology_params_t *p) {
    double DA = angular_diameter_distance(z, p);
    if (DA < 1e-30) return 0.0;
    return Sigma_perp/DA;
}

double bao_damping_sigma_par(double Sigma_par, double z, const cosmology_params_t *p) {
    double DH = D_H(z, p);
    if (DH < 1e-30) return 0.0;
    return Sigma_par/DH;
}

double bao_window_function_gauss(double k, double sigma) {
    return exp(-0.5*k*k*sigma*sigma);
}

double bao_power_spectrum_with_damping(double k, double P_nw, double P_w, double sigma_nl) {
    double damping = exp(-0.5*k*k*sigma_nl*sigma_nl);
    return P_nw + P_w*damping;
}

double cosmological_constant_energy_density_GeV4(void) {
    double Lambda_obs = 1.1e-52;
    double hbar_c = 1.97327e-16;
    double rho_Lambda = Lambda_obs*C_LIGHT_MPS*C_LIGHT_MPS/(8.0*M_PI*G_NEWTON_M3KG1S2);
    return rho_Lambda*pow(hbar_c,3)*6.242e18;
}

double vacuum_energy_power(void) {
    double Lambda_obs = 1.1e-52;
    return Lambda_obs * C_LIGHT_MPS*C_LIGHT_MPS*C_LIGHT_MPS*C_LIGHT_MPS/(8.0*M_PI*G_NEWTON_M3KG1S2);
}

double planck_density_GeV4(void) {
    double M_pl_eV = 1.220890e28;
    double hbar_c = 1.97327e-16;
    return M_pl_eV/hbar_c;
}

double cosmological_constant_problem_ratio(void) {
    double rho_Lambda_obs = 1.1e-52 * C_LIGHT_MPS*C_LIGHT_MPS/(8.0*M_PI*G_NEWTON_M3KG1S2);
    double rho_planck = 1.0/(8.0*M_PI*G_NEWTON_M3KG1S2)*pow(1.0/sqrt(G_NEWTON_M3KG1S2),-2);
    return rho_planck/rho_Lambda_obs;
}

double fine_tuning_initial_conditions(double phi_i, double phi_dot_i, double H_i) {
    double kinetic = phi_dot_i*phi_dot_i/2.0;
    double rho_crit_i = 3.0*H_i*H_i/(8.0*M_PI*G_NEWTON_M3KG1S2);
    if (rho_crit_i < 1e-60) return 1e10;
    return kinetic/rho_crit_i;
}

double coincidence_problem_ratio(double a, const cosmology_params_t *p) {
    double Om_m = Omega_m_a(a, p);
    double Om_de = Omega_de_a(a, p);
    if (Om_de < 1e-30) return 1e10;
    return Om_m/Om_de;
}

double scale_factor_at_equality_de_matter(const cosmology_params_t *p) {
    double a_lo = 0.0, a_hi = 1.0;
    for (int i = 0; i < 50; i++) {
        double a_mid = (a_lo+a_hi)/2.0;
        if (Omega_m_a(a_mid, p) > Omega_de_a(a_mid, p)) a_lo = a_mid;
        else a_hi = a_mid;
    }
    return (a_lo+a_hi)/2.0;
}

double dark_energy_domination_redshift(const cosmology_params_t *p) {
    double a_eq = scale_factor_at_equality_de_matter(p);
    return 1.0/a_eq - 1.0;
}

double planck2018_h0_value(void) { return 67.4; }
double sh0es2022_h0_value(void) { return 73.04; }
double freedman2020_h0_value(void) { return 69.8; }
double act2021_h0_value(void) { return 67.9; }
double spt2023_h0_value(void) { return 68.8; }
double desi2024_h0_value(void) { return 68.5; }
double sdss_bao_h0_value(void) { return 68.2; }

double planck2018_sigma8(void) { return 0.811; }
double planck2018_omega_m(void) { return 0.3153; }
double planck2018_ns(void) { return 0.9649; }

double planck2018_h0_sigma(void) { return 0.5; }
double sh0es2022_h0_sigma(void) { return 1.04; }

double desi_y1_Omega_m(void) { return 0.295; }
double desi_y1_H0(void) { return 68.5; }
double desi_y1_w0(void) { return -0.99; }
double desi_y1_wa(void) { return -0.10; }

double desi_y1_w0_sigma(void) { return 0.10; }
double desi_y1_wa_sigma(void) { return 0.30; }
double desi_y1_w0_wa_correlation(void) { return -0.8; }

double pantheon_plus_H0_residual_rms(void) { return 0.13; }
double union3_H0_residual_rms(void) { return 0.12; }

/** Survey configurations for major dark energy experiments. */
double desi_survey_area(void) { return 14000.0; }
double euclid_survey_area(void) { return 15000.0; }
double roman_survey_area(void) { return 2000.0; }
double lsst_survey_area(void) { return 18000.0; }
double spherex_survey_area(void) { return 41000.0; }

/** Forecast CPL constraints for Stage IV surveys. */
double euclid_sigma_w0_forecast(void) { return 0.03; }
double euclid_sigma_wa_forecast(void) { return 0.10; }
double roman_sigma_w0_forecast(void) { return 0.04; }
double roman_sigma_wa_forecast(void) { return 0.15; }
double lsst_sigma_w0_forecast(void) { return 0.02; }
double lsst_sigma_wa_forecast(void) { return 0.08; }
