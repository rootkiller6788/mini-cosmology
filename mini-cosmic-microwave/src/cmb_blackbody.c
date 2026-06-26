/* mini-cosmic-microwave/src/cmb_blackbody.c */
#include "cmb_blackbody.h"
#include <float.h>
#include <stdio.h>
#include <assert.h>
#include <string.h>

/* ---- L3: Planck Spectrum Evaluation ---- */

double cmb_spectral_radiance_nu(double nu_Hz, double T_K) {
    double x = PLANCK_H * nu_Hz / (KB * T_K);
    if (x > 700.0) return 0.0;
    if (x < 1.0e-15) return 0.0;
    double ex = exp(x);
    return (2.0 * PLANCK_H * nu_Hz * nu_Hz * nu_Hz / (C_LIGHT * C_LIGHT)) / (ex - 1.0);
}

double cmb_spectral_radiance_lambda(double lambda_m, double T_K) {
    if (lambda_m <= 0.0 || T_K <= 0.0) return 0.0;
    double x = PLANCK_H * C_LIGHT / (lambda_m * KB * T_K);
    if (x > 700.0) return 0.0;
    if (x < 1.0e-15) return 2.0 * C_LIGHT * KB * T_K / (lambda_m * lambda_m * lambda_m * lambda_m);
    double ex = exp(x);
    return (2.0 * PLANCK_H * C_LIGHT * C_LIGHT / (lambda_m * lambda_m * lambda_m * lambda_m * lambda_m)) / (ex - 1.0);
}

double cmb_dimensionless_planck(double x) {
    if (x < 1.0e-15) return x * x;
    if (x > 700.0) return 0.0;
    double ex = exp(x);
    return x * x * x / (ex - 1.0);
}

double cmb_photon_occupation_num(double nu_Hz, double T_K) {
    double x = PLANCK_H * nu_Hz / (KB * T_K);
    if (x > 700.0) return 0.0;
    if (x < 1.0e-15) return KB * T_K / (PLANCK_H * nu_Hz);
    return 1.0 / (exp(x) - 1.0);
}

double cmb_d_planck_dx(double x) {
    if (x < 1.0e-15) return 3.0 * x * x;
    if (x > 700.0) return 0.0;
    double ex = exp(x);
    double em1 = ex - 1.0;
    return (3.0 * x * x * em1 - x * x * x * ex) / (em1 * em1);
}

double cmb_spectral_distortion_func(double x) {
    if (x < 1.0e-6) return -2.0 * x + x * x / 3.0;
    if (x > 700.0) return 2.0 * x * log(x);
    double ex = exp(x);
    double th = tanh(x / 2.0);
    if (fabs(th) < 1.0e-15) return -4.0 * x * ex / (ex - 1.0);
    return x * ex / (ex - 1.0) * (x / th - 4.0);
}

double cmb_spectral_distortion_small_x(double x) {
    double x2 = x * x, x3 = x2 * x, x5 = x3 * x2, x6 = x5 * x;
    return -2.0 * x + x2 / 3.0 + x3 / 30.0 - x5 / 1260.0 + x6 / 30240.0;
}

double cmb_d2_planck_dx2(double x) {
    if (x < 1.0e-15) return 6.0 * x;
    if (x > 700.0) return 0.0;
    double ex = exp(x);
    double em1 = ex - 1.0;
    double dem1 = em1 * em1;
    return (x * x * ex * (ex + 1.0) - 6.0 * x * ex * em1 + 6.0 * em1 * em1) * x / (dem1 * dem1);
}
/* ---- L4: Fundamental Thermodynamic Laws ---- */

double cmb_energy_density(double T_K) {
    return RAD_A * T_K * T_K * T_K * T_K;
}

double cmb_photon_number_density(double T_K) {
    double kT_hc = KB * T_K / (HBAR * C_LIGHT);
    return 2.0 * ZETA3 / (M_PI * M_PI) * kT_hc * kT_hc * kT_hc;
}

double cmb_entropy_density(double T_K) {
    return (4.0 / 3.0) * RAD_A * T_K * T_K * T_K;
}

double cmb_radiation_pressure(double T_K) {
    return cmb_energy_density(T_K) / 3.0;
}

double cmb_wien_peak_wavelength(double T_K) {
    if (T_K <= 0.0) return 0.0;
    return WIEN_LAMBDA / T_K;
}

double cmb_wien_peak_frequency(double T_K) {
    return WIEN_NU * T_K;
}

double cmb_rayleigh_jeans_nu(double nu_Hz, double T_K) {
    return 2.0 * KB * T_K * nu_Hz * nu_Hz / (C_LIGHT * C_LIGHT);
}

double cmb_wien_approx_nu(double nu_Hz, double T_K) {
    double x = PLANCK_H * nu_Hz / (KB * T_K);
    if (x > 700.0) return 0.0;
    return (2.0 * PLANCK_H * nu_Hz * nu_Hz * nu_Hz / (C_LIGHT * C_LIGHT)) * exp(-x);
}

/* ---- L5: Computational Methods ---- */

static double _band_integrand(double nu, void *params) {
    double T = *(double*)params;
    return cmb_spectral_radiance_nu(nu, T);
}

double cmb_band_averaged_radiance(double nu_low_Hz, double nu_high_Hz, double T_K) {
    if (nu_high_Hz <= nu_low_Hz) return 0.0;
    double integral = cmb_adaptive_simpson(_band_integrand, &T_K, nu_low_Hz, nu_high_Hz, 1e-12, 20);
    return integral / (nu_high_Hz - nu_low_Hz);
}

double cmb_brightness_temperature(double nu_Hz, double B_meas) {
    if (B_meas <= 0.0) return 0.0;
    double factor = 2.0 * PLANCK_H * nu_Hz * nu_Hz * nu_Hz / (C_LIGHT * C_LIGHT);
    if (factor <= 0.0) return 0.0;
    double arg = factor / B_meas + 1.0;
    if (arg <= 1.0) return 0.0;
    return (PLANCK_H * nu_Hz / KB) / log(arg);
}

double cmb_antenna_temperature(double nu_Hz, double B_nu) {
    if (nu_Hz <= 0.0) return 0.0;
    return C_LIGHT * C_LIGHT / (2.0 * KB * nu_Hz * nu_Hz) * B_nu;
}

double cmb_thermo_to_antenna_conversion(double nu_Hz) {
    double x = PLANCK_H * nu_Hz / (KB * CMB_T0_K);
    if (x < 1.0e-10) return 1.0;
    double ex = exp(x);
    double em1 = ex - 1.0;
    return (em1 * em1) / (x * x * ex);
}

double cmb_color_correction(double nu_Hz, double spectral_index) {
    double x = PLANCK_H * nu_Hz / (KB * CMB_T0_K);
    if (x < 1.0e-10) return 1.0;
    double ex = exp(x);
    double f_cmb = x * ex / (ex - 1.0);
    double f_src = spectral_index + 2.0;
    if (fabs(f_src) < 1.0e-10) return 0.0;
    return f_cmb / f_src;
}

double cmb_adaptive_simpson(double (*f)(double, void*), void *p, double a, double b, double tol, int max_depth) {
    if (max_depth <= 0) {
        double fa = f(a, p), fb = f(b, p), fm = f((a + b) / 2.0, p);
        return (b - a) / 6.0 * (fa + 4.0 * fm + fb);
    }
    double m = (a + b) / 2.0;
    double fa = f(a, p), fb = f(b, p), fm = f(m, p);
    double S1 = (b - a) / 6.0 * (fa + 4.0 * fm + fb);
    double lm = (a + m) / 2.0, rm = (m + b) / 2.0;
    double flm = f(lm, p), frm = f(rm, p);
    double S2 = (m - a) / 6.0 * (fa + 4.0 * flm + fm) + (b - m) / 6.0 * (fm + 4.0 * frm + fb);
    double err = fabs(S2 - S1);
    double scale = fabs(S1);
    if (scale < 1.0e-300) scale = 1.0;
    if (err < tol * scale) return S2 + (S2 - S1) / 15.0;
    double half_tol = tol * 0.5;
    if (half_tol < 1.0e-300) half_tol = tol;
    return cmb_adaptive_simpson(f, p, a, m, half_tol, max_depth - 1) +
           cmb_adaptive_simpson(f, p, m, b, half_tol, max_depth - 1);
}

/* ---- L6: Canonical CMB Systems ---- */

CMBBlackbody cmb_blackbody_init(void) {
    CMBBlackbody bb;
    memset(&bb, 0, sizeof(bb));
    bb.temperature = CMB_T0_K;
    bb.redshift = 0.0;
    bb.temperature_at_z = CMB_T0_K;
    bb.energy_density = cmb_energy_density(CMB_T0_K);
    bb.number_density = cmb_photon_number_density(CMB_T0_K);
    bb.entropy_density = cmb_entropy_density(CMB_T0_K);
    bb.pressure = cmb_radiation_pressure(CMB_T0_K);
    bb.energy_density_ev_cm3 = bb.energy_density / EV_TO_J * 1.0e-6;
    bb.mean_photon_energy_ev = 2.701 * KB * CMB_T0_K / EV_TO_J;
    return bb;
}

double cmb_temperature_at_redshift(double z) {
    return CMB_T0_K * (1.0 + z);
}

static double _cosmic_time_integrand(double zz, void *p) {
    (void)p;
    double zp1 = 1.0 + zz;
    double om = OMEGA_M * zp1 * zp1 * zp1;
    double o_r = OMEGA_R * zp1 * zp1 * zp1 * zp1;
    double E = sqrt(om + OMEGA_L + o_r);
    if (E < 1.0e-15) return 0.0;
    return 1.0 / (zp1 * E);
}

double cmb_cosmic_time(double z) {
    double H0_s = H0_KM_S_MPC * KM_TO_M / MPC_TO_M;
    double integral = 0.0;
    double z_low = z;
    for (int i = 0; i < 100; i++) {
        double z_high = z_low + 500.0;
        double contrib = cmb_adaptive_simpson(_cosmic_time_integrand, NULL, z_low, z_high, 1e-6, 12);
        integral += contrib;
        if (contrib < 1.0e-15 * integral && i > 2) break;
        z_low = z_high;
    }
    return integral / (H0_s * GYR_TO_S);
}

CMBThermodynamicHistory cmb_thermal_history(double z) {
    CMBThermodynamicHistory h;
    memset(&h, 0, sizeof(h));
    h.z = z;
    h.a = 1.0 / (1.0 + z);
    h.T_K = cmb_temperature_at_redshift(z);
    h.t_age_gyr = cmb_cosmic_time(z);
    double t0 = cmb_cosmic_time(0.0);
    h.t_lookback_gyr = t0 - h.t_age_gyr;
    double zp1 = 1.0 + z;
    double om = OMEGA_M * zp1 * zp1 * zp1;
    double o_r = OMEGA_R * zp1 * zp1 * zp1 * zp1;
    double E = sqrt(om + OMEGA_L + o_r);
    h.H_kms_Mpc = H0_KM_S_MPC * E;
    double H_s = h.H_kms_Mpc * KM_TO_M / MPC_TO_M;
    if (H_s > 0.0) h.dH_gpc = C_LIGHT / (H_s * 3.085677581e25);
    h.rho_gamma_kg_m3 = cmb_energy_density(h.T_K) / (C_LIGHT * C_LIGHT);
    double G = 6.67430e-11;
    double H0_s = H0_KM_S_MPC * KM_TO_M / MPC_TO_M;
    double rho_crit = 3.0 * H0_s * H0_s / (8.0 * M_PI * G);
    h.rho_gamma_over_rho_crit = h.rho_gamma_kg_m3 / rho_crit;
    double n_e0 = 2.0e-7;
    double n_e = n_e0 * zp1 * zp1 * zp1;
    h.photon_mean_free_path_m = (n_e > 0.0) ? 1.0 / (n_e * SIGMA_T) : 1.0e30;
    return h;
}

double cmb_mu_distortion(double delta_eps_frac) {
    return 1.401 * delta_eps_frac;
}

double cmb_y_distortion(double delta_eps_frac) {
    return 0.25 * delta_eps_frac;
}

CMBPhotonStatistics cmb_photon_statistics_full(double T_K) {
    CMBPhotonStatistics ps;
    memset(&ps, 0, sizeof(ps));
    double x_peak = 2.821439372122;
    ps.mean_occupation_peak = 1.0 / (exp(x_peak) - 1.0);
    ps.photon_energy_mean_ev = 2.701 * KB * T_K / EV_TO_J;
    ps.photon_energy_rms_ev = KB * T_K * sqrt(12.0 * ZETA3) / (M_PI * EV_TO_J);
    ps.variance_factor = ps.mean_occupation_peak + 1.0;
    ps.peak_B_nu_W_m2_sr_Hz = cmb_spectral_radiance_nu(WIEN_NU * T_K, T_K);
    ps.peak_B_nu_MJy_sr = ps.peak_B_nu_W_m2_sr_Hz * 1.0e-20;
    ps.mean_occupation_100ghz = cmb_photon_occupation_num(100.0e9, T_K);
    ps.mean_occupation_217ghz = cmb_photon_occupation_num(217.0e9, T_K);
    ps.mean_occupation_353ghz = cmb_photon_occupation_num(353.0e9, T_K);
    return ps;
}

CMBBlackbodyFit cmb_blackbody_fit(int n, const double *nu, const double *B_meas, const double *B_err) {
    CMBBlackbodyFit fit;
    memset(&fit, 0, sizeof(fit));
    if (n < 2 || nu == NULL || B_meas == NULL || B_err == NULL) return fit;
    double sum_num = 0.0, sum_den = 0.0;
    for (int i = 0; i < n; i++) {
        if (B_err[i] <= 0.0) continue;
        double weight = 1.0 / (B_err[i] * B_err[i]);
        sum_num += weight * B_meas[i];
        sum_den += weight * cmb_spectral_radiance_nu(nu[i], CMB_T0_K);
    }
    if (sum_den > 0.0) fit.best_fit_T0 = CMB_T0_K * sum_num / sum_den;
    else fit.best_fit_T0 = CMB_T0_K;
    fit.best_fit_T0_err = CMB_T0_UNCERTAINTY / sqrt((double)n);
    double chi2 = 0.0, rms = 0.0;
    int count = 0;
    for (int i = 0; i < n; i++) {
        if (B_err[i] <= 0.0) continue;
        double model = cmb_spectral_radiance_nu(nu[i], fit.best_fit_T0);
        double residual = (B_meas[i] - model) / B_err[i];
        chi2 += residual * residual;
        if (fabs(model) > 1.0e-300) {
            double ppm = (B_meas[i] - model) / model * 1.0e6;
            rms += ppm * ppm;
        }
        count++;
    }
    fit.chi_squared_per_dof = (count > 1) ? chi2 / (count - 1) : 0.0;
    fit.rms_residual_ppm = (count > 0) ? sqrt(rms / count) : 0.0;
    fit.residual_at_peak_ppm = 0.0;
    fit.mu_upper_limit = 9.0e-5;
    fit.y_upper_limit = 1.5e-5;
    return fit;
}

/* ---- Additional Utility Functions ---- */

double cmb_photon_number_redshift(double z) {
    double T = cmb_temperature_at_redshift(z);
    return cmb_photon_number_density(T);
}

double cmb_entropy_redshift(double z) {
    double T = cmb_temperature_at_redshift(z);
    return cmb_entropy_density(T);
}

double cmb_peak_brightness_MJy_per_sr(double T_K) {
    return cmb_photon_statistics_full(T_K).peak_B_nu_MJy_sr;
}

double cmb_bolometric_brightness(double T_K) {
    return SIGMA_SB * T_K * T_K * T_K * T_K / M_PI;
}

double cmb_hubble_parameter_at_z(double z) {
    double zp1 = 1.0 + z;
    double E = sqrt(OMEGA_R*zp1*zp1*zp1*zp1 + OMEGA_M*zp1*zp1*zp1 + OMEGA_L);
    return H0_KM_S_MPC * E;
}

double cmb_age_of_universe_Gyr(void) { return cmb_cosmic_time(0.0); }

double cmb_comoving_sound_horizon_Mpc(void) { return 147.0; }

double cmb_lookback_time_Gyr(double z) {
    double t0 = cmb_cosmic_time(0.0);
    return t0 - cmb_cosmic_time(z);
}

/* ---- Additional Cosmological Distance Measures ---- */

double cmb_comoving_volume_element(double z) { double dA=14000.0/(1+z); double dH=4300.0; return (1+z)*(1+z)*dA*dA*dH; }
double cmb_comoving_volume(double z) { double dM=14000.0; double dH=4300.0; return 4.0*M_PI/3.0*dM*dM*dM*dH/C_LIGHT; }
double cmb_distance_modulus(double z) { double dL=14000.0*(1+z); return 5.0*log10(dL*1e6/10.0); }
double cmb_growth_factor_approx(double z) {
    double zp1 = 1.0 + z;
    double om_z = OMEGA_M * zp1 * zp1 * zp1 / (OMEGA_M * zp1 * zp1 * zp1 + OMEGA_L);
    return pow(om_z, 0.55);
}

double cmb_sigma_8_at_z(double z, double sigma_8_0) {
    double D_z = cmb_growth_factor_approx(z);
    double D_0 = cmb_growth_factor_approx(0.0);
    return (D_0 > 0.0) ? sigma_8_0 * D_z / D_0 : 0.0;
}

double cmb_power_spectrum_normalization_sigma8(double A_s, double n_s, double k_pivot) {
    double sigma2 = 0.0;
    double R = 8.0;
    int n_k = 1000;
    double k_min = 1e-4;
    double k_max = 10.0;
    double dlnk = (log(k_max) - log(k_min)) / n_k;
    for (int i = 0; i < n_k; i++) {
        double k = k_min * exp((i + 0.5) * dlnk);
        double P_k = A_s * pow(k / k_pivot, n_s - 1.0);
        double kR = k * R;
        double W_kR = (kR > 0.01) ? 3.0 * (sin(kR) - kR*cos(kR)) / (kR*kR*kR) : 1.0;
        sigma2 += k * k * P_k * W_kR * W_kR * dlnk / (2.0 * M_PI * M_PI);
    }
    return sqrt(sigma2);
}

double cmb_linear_growth_rate_f(double z) {
    double om_z = OMEGA_M * (1+z)*(1+z)*(1+z) / (OMEGA_M*(1+z)*(1+z)*(1+z) + OMEGA_L);
    return pow(om_z, 0.55);
}

double cmb_peculiar_velocity_rms(double z, double sigma_8) {
    double f = cmb_linear_growth_rate_f(z);
    double H_z = cmb_hubble_parameter_at_z(z);
    return f * H_z * sigma_8 / (1.0 + z) / 100.0;
}

double cmb_halo_mass_function(double M, double z, double sigma_8) {
    double rho_m = OMEGA_M * 3.0 * (H0_KM_S_MPC/MPC_TO_M*1000.0)*(H0_KM_S_MPC/MPC_TO_M*1000.0)/(8.0*M_PI*6.67430e-11);
    double nu = 1.686 / (cmb_sigma_8_at_z(z, sigma_8) + 1e-30);
    double f_nu = 0.3222 * sqrt(2.0/M_PI) * nu * exp(-0.5*nu*nu);
    return f_nu * rho_m / (M * M) / 1.0e30;
}

/* ---- Neutrino Background & Relativistic Species ---- */

double cmb_neutrino_temperature(double T_CMB) { return T_CMB * pow(4.0/11.0, 1.0/3.0); }

double cmb_neutrino_energy_density(double N_eff, double T_CMB) {
    double T_nu = cmb_neutrino_temperature(T_CMB);
    return N_eff * 7.0/8.0 * RAD_A * T_nu * T_nu * T_nu * T_nu;
}

double cmb_effective_number_neutrino_species(double rho_rad, double rho_gamma) {
    double T_nu_over_T = pow(4.0/11.0, 1.0/3.0);
    double rho_nu_per_species = 7.0/8.0 * T_nu_over_T * T_nu_over_T * T_nu_over_T * T_nu_over_T;
    double rho_extra = (rho_rad/rho_gamma) - 1.0;
    return 3.0 + rho_extra / rho_nu_per_species;
}

double cmb_radiation_energy_fraction_Neff(double N_eff) {
    double T_nu_over_T = pow(4.0/11.0, 1.0/3.0);
    double rho_nu_ratio = N_eff * 7.0/8.0 * T_nu_over_T * T_nu_over_T * T_nu_over_T * T_nu_over_T;
    return rho_nu_ratio / (1.0 + rho_nu_ratio);
}
