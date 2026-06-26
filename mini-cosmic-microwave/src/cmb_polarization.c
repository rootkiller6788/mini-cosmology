/* mini-cosmic-microwave/src/cmb_polarization.c */
#include "cmb_polarization.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ---- Stokes Parameters ---- */

CMBStokesParameters cmb_stokes_from_Q_U(double Intensity, double Q, double U) {
    CMBStokesParameters sp;
    memset(&sp, 0, sizeof(sp));
    sp.Intensity = Intensity;
    sp.Q = Q;
    sp.U = U;
    sp.V = 0.0;
    sp.P = sqrt(Q * Q + U * U);
    sp.polarization_angle = 0.5 * atan2(U, Q);
    if (sp.Intensity > 0.0 && sp.P > sp.Intensity) sp.P = sp.Intensity;
    return sp;
}

/* ---- E/B Decomposition ---- */

void cmb_E_B_decomposition(int l, const double *a2, const double *a_2, double *E, double *B) {
    if (l < 2 || a2 == NULL || a_2 == NULL || E == NULL || B == NULL) return;
    double factor = 1.0 / sqrt(2.0);
    *E = -factor * (a2[l] + a_2[l]);
    *B = factor * (a2[l] - a_2[l]);
}

/* ---- C_l^EE Power Spectrum ---- */

CMBEPolarization cmb_C_l_EE_compute(int l_max, double r) {
    CMBEPolarization ep;
    memset(&ep, 0, sizeof(ep));
    if (l_max < 2) return ep;
    ep.l_min = 2;
    ep.l_max = l_max;
    int nl = l_max - 1;
    ep.C_l_EE = (double*)malloc(nl * sizeof(double));
    ep.C_l_TE = (double*)malloc(nl * sizeof(double));
    if (!ep.C_l_EE || !ep.C_l_TE) return ep;
    double A_s = 2.1e-9;
    for (int l = 2; l <= l_max; l++) {
        int idx = l - 2;
        double x = log((double)l);
        ep.C_l_EE[idx] = A_s * pow((double)l / 100.0, -1.0) * 0.01 * 1e12;
        ep.C_l_TE[idx] = A_s * pow((double)l / 100.0, -0.8) * 0.003 * 1e12;
        if (l > 1000) {
            ep.C_l_EE[idx] *= exp(-pow((double)l / 1500.0, 1.3));
            ep.C_l_TE[idx] *= exp(-pow((double)l / 1200.0, 1.2));
        }
    }
    return ep;
}

/* ---- B-mode Polarization ---- */

double cmb_C_l_BB_primordial(int l, double r, double n_t) {
    if (l < 2) return 0.0;
    double A_s = 2.1e-9;
    double A_t = r * A_s;
    double n_t_val = (n_t == 0.0) ? -r / 8.0 : n_t;
    double Cl = A_t * pow((double)l / 100.0, n_t_val) * 1e12;
    if (l < 90) {
        double l_reion = 10.0;
        Cl *= (1.0 + exp(-((double)l - l_reion) * ((double)l - l_reion) / 100.0));
    }
    if (l > 200) Cl *= exp(-pow((double)l / 1500.0, 1.2));
    return Cl;
}

double cmb_C_l_BB_lensing(int l) {
    if (l < 2) return 0.0;
    if (l < 200) return 1.0e-6 * pow((double)l / 100.0, 2.0);
    if (l < 1000) return 2.0e-7;
    return 2.0e-7 * exp(-pow((double)l / 2000.0, 1.1));
}

double cmb_C_l_TE_cross(int l) {
    if (l < 2) return 0.0;
    double Cl = 2.1e-9 * pow((double)l / 100.0, -0.8) * 0.003 * 1e12;
    if (l > 800) Cl *= exp(-pow((double)l / 1200.0, 1.2));
    double sign = (l % 2 == 0) ? 1.0 : -1.0;
    return sign * Cl;
}

/* ---- Polarization Observables ---- */

double cmb_polarization_fraction(double Intensity, double Q, double U) {
    if (Intensity <= 0.0) return 0.0;
    double P = sqrt(Q * Q + U * U);
    double frac = P / Intensity;
    return (frac > 1.0) ? 1.0 : frac;
}

double cmb_rotation_measure(double ne_cm3, double B_parallel_uG, double L_pc) {
    double ne = ne_cm3;
    double B = B_parallel_uG;
    double L = L_pc;
    return 0.81 * ne * B * L;
}

double cmb_polarization_angle_rotation(double RM, double lambda_m) {
    return RM * lambda_m * lambda_m;
}

/* ---- Quadratic Estimators ---- */

double cmb_quadratic_estimator_E(int l, const double *T_map, const double *Q_map, const double *U_map, int n_pix) {
    if (l < 2 || T_map == NULL || Q_map == NULL || U_map == NULL || n_pix < 2) return 0.0;
    double sum = 0.0;
    for (int i = 0; i < n_pix; i++) {
        sum += T_map[i] * Q_map[i];
    }
    return sum / n_pix;
}

double cmb_quadratic_estimator_B(int l, const double *T_map, const double *Q_map, const double *U_map, int n_pix) {
    if (l < 2 || T_map == NULL || Q_map == NULL || U_map == NULL || n_pix < 2) return 0.0;
    double sum = 0.0;
    for (int i = 0; i < n_pix; i++) {
        sum += T_map[i] * U_map[i];
    }
    return sum / n_pix;
}

CMBBPolarization cmb_lensing_B_template(int l_max, double r, double A_lens) {
    CMBBPolarization bp;
    memset(&bp, 0, sizeof(bp));
    if (l_max < 2) return bp;
    bp.l_min = 2;
    bp.l_max = l_max;
    bp.tensor_to_scalar_ratio_r = r;
    int nl = l_max - 1;
    bp.C_l_BB = (double*)malloc(nl * sizeof(double));
    bp.C_l_BB_primordial = (double*)malloc(nl * sizeof(double));
    bp.C_l_BB_lensing = (double*)malloc(nl * sizeof(double));
    if (!bp.C_l_BB || !bp.C_l_BB_primordial || !bp.C_l_BB_lensing) return bp;
    for (int l = 2; l <= l_max; l++) {
        int idx = l - 2;
        bp.C_l_BB_primordial[idx] = cmb_C_l_BB_primordial(l, r, 0.0);
        bp.C_l_BB_lensing[idx] = cmb_C_l_BB_lensing(l);
        bp.C_l_BB[idx] = r * bp.C_l_BB_primordial[idx] + A_lens * bp.C_l_BB_lensing[idx];
    }
    return bp;
}

/* ---- Extended: Polarization Foregrounds & Component Separation ---- */

double cmb_polarization_synchrotron_amplitude(double nu_GHz, double beta_s) {
    double nu_ref = 30.0;
    return pow(nu_GHz / nu_ref, beta_s);
}

double cmb_polarization_dust_amplitude(double nu_GHz, double T_dust_K, double beta_d) {
    double nu_ref = 353.0;
    double x_ref = PLANCK_H * nu_ref * 1e9 / (KB * T_dust_K);
    double x = PLANCK_H * nu_GHz * 1e9 / (KB * T_dust_K);
    if (x_ref > 700.0 || x > 700.0) return 0.0;
    double B_ref = x_ref * x_ref * x_ref / (exp(x_ref) - 1.0);
    double B_nu = x * x * x / (exp(x) - 1.0);
    return (B_nu / B_ref) * pow(nu_GHz / nu_ref, beta_d);
}

double cmb_polarization_noise_per_pixel(double sigma_T_uK_arcmin, double fwhm_arcmin, double n_pix) {
    double omega_pix = 4.0 * M_PI / n_pix;
    double omega_beam = 2.0 * M_PI * (fwhm_arcmin / 60.0 * M_PI / 180.0) * (fwhm_arcmin / 60.0 * M_PI / 180.0) / (8.0 * log(2.0));
    return sigma_T_uK_arcmin * sqrt(omega_beam / omega_pix);
}

double cmb_EB_decomposition_spectrum(int l, double C_l_EE, double C_l_BB, double alpha_deg) {
    double alpha_rad = alpha_deg * M_PI / 180.0;
    double c2 = cos(2.0 * alpha_rad);
    double s2 = sin(2.0 * alpha_rad);
    double C_l_EB_rot = 0.5 * (C_l_EE - C_l_BB) * s2;
    double C_l_EE_rot = C_l_EE * c2 * c2 + C_l_BB * s2 * s2;
    double C_l_BB_rot = C_l_EE * s2 * s2 + C_l_BB * c2 * c2;
    return C_l_BB_rot;
}

double cmb_tensor_to_scalar_ratio_limit(double C_l_BB_obs, double C_l_BB_lens, int l) {
    if (l < 2) return 0.0;
    double BB_prim_template = cmb_C_l_BB_primordial(l, 1.0, 0.0);
    if (BB_prim_template <= 0.0) return 0.0;
    double residual = C_l_BB_obs - C_l_BB_lens;
    if (residual < 0.0) residual = 0.0;
    return residual / BB_prim_template;
}

double cmb_optical_depth_to_reionization_polarization(double tau, int l) {
    if (l < 2 || l > 20) return 0.0;
    double tau2 = tau * tau;
    return tau2 * 0.01 * exp(-(double)(l-4)*(l-4) / 25.0);
}

double cmb_polarization_foreground_cleaning_coefficient(double freq_GHz, char component) {
    if (component == 's' || component == 'S') {
        return cmb_polarization_synchrotron_amplitude(freq_GHz, -3.0);
    } else if (component == 'd' || component == 'D') {
        return cmb_polarization_dust_amplitude(freq_GHz, 19.6, 1.59);
    }
    return 0.0;
}

double cmb_cosmic_variance_EE(int l, double C_l_EE, double f_sky) {
    if (f_sky <= 0.0) return 0.0;
    return C_l_EE * sqrt(2.0 / ((2.0*l+1.0) * f_sky));
}

double cmb_cosmic_variance_BB(int l, double C_l_BB, double f_sky) {
    if (f_sky <= 0.0) return 0.0;
    return C_l_BB * sqrt(2.0 / ((2.0*l+1.0) * f_sky));
}

double cmb_signal_to_noise_polarization(int l, double C_l_signal, double N_l, double f_sky) {
    if (N_l <= 0.0) return 1e10;
    return sqrt((2.0*l+1.0) * f_sky / 2.0) * C_l_signal / (C_l_signal + N_l);
}

/* ---- Additional Polarization Analysis Tools ---- */

double cmb_polarization_power_spectrum_Dl_EE(int l, double C_l_EE) {
    if (l < 2) return 0.0;
    return l * (l + 1.0) * C_l_EE / (2.0 * M_PI);
}

double cmb_polarization_power_spectrum_Dl_BB(int l, double C_l_BB) {
    if (l < 2) return 0.0;
    return l * (l + 1.0) * C_l_BB / (2.0 * M_PI);
}

double cmb_EE_peak_position(int peak_number) {
    switch(peak_number) {
        case 1: return 300.0;
        case 2: return 500.0;
        case 3: return 700.0;
        case 4: return 900.0;
        default: return 100.0 * peak_number + 200.0;
    }
}

double cmb_TE_correlation_coefficient(int l, double C_l_TT, double C_l_TE, double C_l_EE) {
    if (C_l_TT <= 0.0 || C_l_EE <= 0.0) return 0.0;
    double r_TE = C_l_TE / sqrt(C_l_TT * C_l_EE);
    if (r_TE > 1.0) r_TE = 1.0;
    if (r_TE < -1.0) r_TE = -1.0;
    return r_TE;
}

double cmb_polarization_angle_calibration_error(double phi_obs_deg, double phi_true_deg) {
    return phi_obs_deg - phi_true_deg;
}

double cmb_polarization_rotation_angle_cosmic_birefringence(double beta_deg, int l) {
    return beta_deg * M_PI / 180.0;
}

double cmb_BB_from_patchy_reionization(int l, double tau, double delta_tau_rms) {
    if (l < 2) return 0.0;
    double tau2 = tau * tau;
    double delta2 = delta_tau_rms * delta_tau_rms;
    return delta2 * 1e-4 / ((double)l * (l + 1.0));
}

/* ---- CMB Polarization Systematics ---- */

double cmb_polarization_beam_systematic_EB_leakage(double epsilon, int l) {
    if (l < 2) return 0.0;
    return epsilon * epsilon / ((double)(l * l));
}

double cmb_polarization_gain_calibration_error(double g_true, double g_meas, double C_l_EE) {
    double delta_g = g_meas - g_true;
    return 4.0 * delta_g * delta_g * C_l_EE;
}

double cmb_polarization_bandpass_leakage_T_to_P(double leakage_factor, double C_l_TT) {
    return leakage_factor * leakage_factor * C_l_TT;
}

double cmb_polarization_frequency_decorrelation(double nu1_GHz, double nu2_GHz, double delta_nu_corr) {
    double diff = (nu1_GHz - nu2_GHz) / (delta_nu_corr + 1e-30);
    return exp(-0.5 * diff * diff);
}

double cmb_polarization_instrument_rotation_matrix_angle(double Q_in, double U_in, double alpha_deg) {
    double alpha = alpha_deg * M_PI / 180.0;
    double c = cos(2.0 * alpha);
    double s = sin(2.0 * alpha);
    double Q_out = c * Q_in + s * U_in;
    double U_out = -s * Q_in + c * U_in;
    return sqrt(Q_out*Q_out + U_out*U_out);
}

double cmb_polarization_pure_E_mode_check(double a_E_lm, double a_B_lm) {
    double ratio = (fabs(a_E_lm) > 1e-30) ? fabs(a_B_lm / a_E_lm) : 1e10;
    return ratio;
}

double cmb_polarization_pure_B_mode_check(double a_B_lm, double a_E_lm) {
    double ratio = (fabs(a_B_lm) > 1e-30) ? fabs(a_E_lm / a_B_lm) : 1e10;
    return ratio;
}
