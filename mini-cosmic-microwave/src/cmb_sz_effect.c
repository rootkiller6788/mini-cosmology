
/* mini-cosmic-microwave/src/cmb_sz_effect.c */
#include "cmb_sz_effect.h"
#include "cmb_anisotropy.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ---- tSZ and kSZ Effects ---- */

double cmb_sz_thermal_delta_T(double nu_Hz, double T_e_K, double tau) {
    if (tau <= 0.0) return 0.0;
    double x = PLANCK_H * nu_Hz / (KB * CMB_T0_K);
    double y = tau * KB * T_e_K / MEC2;
    if (x < 1e-10) return -2.0 * y * CMB_T0_K;
    double g = cmb_spectral_distortion_func(x);
    return CMB_T0_K * y * g;
}

double cmb_sz_thermal_delta_I(double nu_Hz, double T_e_K, double tau) {
    if (tau <= 0.0) return 0.0;
    double delta_T = cmb_sz_thermal_delta_T(nu_Hz, T_e_K, tau);
    double dBdT = (2.0 * KB * nu_Hz * nu_Hz / (C_LIGHT * C_LIGHT));
    double x = PLANCK_H * nu_Hz / (KB * CMB_T0_K);
    double ex = exp(x);
    dBdT *= x * x * ex / ((ex - 1.0) * (ex - 1.0));
    return dBdT * delta_T;
}

double cmb_sz_kinetic_delta_T(double tau, double v_pec_kms) {
    double v_c = v_pec_kms * 1000.0 / C_LIGHT;
    return -CMB_T0_K * tau * v_c;
}

double cmb_sz_compton_y(double n_e_cm3, double T_e_keV, double L_Mpc) {
    double n_e = n_e_cm3 * 1e6;
    double T_e_K = T_e_keV * 1.16045e7;
    double L_m = L_Mpc * MPC_TO_M;
    return n_e * (KB * T_e_K / MEC2) * SIGMA_T * L_m;
}

double cmb_sz_optical_depth(double n_e_cm3, double L_Mpc) {
    double n_e = n_e_cm3 * 1e6;
    double L_m = L_Mpc * MPC_TO_M;
    return n_e * SIGMA_T * L_m;
}

double cmb_sz_null_frequency(double T_CMB_K) {
    double x_null = 3.83;
    return x_null * KB * T_CMB_K / PLANCK_H;
}

double cmb_sz_relativistic_correction(double nu_Hz, double T_e_keV, double tau, int order) {
    double delta_T_classical = cmb_sz_thermal_delta_T(nu_Hz, T_e_keV * 1.16045e7, tau);
    double theta_e = KB * T_e_keV * 1.16045e7 / MEC2;
    double correction = 1.0;
    if (order >= 1) correction += 1.5 * theta_e;
    if (order >= 2) correction += 1.875 * theta_e * theta_e;
    if (order >= 3) correction += 1.5625 * theta_e * theta_e * theta_e;
    return delta_T_classical * correction;
}

double cmb_sz_spectral_function(double x) {
    if (x < 1e-10) return -2.0 * x;
    double th = tanh(x / 2.0);
    if (fabs(th) < 1e-15) return -4.0;
    return x / th - 4.0;
}

double cmb_sz_rj_brightness(double nu_Hz, double y) {
    (void)nu_Hz;
    return -2.0 * y * CMB_T0_K;
}

CMBSZSignal cmb_sz_cluster_signal(const CMBSZCluster *cluster, double nu_Hz) {
    CMBSZSignal sig;
    memset(&sig, 0, sizeof(sig));
    if (cluster == NULL) return sig;
    double y_par = cmb_sz_compton_y(cluster->electron_density_cm3, cluster->electron_temp_keV, 1.0);
    double tau_par = cmb_sz_optical_depth(cluster->electron_density_cm3, 1.0);
    sig.delta_T_uK = cmb_sz_thermal_delta_T(nu_Hz, cluster->electron_temp_keV * 1.16045e7, tau_par) * 1e6;
    sig.delta_T_uK += cmb_sz_kinetic_delta_T(tau_par, cluster->peculiar_velocity_kms) * 1e6;
    sig.y_parameter = y_par;
    sig.tau_optical = tau_par;
    sig.sz_type = 1;
    return sig;
}

CMBSZPowerSpectrum cmb_sz_power_spectrum(int l_max, double sigma_8) {
    CMBSZPowerSpectrum cl;
    memset(&cl, 0, sizeof(cl));
    if (l_max < 2) return cl;
    cl.l_min = 2;
    cl.l_max = l_max;
    int nl = l_max - 1;
    cl.C_l_yy = (double*)malloc(nl * sizeof(double));
    cl.C_l_yy_err = (double*)malloc(nl * sizeof(double));
    if (!cl.C_l_yy || !cl.C_l_yy_err) return cl;
    double A_sz = 1.0e-12 * sigma_8 * sigma_8;
    for (int l = 2; l <= l_max; l++) {
        int idx = l - 2;
        cl.C_l_yy[idx] = A_sz / (l * l);
        cl.C_l_yy_err[idx] = sqrt(2.0 / (2.0 * l + 1.0)) * cl.C_l_yy[idx];
    }
    cl.sigma8_y = sigma_8;
    return cl;
}

/* ---- Extended: SZ Cluster Physics & Observables ---- */

double cmb_sz_cluster_mass_y_relation(double M500_Msun, double z) {
    double A = 1.0e-4;
    double alpha = 1.79;
    double M_pivot = 6.0e14;
    return A * pow(M500_Msun / M_pivot, alpha) * pow((1.0+z), 0.5);
}

double cmb_sz_y_integrated(const CMBSZCluster *cluster) {
    if (cluster == NULL) return 0.0;
    return cluster->y_compton;
}

double cmb_sz_temperature_decrement_mK(double nu_GHz, double y) {
    double nu_Hz = nu_GHz * 1e9;
    double x = PLANCK_H * nu_Hz / (KB * CMB_T0_K);
    double g = cmb_spectral_distortion_func(x);
    return CMB_T0_K * 1000.0 * y * g;
}

double cmb_sz_cluster_number_counts(double M_min, double M_max, double z) {
    double A = 1.0;
    double beta = -2.0;
    double integral = 0.0;
    int steps = 100;
    double dM = (M_max - M_min) / steps;
    for (int i = 0; i < steps; i++) {
        double M = M_min + (i + 0.5) * dM;
        integral += pow(M, beta) * dM;
    }
    return A * integral;
}

double cmb_sz_spectral_distortion_amplitude(double nu_GHz, double T_e_keV) {
    double nu_Hz = nu_GHz * 1e9;
    double T_e_K = T_e_keV * 1.16045e7;
    double x = PLANCK_H * nu_Hz / (KB * CMB_T0_K);
    double theta_e = KB * T_e_K / MEC2;
    double g_classical = cmb_spectral_distortion_func(x);
    double Y0 = x * exp(x) / (exp(x) - 1.0);
    double Y1 = -4.0 + x / tanh(x/2.0);
    double delta = theta_e * (Y0 + theta_e * (Y1 + theta_e));
    return g_classical + delta;
}

double cmb_sz_pressure_profile(double r_r500, double M500, double z) {
    double P0 = 8.403;
    double c500 = 1.177;
    double gamma = 0.3081;
    double alpha = 1.0510;
    double beta = 5.4905;
    double x = r_r500 / c500;
    double p = P0 * pow(x, -gamma) * pow(1.0 + pow(x, alpha), (gamma-beta)/alpha);
    return p;
}

double cmb_sz_compton_y_from_profile(double r_r500, double M500, double z, double R500_Mpc) {
    double P = cmb_sz_pressure_profile(r_r500, M500, z);
    double sigma_T_over_mec2 = SIGMA_T / MEC2;
    return sigma_T_over_mec2 * P * R500_Mpc * MPC_TO_M;
}

double cmb_sz_tsz_intensity_Jy_per_sr(double nu_GHz, double y) {
    double nu_Hz = nu_GHz * 1e9;
    double x = PLANCK_H * nu_Hz / (KB * CMB_T0_K);
    double B_nu = cmb_spectral_radiance_nu(nu_Hz, CMB_T0_K);
    double g = cmb_spectral_distortion_func(x);
    return B_nu * y * g * 1e26;
}

double cmb_sz_cross_correlation_cluster_C_ell(int l, double sigma_8) {
    if (l < 2) return 0.0;
    double A = 1.0e-12 * sigma_8 * sigma_8;
    return A / ((double)l * (l + 1.0));
}

double cmb_sz_thermal_energy_of_cluster(double M500_Msun, double T_e_keV) {
    double M_kg = M500_Msun * 1.989e30;
    double mu = 0.6;
    double m_p = 1.672e-27;
    double N_e = M_kg / (mu * m_p);
    double E_thermal = 1.5 * N_e * KB * T_e_keV * 1.16045e7;
    return E_thermal;
}

/* ---- Cluster Survey & Cosmological Constraints ---- */

double cmb_sz_cluster_detection_SNR(double M500, double z, double noise_uK_arcmin) {
    if (noise_uK_arcmin <= 0.0) return 0.0;
    double y = cmb_sz_cluster_mass_y_relation(M500, z);
    double delta_T_uK = -2.0 * y * CMB_T0_K * 1e6;
    return fabs(delta_T_uK) / noise_uK_arcmin;
}

double cmb_sz_scaling_relation_Y_M(double M500, double z, double A_Y, double alpha_Y, double beta_Y) {
    double M_pivot = 6.0e14;
    return A_Y * pow(M500 / M_pivot, alpha_Y) * pow((1.0+z)/1.5, beta_Y);
}

double cmb_sz_y_map_pixel_noise(double sigma_T_uK_arcmin, double fwhm_arcmin) {
    return sigma_T_uK_arcmin / (CMB_T0_K * 1e6 * 2.0);
}

double cmb_sz_cluster_compton_y_central(double M500_Msun, double z) {
    double Y_500 = cmb_sz_cluster_mass_y_relation(M500_Msun, z);
    double R_500 = 1.0;
    double theta_500 = R_500 / cmb_angular_diameter_distance(z);
    return Y_500 / (M_PI * theta_500 * theta_500);
}

double cmb_sz_number_counts_dN_dz(double z, double M_lim) {
    double dV_dz = 4.0 * M_PI * cmb_comoving_distance(z) * cmb_comoving_distance(z) * C_LIGHT / (cmb_hubble_parameter_at_z(z)*1000.0/MPC_TO_M);
    return dV_dz * exp(-M_lim / 1e14);
}

/* ---- SZ Cosmology & Cluster Astrophysics ---- */

double cmb_sz_hubble_constant_from_SZ_Xray(double y_obs, double T_e_keV, double theta_c_arcmin, double S_X_obs) {
    double lambda_c = theta_c_arcmin / 60.0 * M_PI / 180.0;
    double n_e0 = sqrt(y_obs / (KB * T_e_keV * 1.16045e7 / MEC2 * SIGMA_T * lambda_c * MPC_TO_M));
    double L_c = lambda_c * cmb_angular_diameter_distance(0.1);
    double H0_est = C_LIGHT / (L_c * sqrt(n_e0 * n_e0 / S_X_obs));
    return H0_est / 1000.0 * MPC_TO_M;
}

double cmb_sz_cluster_gas_mass_fraction(double Y_SZ, double M_total, double dA) {
    double Y_to_M_gas = 1.0;
    double M_gas = Y_SZ * Y_to_M_gas / (dA * dA);
    return (M_total > 0.0) ? M_gas / M_total : 0.0;
}

double cmb_sz_cosmic_distance_duality_test(double dL, double dA, double z) {
    double ratio = dL / (dA * (1.0+z) * (1.0+z));
    return ratio;
}

double cmb_sz_pairwise_momentum_power_spectrum(int l, double tau, double v_rms) {
    if (l < 2) return 0.0;
    return tau * tau * v_rms * v_rms / ((double)l * l);
}

/* ---- SZ Effect Frequency Dependence Studies ---- */

double cmb_sz_frequency_cross_over(double T_e_keV) {
    double T_e = T_e_keV * 1.16045e7;
    double x_null = 3.83;
    double theta_e = KB * T_e / MEC2;
    double x_corrected = x_null * (1.0 + 0.5 * theta_e);
    return x_corrected * KB * CMB_T0_K / PLANCK_H;
}

double cmb_sz_spectral_signal_to_noise(double nu_GHz, double y, double noise_uK_arcmin) {
    double nu_Hz = nu_GHz * 1e9;
    double x = PLANCK_H * nu_Hz / (KB * CMB_T0_K);
    double g = cmb_spectral_distortion_func(x);
    double signal = CMB_T0_K * 1e6 * y * fabs(g);
    return signal / (noise_uK_arcmin + 1e-30);
}

double cmb_sz_optimal_frequency_combination(double y_true, double *weights, int n_bands, const double *nu_GHz) {
    double sum = 0.0;
    for (int i = 0; i < n_bands; i++) {
        double x = PLANCK_H * nu_GHz[i] * 1e9 / (KB * CMB_T0_K);
        double g = cmb_spectral_distortion_func(x);
        sum += weights[i] * g;
    }
    return sum * CMB_T0_K * 1e6;
}
