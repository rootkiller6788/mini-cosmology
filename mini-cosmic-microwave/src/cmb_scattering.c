
/* mini-cosmic-microwave/src/cmb_scattering.c */
#include "cmb_scattering.h"
#include "cmb_recombination.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

double cmb_thomson_cross_section(void) { return SIGMA_T; }

double cmb_thomson_differential(double cos_theta) {
    double cos2 = cos_theta * cos_theta;
    return 3.0 * SIGMA_T / (16.0 * M_PI) * (1.0 + cos2);
}

double cmb_thomson_polarization(double cos_theta) {
    double cos2 = cos_theta * cos_theta;
    double sin2 = 1.0 - cos2;
    if (sin2 < 0.0) sin2 = 0.0;
    return sin2 / (1.0 + cos2 + 1e-30);
}

double cmb_compton_wavelength_shift(double nu_Hz, double theta) {
    double factor = PLANCK_H * nu_Hz / MEC2;
    return factor * (1.0 - cos(theta));
}

double cmb_compton_y_parameter(double n_e, double T_e, double L) {
    double kT_over_mc2 = KB * T_e / MEC2;
    return n_e * SIGMA_T * L * kT_over_mc2;
}

double cmb_optical_depth(double n_e, double L) {
    return n_e * SIGMA_T * L;
}

CMBMeanFreePath cmb_photon_mean_free_path(double z, double X_e) {
    CMBMeanFreePath mfp;
    memset(&mfp, 0, sizeof(mfp));
    mfp.redshift = z;
    mfp.X_e = X_e;
    double n_H = CMB_N0_CM3 * 1e6 * 0.76 * (1.0 + z) * (1.0 + z) * (1.0 + z);
    double n_e = n_H * X_e;
    if (n_e > 0.0) {
        mfp.lambda_mfp_Mpc = 1.0 / (n_e * SIGMA_T * MPC_TO_M);
        mfp.lambda_mfp_comoving_Mpc = mfp.lambda_mfp_Mpc * (1.0 + z);
        mfp.optical_depth_per_Mpc = 1.0 / mfp.lambda_mfp_Mpc;
    } else {
        mfp.lambda_mfp_Mpc = 1e10;
        mfp.lambda_mfp_comoving_Mpc = 1e10;
        mfp.optical_depth_per_Mpc = 0.0;
    }
    return mfp;
}

double cmb_rayleigh_cross_section(double lambda_m) {
    double lambda_ly_alpha_m = 121.567e-9;
    double ratio = lambda_ly_alpha_m / (lambda_m + 1e-30);
    double ratio4 = ratio * ratio * ratio * ratio;
    return SIGMA_T * ratio4;
}

double cmb_scattering_kernel_CMB(double nu_Hz, double T_e_K, double tau) {
    double x = PLANCK_H * nu_Hz / (KB * CMB_T0_K);
    double y = tau * KB * T_e_K / MEC2;
    double g = cmb_spectral_distortion_func(x);
    return y * g;
}

double cmb_sz_kompaneets(double nu_Hz, double y) {
    double x = PLANCK_H * nu_Hz / (KB * CMB_T0_K);
    double g = cmb_spectral_distortion_func(x);
    return y * g;
}

/* ---- Additional Scattering Functions ---- */

double cmb_scattering_polarization_fraction_Thomson(void) {
    double integral_num = 0.0;
    double integral_den = 0.0;
    int n_steps = 1000;
    for (int i = 0; i < n_steps; i++) {
        double cos_theta = -1.0 + 2.0 * (i + 0.5) / n_steps;
        double dsig = cmb_thomson_differential(cos_theta);
        double pol = cmb_thomson_polarization(cos_theta);
        integral_num += dsig * pol;
        integral_den += dsig;
    }
    return (integral_den > 0.0) ? integral_num / integral_den : 0.0;
}

double cmb_compton_energy_loss_rate(double n_e, double T_e, double T_CMB) {
    double kT_e = KB * T_e;
    double kT_CMB = KB * T_CMB;
    double energy_exchange = 4.0 * SIGMA_T * C_LIGHT * n_e * (kT_e - kT_CMB) / MEC2;
    return energy_exchange;
}

double cmb_free_free_optical_depth(double nu_Hz, double EM_cm6_pc, double T_e_K) {
    double EM = EM_cm6_pc * 1e6;
    double nu9 = nu_Hz / 1e9;
    double T4 = T_e_K / 1e4;
    if (T4 <= 0.0 || nu9 <= 0.0) return 0.0;
    double g_ff = log(4.955e-2 / nu9 + 1.5 * log(T4));
    double tau_ff = 0.08235 * EM * pow(T4, -1.35) * pow(nu9, -2.1) * g_ff;
    return tau_ff;
}

double cmb_thomson_scattering_anisotropy(double cos_theta_in, double phi_in, double cos_theta_out, double phi_out) {
    double cos_alpha = cos_theta_in * cos_theta_out + sqrt(1-cos_theta_in*cos_theta_in)*sqrt(1-cos_theta_out*cos_theta_out)*cos(phi_in-phi_out);
    double cos2 = cos_alpha * cos_alpha;
    return 3.0 * SIGMA_T / (16.0 * M_PI) * (1.0 + cos2);
}

/* ---- Extended: Polarized Radiative Transfer ---- */

double cmb_scattering_source_function_isotropic(double J_nu) { return J_nu; }

double cmb_scattering_albedo(double kappa_abs, double kappa_sca) {
    double total = kappa_abs + kappa_sca;
    if (total <= 0.0) return 1.0;
    return kappa_sca / total;
}

double cmb_scattering_phase_function_rayleigh(double cos_theta) {
    return 0.75 * (1.0 + cos_theta * cos_theta);
}

double cmb_scattering_anisotropy_quadrupole(double T_rms) {
    double Q_rms = sqrt(5.0/12.0) * T_rms;
    return Q_rms / (T_rms + 1e-30);
}

double cmb_electron_scattering_optical_depth_instantaneous(double z, double X_e) {
    double n_H = CMB_N0_CM3 * 1e6 * 0.76 * (1.0+z)*(1.0+z)*(1.0+z);
    double n_e = n_H * X_e;
    double H = H0_KM_S_MPC * KM_TO_M / MPC_TO_M * sqrt(OMEGA_M*(1+z)*(1+z)*(1+z)+OMEGA_L);
    return n_e * SIGMA_T * C_LIGHT / H;
}

double cmb_visibility_function_gaussian_approx(double z, double z_peak, double sigma_z) {
    double arg = (z - z_peak) / (sigma_z + 1e-30);
    return exp(-0.5 * arg * arg) / (sqrt(2.0 * M_PI) * sigma_z);
}

double cmb_scattering_damping_scale_kD(double z, double X_e) {
    double n_e = CMB_N0_CM3 * 1e6 * 0.76 * (1.0+z)*(1.0+z)*(1.0+z) * X_e;
    double lambda_D = (n_e > 0.0) ? 1.0 / (n_e * SIGMA_T) : 1e30;
    double H = H0_KM_S_MPC * KM_TO_M / MPC_TO_M * sqrt(OMEGA_M*(1+z)*(1+z)*(1+z)+OMEGA_L);
    double lambda_H = C_LIGHT / H;
    return sqrt(lambda_D * lambda_H / 6.0);
}

double cmb_silk_damping_wavenumber(double omega_b, double omega_m, double z) {
    double R = (omega_m > 0.0) ? 3.0 * omega_b / (4.0 * OMEGA_GAMMA_H2 * (1+z) + 1e-30) : 1.0;
    double k_D0 = 0.145;
    return k_D0 * pow(omega_m, 0.26) * pow(omega_b, 0.09) / sqrt(1.0 + R);
}

/* ---- Thomson Optical Depth Effects on CMB ---- */

double cmb_suppression_factor_from_scattering(double tau) {
    return exp(-tau);
}

double cmb_reionization_bump_amplitude(double tau) {
    return 0.01 * tau * tau;
}

double cmb_polarization_generation_efficiency(double tau) {
    double tau2 = tau * tau;
    return tau2 / (1.0 + tau2) * 0.1;
}

double cmb_scattering_quadrupole_at_last_scattering(double tau_LSS) {
    double Delta_T_T_rms = 1e-5;
    return 0.1 * Delta_T_T_rms * tau_LSS;
}

double cmb_scattering_kernel_width(double z_center, double tau) {
    double zp1 = 1.0 + z_center;
    double H = H0_KM_S_MPC * KM_TO_M / MPC_TO_M * sqrt(OMEGA_M*zp1*zp1*zp1 + OMEGA_L);
    double width = C_LIGHT / (H * zp1 * tau);
    return width / MPC_TO_M;
}

double cmb_mean_free_path_to_unit_optical_depth(double z, double X_e) {
    double n_H = CMB_N0_CM3 * 1e6 * 0.76 * (1.0+z)*(1.0+z)*(1.0+z);
    double n_e = n_H * X_e;
    if (n_e <= 0.0) return 1e30;
    return 1.0 / (n_e * SIGMA_T * MPC_TO_M);
}

/* ---- Scattering & Damping Effects on CMB ---- */

double cmb_damping_envelope_approx(double k_Mpc, double k_D_Mpc) {
    if (k_D_Mpc <= 0.0) return 1.0;
    return exp(-2.0 * (k_Mpc / k_D_Mpc) * (k_Mpc / k_D_Mpc));
}

double cmb_visibility_weighted_baryon_velocity(double z, double tau_LSS) {
    double zp1 = 1.0 + z;
    double H = H0_KM_S_MPC * KM_TO_M / MPC_TO_M * sqrt(OMEGA_M*zp1*zp1*zp1 + OMEGA_L);
    return C_LIGHT / (H * zp1 * (1.0 + tau_LSS));
}

double cmb_photon_diffusion_length_approx(double z_LSS, double omega_b, double omega_m) {
    double z = z_LSS;
    double n_e = CMB_N0_CM3 * 1e6 * 0.76 * (1.0+z)*(1.0+z)*(1.0+z) * 1e-3;
    double mfp = (n_e > 0.0) ? 1.0 / (n_e * SIGMA_T) : 1e30;
    double H = H0_KM_S_MPC * KM_TO_M / MPC_TO_M * sqrt(OMEGA_M*(1+z)*(1+z)*(1+z) + OMEGA_L);
    double t_H = 1.0 / H;
    double N_scat = C_LIGHT * t_H / (mfp + 1e-30);
    if (N_scat <= 0.0) return 0.0;
    return mfp * sqrt(N_scat) / MPC_TO_M;
}

double cmb_scattering_efficiency_last_scattering(double z_LSS, double Delta_z_LSS) {
    double tau = cmb_optical_depth_to_z(z_LSS + Delta_z_LSS, NULL);
    return 1.0 - exp(-tau);
}

double cmb_surface_of_last_scattering_width(double tau_LSS) {
    return 1.0 / sqrt(tau_LSS + 1e-30);
}
