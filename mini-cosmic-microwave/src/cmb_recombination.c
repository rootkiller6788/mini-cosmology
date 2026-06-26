
/* mini-cosmic-microwave/src/cmb_recombination.c */
#include "cmb_recombination.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

double cmb_saha_equation(double z) {
    double T = CMB_T0_K * (1.0 + z);
    double kT = KB * T;
    double n_H = CMB_N0_CM3 * 1e6 * (1.0 + z) * (1.0 + z) * (1.0 + z) * 0.76;
    double chi_H = 13.6 * EV_TO_J;
    double factor = (2.0 * M_PI * M_E * kT / (PLANCK_H * PLANCK_H));
    double n_saha = pow(factor, 1.5) * exp(-chi_H / kT);
    if (n_saha <= 0.0) return 1.0;
    double X2 = n_saha / n_H;
    double X = (-X2 + sqrt(X2 * X2 + 4.0 * X2)) / 2.0;
    if (X > 1.0) X = 1.0;
    if (X < 0.0) X = 0.0;
    return 1.0 - X;
}

double cmb_peebles_c_factor(double T) {
    double Lambda_alpha = 8.22458;
    double Lambda_2s1s = 8.22458;
    double beta = MEC2 / (KB * T);
    double beta_H = MEC2 / (KB * T);
    double alpha_B = 2.6e-19;
    double K = Lambda_alpha / (Lambda_alpha + Lambda_2s1s);
    double n_H = CMB_N0_CM3 * 1e6 * (1.0 + Z_REC) * (1.0 + Z_REC) * (1.0 + Z_REC) * 0.76;
    return (1.0 + K * Lambda_2s1s * n_H * (1.0 - 0.999)) /
           (1.0 + K * (Lambda_2s1s + Lambda_alpha) * n_H * (1.0 - 0.999));
}

double cmb_peebles_recombination(double z, double omega_b, double omega_m, double H0) {
    double T = CMB_T0_K * (1.0 + z);
    double kT = KB * T;
    double chi_H = 13.6 * EV_TO_J;
    double n_H = 1.12e-5 * omega_b * (1.0 + z) * (1.0 + z) * (1.0 + z) * 1e6;
    double factor = (2.0 * M_PI * M_E * kT / (PLANCK_H * PLANCK_H));
    double n_saha = pow(factor, 1.5) * exp(-chi_H / kT) * 1e-6;
    if (n_saha <= 0.0) return 1.0;
    double X2 = n_saha / (n_H + 1e-30);
    double X = (-X2 + sqrt(X2 * X2 + 4.0 * X2)) / 2.0;
    if (X > 1.0) X = 1.0; if (X < 0.0) X = 0.0;
    double C = cmb_peebles_c_factor(T);
    double X_e = 1.0 - X;
    if (X_e > 1.0) X_e = 1.0; if (X_e < 0.0) X_e = 0.0;
    return X_e;
}

CMBRecombinationHistory cmb_recombination_history(int n_z, double z_min, double z_max, double omega_b, double omega_m, double H0) {
    CMBRecombinationHistory rec;
    memset(&rec, 0, sizeof(rec));
    if (n_z < 2 || z_min >= z_max) return rec;
    rec.n_z = n_z;
    rec.z = (double*)malloc(n_z * sizeof(double));
    rec.X_e = (double*)malloc(n_z * sizeof(double));
    rec.tau = (double*)malloc(n_z * sizeof(double));
    rec.visibility = (double*)malloc(n_z * sizeof(double));
    if (!rec.z||!rec.X_e||!rec.tau||!rec.visibility) return rec;
    double dz = (z_max - z_min) / (n_z - 1);
    double tau_sofar = 0.0;
    for (int i = 0; i < n_z; i++) {
        double z = z_max - i * dz;
        rec.z[i] = z;
        rec.X_e[i] = cmb_peebles_recombination(z, omega_b, omega_m, H0);
        double n_e = rec.X_e[i] * (1.0 + z) * (1.0 + z) * (1.0 + z) * 1e-7;
        double dtau = n_e * SIGMA_T * C_LIGHT / (H0_KM_S_MPC * KM_TO_M / MPC_TO_M * (1.0+z) * sqrt(omega_m*(1+z)*(1+z)*(1+z) + 1.0-omega_m));
        tau_sofar += dtau;
        rec.tau[i] = tau_sofar;
    }
    for (int i = 0; i < n_z - 1; i++) {
        double dtau = rec.tau[i+1] - rec.tau[i];
        rec.visibility[i] = dtau * exp(-rec.tau[i]);
    }
    rec.z_rec = Z_REC;
    rec.z_drag = 1059.0;
    rec.tau_reion = 0.054;
    rec.z_reion = 7.7;
    return rec;
}

CMBVisibilityFunction cmb_visibility_function(const CMBRecombinationHistory *rec) {
    CMBVisibilityFunction vf;
    memset(&vf, 0, sizeof(vf));
    if (rec == NULL || rec->n_z < 2) return vf;
    vf.n_z = rec->n_z;
    vf.z = (double*)malloc(rec->n_z * sizeof(double));
    vf.g = (double*)malloc(rec->n_z * sizeof(double));
    vf.tau = (double*)malloc(rec->n_z * sizeof(double));
    double g_max = 0.0;
    for (int i = 0; i < rec->n_z; i++) {
        vf.z[i] = rec->z[i];
        vf.tau[i] = rec->tau[i];
        vf.g[i] = rec->visibility[i];
        if (vf.g[i] > g_max) { g_max = vf.g[i]; vf.z_peak = rec->z[i]; vf.g_peak = g_max; }
    }
    return vf;
}

double cmb_optical_depth_to_z(double z, const CMBRecombinationHistory *rec) {
    if (rec == NULL || rec->n_z < 2) return 0.0;
    for (int i = 0; i < rec->n_z - 1; i++) {
        if (rec->z[i] >= z && rec->z[i+1] <= z) {
            double f = (rec->z[i] - z) / (rec->z[i] - rec->z[i+1] + 1e-30);
            return rec->tau[i] * (1.0 - f) + rec->tau[i+1] * f;
        }
    }
    return rec->tau[rec->n_z - 1];
}

double cmb_recombination_redshift(const CMBRecombinationHistory *rec) {
    if (rec == NULL || rec->n_z < 2) return Z_REC;
    for (int i = 0; i < rec->n_z; i++) {
        if (rec->X_e[i] <= 0.5) return rec->z[i];
    }
    return Z_REC;
}

double cmb_drag_redshift(const CMBRecombinationHistory *rec) { return 1059.0; }

CMBCosmicReionization cmb_reionization_history(double z_reion, double dz_reion, double tau_reion) {
    CMBCosmicReionization reio;
    memset(&reio, 0, sizeof(reio));
    reio.z_reion = z_reion;
    reio.dz_reion = dz_reion;
    reio.tau_reion = tau_reion;
    reio.X_e_reion = 1.0;
    reio.z_reion_start = z_reion + dz_reion;
    reio.z_reion_end = z_reion - dz_reion;
    if (reio.z_reion_end < 0.0) reio.z_reion_end = 0.0;
    return reio;
}

double cmb_optical_depth_reionization(double z_reion, double dz_reion) {
    double omega_b = 0.049;
    double n_H0 = 1.12e-5 * omega_b * 1e6;
    double c_over_H0 = C_LIGHT / (H0_KM_S_MPC * KM_TO_M / MPC_TO_M);
    double tau = 0.0;
    int steps = 1000;
    double dz = (z_reion + dz_reion) / steps;
    for (int i = 0; i < steps; i++) {
        double z = (i + 0.5) * dz;
        double X_e = 0.0;
        if (z <= z_reion + dz_reion && z >= z_reion - dz_reion) X_e = 1.0;
        if (z < 6.0) X_e = 0.01;
        double n_e = n_H0 * (1.0 + z) * (1.0 + z) * (1.0 + z) * X_e;
        double E = sqrt(OMEGA_M * (1+z)*(1+z)*(1+z) + OMEGA_L);
        tau += n_e * SIGMA_T * c_over_H0 * dz / ((1.0+z) * E);
    }
    return tau;
}

/* ---- Extended: Helium Recombination & Ionization History ---- */

double cmb_helium_recombination(double z, int helium_model) {
    double T = cmb_temperature_at_redshift(z);
    if (T > 6000.0) return 0.0;
    if (helium_model == 1) {
        double tau_HeI = (z - 2500.0) / 500.0;
        if (tau_HeI < -5.0) return 0.0;
        if (tau_HeI > 5.0) return 1.0;
        return 1.0 / (1.0 + exp(-tau_HeI));
    }
    return (z < 2000.0) ? 1.0 : 0.0;
}

CMBIonizationState cmb_ionization_state(double z, const CMBRecombinationHistory *rec) {
    CMBIonizationState is;
    memset(&is, 0, sizeof(is));
    is.z = z;
    if (rec != NULL && rec->n_z > 0) {
        for (int i = 0; i < rec->n_z; i++) {
            if (rec->z[i] <= z) {
                is.X_e = rec->X_e[i];
                is.tau_sofar = rec->tau[i];
                break;
            }
        }
    }
    is.X_HII = is.X_e;
    is.X_HeII = cmb_helium_recombination(z, 1);
    is.X_HeIII = 0.0;
    is.g_visibility = 0.0;
    is.dtau_dz = 0.0;
    return is;
}

double cmb_reionization_tau(double z, double z_reion, double dz_reion) {
    double tau = 0.0;
    double Xe_reion = 1.0;
    double nH0 = 1.9e-7;
    double cH0 = C_LIGHT / (H0_KM_S_MPC * KM_TO_M / MPC_TO_M);
    int steps = 1000;
    double z_start = z_reion + dz_reion;
    if (z >= z_start) return 0.0;
    double z_low = (z > 0.0) ? z : 0.0;
    double dz = (z_start - z_low) / steps;
    for (int i = 0; i < steps; i++) {
        double zz = z_start - (i + 0.5) * dz;
        if (zz < 0.0) zz = 0.0;
        double X_e = (zz <= z_reion + dz_reion && zz >= z_reion - dz_reion) ? Xe_reion : 0.0;
        if (zz < 6.0) X_e = 0.01;
        double n_e = nH0 * (1.0+zz)*(1.0+zz)*(1.0+zz) * X_e;
        double E = sqrt(OMEGA_M*(1+zz)*(1+zz)*(1+zz) + OMEGA_L);
        tau += n_e * SIGMA_T * cH0 * dz / ((1.0+zz) * E);
    }
    return tau;
}

double cmb_ionization_fraction_approx(double z) {
    if (z > 20.0) {
        double z_rec = Z_REC;
        double dz_rec = 195.0;
        return 0.5 * (1.0 + tanh((z_rec - z) / dz_rec));
    }
    double z_reion = 7.7;
    double dz_reion = 0.5;
    return 1.0 / (1.0 + exp((z - z_reion) / dz_reion));
}

double cmb_optical_depth_integral(double z_start, double z_end) {
    double tau = 0.0;
    int steps = 1000;
    double dz = (z_end - z_start) / steps;
    for (int i = 0; i < steps; i++) {
        double z = z_start + (i + 0.5) * dz;
        double X_e = cmb_ionization_fraction_approx(z);
        double n_H = CMB_N0_CM3 * 1e6 * 0.76 * (1.0+z)*(1.0+z)*(1.0+z);
        double n_e = n_H * X_e;
        double H = H0_KM_S_MPC * KM_TO_M / MPC_TO_M * sqrt(OMEGA_M*(1+z)*(1+z)*(1+z)+OMEGA_L);
        tau += n_e * SIGMA_T * C_LIGHT * dz / ((1.0+z) * H + 1e-30);
    }
    return tau;
}

/* ---- Additional Recombination Physics ---- */

double cmb_recombination_rate_alpha_B(double T) {
    double lambda = 2.0 * 157807.0 / T;
    double phi = 0.0;
    for (int i = 1; i <= 10; i++) phi += 1.0 / (i*i*i);
    return 2.6e-19 * pow(T/1e4, -0.7);
}

double cmb_photoionization_rate_beta(double T, double Trad) {
    double kT = KB * T;
    double chi_H = 13.6 * EV_TO_J;
    double alpha_B = cmb_recombination_rate_alpha_B(T);
    double factor = (2.0*M_PI*M_E*kT/(PLANCK_H*PLANCK_H));
    return alpha_B * pow(factor, 1.5) * exp(-chi_H/kT);
}

double cmb_collisional_ionization_rate(double T, double n_e) {
    double kT = KB * T;
    double chi_H = 13.6 * EV_TO_J;
    if (kT <= 0.0) return 0.0;
    return 2.0e-16 * n_e * exp(-chi_H/kT) * sqrt(kT/EV_TO_J);
}

double cmb_recombination_cosmic_dawn_optical_depth(double z_transition) {
    if (z_transition < 6.0) return 0.05;
    if (z_transition > 20.0) return 0.0;
    return 0.05 * (z_transition - 20.0) / (6.0 - 20.0);
}

double cmb_Lyman_alpha_coupling_coefficient(double z, double T_K, double T_CMB) {
    double x_alpha = 1.0;
    double T_star = 0.068;
    return x_alpha * T_star / (T_CMB * (1.0 + x_alpha + 1e-30));
}

double cmb_21cm_brightness_temperature(double z, double T_s, double T_CMB) {
    double tau_21 = 0.009;
    if (tau_21 > 100.0) tau_21 = 100.0;
    double factor = (1.0 - exp(-tau_21)) / (1.0 + z);
    return (T_s - T_CMB) * factor * 1000.0;
}

double cmb_spin_temperature_Wouthuysen_Field(double T_K, double T_CMB, double x_alpha, double x_c) {
    double y_alpha = x_alpha * 0.068 / (T_CMB + 1e-30);
    double y_c = x_c * T_K / (T_CMB + 1e-30);
    return (T_CMB + y_alpha * T_K + y_c * T_K) / (1.0 + y_alpha + y_c);
}
