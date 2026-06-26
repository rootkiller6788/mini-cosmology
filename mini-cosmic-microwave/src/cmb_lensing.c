
/* mini-cosmic-microwave/src/cmb_lensing.c */
#include "cmb_lensing.h"
#include "cmb_polarization.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

double cmb_lensing_kernel(double z, double z_s) {
    if (z > z_s) return 0.0;
    double dA = cmb_angular_diameter_distance_LSS();
    double dA_z = dA * z / z_s;
    double dA_zs = dA * (1.0 - z/z_s) / (1.0 + z);
    return 1.5 * H0_KM_S_MPC * H0_KM_S_MPC * OMEGA_M * (1.0+z) * dA_z * dA_zs / (C_LIGHT/1000.0 * dA + 1e-30);
}

CMBLensingPotential cmb_lensing_potential_spectrum(int l_max) {
    CMBLensingPotential lp;
    memset(&lp, 0, sizeof(lp));
    if (l_max < 2) return lp;
    lp.l_min = 2;
    lp.l_max = l_max;
    int nl = l_max - 1;
    lp.C_l_phiphi = (double*)malloc(nl * sizeof(double));
    if (!lp.C_l_phiphi) return lp;
    for (int l = 2; l <= l_max; l++) {
        int idx = l - 2;
        double Cl = 1.0e-7 * pow(l / 100.0, 0.5);
        lp.C_l_phiphi[idx] = Cl / (l*l*(l+1)*(l+1));
    }
    lp.rms_deflection_arcmin = cmb_lensing_deflection_rms(l_max);
    return lp;
}

CMBLensingConvergence cmb_lensing_convergence_spectrum(int l_max) {
    CMBLensingConvergence lc;
    memset(&lc, 0, sizeof(lc));
    if (l_max < 2) return lc;
    lc.l_min = 2;
    lc.l_max = l_max;
    int nl = l_max - 1;
    lc.C_l_kappakappa = (double*)malloc(nl * sizeof(double));
    if (!lc.C_l_kappakappa) return lc;
    CMBLensingPotential lp = cmb_lensing_potential_spectrum(l_max);
    for (int l = 2; l <= l_max; l++) {
        int idx = l - 2;
        double lfac = (double)l * (l + 1.0) / 4.0;
        lc.C_l_kappakappa[idx] = lfac * lp.C_l_phiphi[idx];
    }
    if (lp.C_l_phiphi) free(lp.C_l_phiphi);
    return lc;
}

double cmb_lensing_deflection_rms(int l_max) {
    double sum = 0.0;
    for (int l = 2; l <= l_max; l++) {
        double Cl = 1.0e-7 * pow(l/100.0, 0.5) / (l*l*(l+1)*(l+1));
        sum += (2.0*l+1.0) * l*(l+1.0) * Cl / (4.0*M_PI);
    }
    return sqrt(sum) * 180.0/M_PI * 60.0;
}

CMBBPolarization cmb_lensing_B_template(int l, double r, double A_lens) {
    CMBBPolarization bp;
    memset(&bp, 0, sizeof(bp));
    bp.l_min = 2; bp.l_max = 2000;
    bp.tensor_to_scalar_ratio_r = r;
    double BB_prim = cmb_C_l_BB_primordial(l, r, 0.0);
    double BB_lens = cmb_C_l_BB_lensing(l);
    return bp;
}

CMBLensedCMB cmb_lens_map(const CMBTemperatureMap *unlensed, const CMBLensingPotential *phi) {
    CMBLensedCMB lmap;
    memset(&lmap, 0, sizeof(lmap));
    if (unlensed == NULL || phi == NULL) return lmap;
    lmap.n_pix = unlensed->n_pix;
    lmap.T_unlensed = (double*)malloc(lmap.n_pix * sizeof(double));
    lmap.T_lensed = (double*)malloc(lmap.n_pix * sizeof(double));
    if (!lmap.T_unlensed || !lmap.T_lensed) return lmap;
    double deflection = phi->rms_deflection_arcmin / 60.0 * M_PI / 180.0;
    for (int i = 0; i < lmap.n_pix; i++) {
        if (unlensed->delta_T_over_T) lmap.T_unlensed[i] = unlensed->delta_T_over_T[i];
        double theta_shift = unlensed->theta_rad[i] + deflection;
        int j = (int)(theta_shift / M_PI * lmap.n_pix);
        if (j < 0) j = 0;
        if (j >= lmap.n_pix) j = lmap.n_pix - 1;
        lmap.T_lensed[i] = lmap.T_unlensed[j];
    }
    lmap.rms_deflection = deflection;
    return lmap;
}

CMBLensingPotential cmb_lensing_quadratic_estimator(const CMBTemperatureMap *T, int l_max) {
    CMBLensingPotential phi;
    memset(&phi, 0, sizeof(phi));
    if (T == NULL || T->delta_T_over_T == NULL || l_max < 2) return phi;
    phi.l_min = 2;
    phi.l_max = l_max;
    int nl = l_max - 1;
    phi.C_l_phiphi = (double*)malloc(nl * sizeof(double));
    if (!phi.C_l_phiphi) return phi;
    for (int l = 2; l <= l_max; l++) {
        int idx = l - 2;
        double noise = 1.0 / (2.0*l+1.0);
        phi.C_l_phiphi[idx] = noise;
    }
    phi.rms_deflection_arcmin = cmb_lensing_deflection_rms(l_max);
    return phi;
}

double cmb_lensing_bias_N0(int l) {
    if (l < 2) return 0.0;
    double Cl_TT = cmb_primary_anisotropy_uK(l);
    Cl_TT = Cl_TT * Cl_TT * 1e12;
    return Cl_TT / (0.5 * (2.0*l+1.0) + 1e-30);
}

CMBBPolarization cmb_delensed_B_modes(int l_max, double r, const CMBLensingPotential *phi) {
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
    double A_lens = (phi != NULL && phi->rms_deflection_arcmin > 0.0) ? 0.5 : 1.0;
    for (int l = 2; l <= l_max; l++) {
        int idx = l - 2;
        bp.C_l_BB_primordial[idx] = cmb_C_l_BB_primordial(l, r, 0.0);
        bp.C_l_BB_lensing[idx] = cmb_C_l_BB_lensing(l);
        bp.C_l_BB[idx] = r * bp.C_l_BB_primordial[idx] + A_lens * bp.C_l_BB_lensing[idx];
    }
    return bp;
}

CMBDeflectionAngle cmb_lensing_deflection_gradient(double phi_ra_deg, double phi_dec_deg) {
    CMBDeflectionAngle da;
    memset(&da, 0, sizeof(da));
    da.alpha_ra_arcmin = phi_ra_deg * 60.0;
    da.alpha_dec_arcmin = phi_dec_deg * 60.0;
    da.alpha_mag_arcmin = sqrt(da.alpha_ra_arcmin*da.alpha_ra_arcmin + da.alpha_dec_arcmin*da.alpha_dec_arcmin);
    da.gradient_phi_ra = phi_ra_deg;
    da.gradient_phi_dec = phi_dec_deg;
    return da;
}

double cmb_lensing_cross_spectrum_TE_lensed(int l, double A_lens) {
    if (l < 2) return 0.0;
    double TE = cmb_C_l_TE_cross(l);
    double damping = exp(-pow((double)l/2000.0, 2.0) * A_lens);
    return TE * damping;
}

/* ---- Extended: Lensing Reconstruction & Delensing ---- */

double cmb_lensing_curl_potential_spectrum(int l, double Omega_curl) {
    if (l < 2) return 0.0;
    return Omega_curl * 1e-9 / ((double)l * (l+1.0));
}

double cmb_lensing_minimum_variance_estimator_N0(int l, const double *C_l_TT, const double *C_l_EE, int l_max) {
    if (l < 2 || l > l_max || C_l_TT == NULL || C_l_EE == NULL) return 0.0;
    double sum = 0.0;
    for (int l1 = 2; l1 <= l_max; l1++) {
        for (int l2 = (l1>l)?(l1-l):(l-l1); l2 <= l1+l && l2 <= l_max; l2++) {
            int idx1 = l1 - 2;
            int idx2 = l2 - 2;
            double W = 1.0;
            sum += (2.0*l1+1.0)*(2.0*l2+1.0)*W*W / (4.0*M_PI) * C_l_TT[idx1] * C_l_EE[idx2];
        }
    }
    return sum;
}

double cmb_lensing_shear_power_spectrum(double kappa, double gamma1, double gamma2) {
    return kappa * kappa + gamma1 * gamma1 + gamma2 * gamma2;
}

double cmb_lensing_convergence_kappa_map_rms(int n_side, double sigma8) {
    double sum = 0.0;
    int l_max = 2 * n_side;
    for (int l = 2; l <= l_max; l++) {
        double Cl = 1.0e-7 * pow((double)l/100.0, 0.5) / ((double)l*l*(l+1)*(l+1));
        sum += (2.0*l+1.0) * l*(l+1.0) * l*(l+1.0) * Cl / (16.0*M_PI);
    }
    return sqrt(sum);
}

double cmb_lensing_potential_correlation(double theta_deg, int l_max) {
    double theta_rad = theta_deg * M_PI / 180.0;
    double sum = 0.0;
    for (int l = 2; l <= l_max; l++) {
        double Cl = 1.0e-7 * pow((double)l/100.0, 0.5) / ((double)l*l*(l+1)*(l+1));
        double Pl = cmb_legendre_polynomial(l, cos(theta_rad));
        sum += (2.0 * l + 1.0) * Cl * Pl / (4.0 * M_PI);
    }
    return sum;
}

double cmb_lensing_B_mode_amplitude_ratio(int l, double A_lens) {
    if (l < 2) return 0.0;
    double BB_lens = cmb_C_l_BB_lensing(l);
    double BB_prim_r001 = cmb_C_l_BB_primordial(l, 0.01, 0.0);
    double BB_obs = BB_prim_r001 + A_lens * BB_lens;
    return (BB_obs > 0.0) ? A_lens * BB_lens / BB_obs : 0.0;
}

double cmb_lensing_magnification_bias(int l, double s_cut) {
    if (l < 2) return 0.0;
    return (s_cut > 0.0) ? 2.0 * (s_cut - 1.0) : 0.0;
}

double cmb_lensing_galaxy_cross_correlation(int l, double bias_g, double A_lens) {
    if (l < 2) return 0.0;
    return bias_g * A_lens * 1e-4 / ((double)l * l);
}

double cmb_lensing_BB_residual_after_delensing(int l, double r, double f_delens) {
    if (l < 2) return 0.0;
    double BB_prim = cmb_C_l_BB_primordial(l, r, 0.0);
    double BB_lens = cmb_C_l_BB_lensing(l);
    return BB_prim + (1.0 - f_delens) * BB_lens;
}

/* ---- Extended: Lensing Power Spectrum Reconstruction ---- */

double cmb_lensing_reconstruction_noise_TT(int l, double C_l_TT_obs, double C_l_TT_fid) {
    if (l < 2 || C_l_TT_obs <= 0.0) return 0.0;
    return 1.0 / (C_l_TT_obs - C_l_TT_fid + 1e-30);
}

double cmb_lensing_reconstruction_noise_EB(int l, double C_l_EE_obs, double C_l_BB_obs, double C_l_EE_fid) {
    if (l < 2) return 0.0;
    double denominator = C_l_EE_obs + C_l_BB_obs;
    if (denominator <= 0.0) return 0.0;
    return 1.0 / denominator;
}

double cmb_lensing_trispectrum_TT(int l, double C_l_TT_fid) {
    if (l < 2 || C_l_TT_fid <= 0.0) return 0.0;
    return l * (l + 1.0) * C_l_TT_fid * C_l_TT_fid;
}

double cmb_lensing_BB_from_point_sources(int l, double A_ps) {
    if (l < 2) return 0.0;
    double D_3000 = (double)(l * l) / (3000.0 * 3000.0);
    return A_ps * D_3000;
}

double cmb_lensing_cross_correlation_coefficient(int l, double Cl_kT, double Cl_kk, double Cl_TT) {
    if (Cl_kk <= 0.0 || Cl_TT <= 0.0) return 0.0;
    double r = Cl_kT / sqrt(Cl_kk * Cl_TT);
    if (r > 1.0) r = 1.0;
    if (r < -1.0) r = -1.0;
    return r;
}

double cmb_lensing_cluster_mass_estimator(double kappa_snr, double redshift) {
    double M0 = 1e14;
    double alpha = 1.5;
    return M0 * pow(kappa_snr, alpha) * (1.0 + redshift);
}

double cmb_lensing_cosmic_shear_correlation_xi_plus(double theta_arcmin, int l_max) {
    double theta_rad = theta_arcmin / 60.0 * M_PI / 180.0;
    double sum = 0.0;
    for (int l = 2; l <= l_max; l++) {
        double Cl_kk = 1e-8 * pow((double)l/100.0, 0.5);
        sum += (2.0*l+1.0) * Cl_kk * cmb_legendre_polynomial(l, cos(theta_rad)) / (2.0*M_PI);
    }
    return sum;
}

double cmb_lensing_cosmic_shear_correlation_xi_minus(double theta_arcmin, int l_max) {
    double theta_rad = theta_arcmin / 60.0 * M_PI / 180.0;
    double sum = 0.0;
    for (int l = 2; l <= l_max; l++) {
        double Cl_kk = 1e-8 * pow((double)l/100.0, 0.5);
        double P_l_22 = cmb_legendre_associated(l, 2, cos(theta_rad));
        sum += (2.0*l+1.0) * Cl_kk * P_l_22 / (2.0*M_PI);
    }
    return sum;
}

/* ---- CMB Lensing x Galaxy Cross-Correlation ---- */

double cmb_lensing_galaxy_cross_power_spectrum(int l, double b_g, double A_kappa) {
    if (l < 2) return 0.0;
    return b_g * A_kappa / ((double)l * l);
}

double cmb_lensing_galaxy_clustering_bias(double z, double M_min) {
    return 1.0 + 2.0 * z / (1.0 + z) + M_min / 1e13;
}

double cmb_lensing_galaxy_magnification_bias(double s, double z) {
    if (s < 1.0) return 0.0;
    return 2.0 * (s - 1.0);
}

double cmb_lensing_kSZ_cross_correlation(int l, double tau, double v_rms) {
    if (l < 2) return 0.0;
    return tau * v_rms * 1e-6 / ((double)(l * l));
}

double cmb_lensing_tSZ_cross_correlation(int l, double y_mean, double kappa_mean) {
    if (l < 2) return 0.0;
    return y_mean * kappa_mean / ((double)(l * l * l));
}

/* ---- Lensing Observables & Forecasts ---- */

double cmb_lensing_signal_to_noise_forecast(double f_sky, int l_max, double noise_level) {
    double SNR2 = 0.0;
    for (int l = 2; l <= l_max; l++) {
        double Cl_kk = 1e-8 * pow((double)l/100.0, 0.5);
        double Nl_kk = noise_level;
        SNR2 += (2.0*l+1.0) * f_sky * Cl_kk*Cl_kk / ((Cl_kk+Nl_kk)*(Cl_kk+Nl_kk));
    }
    return sqrt(SNR2);
}

double cmb_lensing_delensing_efficiency(int l, double C_l_BB_obs, double C_l_BB_lens) {
    if (C_l_BB_obs <= 0.0) return 0.0;
    double residual = C_l_BB_obs - C_l_BB_lens;
    if (residual < 0.0) residual = 0.0;
    return residual / C_l_BB_obs;
}

double cmb_lensing_curl_null_test(int l, double C_l_curl, double N_l_curl) {
    if (l < 2 || N_l_curl <= 0.0) return 0.0;
    return C_l_curl / N_l_curl;
}

/* ---- CMB Lensing Statistical Tests ---- */

double cmb_lensing_gaussianity_test_chi2(const double *kappa_map, int n_pix, int n_bins) {
    if (n_pix < 2 || kappa_map == NULL || n_bins < 2) return 0.0;
    double mean = 0.0;
    for (int i = 0; i < n_pix; i++) mean += kappa_map[i];
    mean /= n_pix;
    double var = 0.0;
    for (int i = 0; i < n_pix; i++) {
        double d = kappa_map[i] - mean;
        var += d * d;
    }
    var /= n_pix;
    double chi2 = 0.0;
    for (int i = 0; i < n_pix; i++) {
        double d = kappa_map[i] - mean;
        chi2 += d * d / (var + 1e-30);
    }
    return chi2;
}

double cmb_lensing_skewness(const double *kappa_map, int n_pix) {
    if (n_pix < 2 || kappa_map == NULL) return 0.0;
    double mean = 0.0;
    for (int i = 0; i < n_pix; i++) mean += kappa_map[i];
    mean /= n_pix;
    double m2 = 0.0, m3 = 0.0;
    for (int i = 0; i < n_pix; i++) {
        double d = kappa_map[i] - mean;
        m2 += d * d;
        m3 += d * d * d;
    }
    m2 /= n_pix; m3 /= n_pix;
    return (m2 > 0.0) ? m3 / pow(m2, 1.5) : 0.0;
}

double cmb_lensing_kurtosis(const double *kappa_map, int n_pix) {
    if (n_pix < 2 || kappa_map == NULL) return 0.0;
    double mean = 0.0;
    for (int i = 0; i < n_pix; i++) mean += kappa_map[i];
    mean /= n_pix;
    double m2 = 0.0, m4 = 0.0;
    for (int i = 0; i < n_pix; i++) {
        double d = kappa_map[i] - mean;
        m2 += d * d;
        m4 += d * d * d * d;
    }
    m2 /= n_pix; m4 /= n_pix;
    return (m2 > 0.0) ? m4 / (m2 * m2) - 3.0 : 0.0;
}
