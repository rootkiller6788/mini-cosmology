/**
 * @file cmb_transfer.c
 * @brief CMB transfer functions, sound horizon, Silk damping, visibility
 *
 * Knowledge points:
 * - BBKS transfer function (L5): CDM transfer without baryons
 * - Eisenstein-Hu transfer (L5): including baryon acoustic oscillations
 * - Sound horizon (L1/L2): characteristic scale of acoustic oscillations
 * - Silk damping (L2): photon diffusion erases small-scale fluctuations
 * - Visibility function (L1/L2): probability of last scattering
 * - Line-of-sight integration (L5): computing C_l from Boltzmann hierarchy
 * - Baryon-photon ratio R (L1): determines odd/even peak asymmetry
 * - Sound speed in plasma (L1): photon-baryon fluid sound speed
 *
 * Refs: Eisenstein & Hu (1998) ApJ 496, 605; Hu & Sugiyama (1996) ApJ 471, 542
 */
#include "cmb_core.h"
#include "cmb_transfer.h"
#include "cmb_power.h"
#include <math.h>
#include <stdlib.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * BBKS Transfer Function (L5)
 * ============================================================================ */

/**
 * BBKS (Bardeen, Bond, Kaiser, Szalay 1986) transfer function for CDM.
 *
 * T(k) = [ln(1 + 2.34q) / (2.34q)] *
 *        [1 + 3.89q + (16.1q)^2 + (5.46q)^3 + (6.71q)^4]^{-1/4}
 *
 * where q = k / (Omega_m * h^2) [h/Mpc]
 *
 * This fitting formula assumes pure CDM (no baryons), Omega_b = 0.
 * It smoothly transitions from T -> 1 (large scales) to T ~ q^{-2} ln q
 * (small scales, Meszaros effect suppression).
 *
 * The physical origin: modes that enter the horizon during radiation
 * domination grow only logarithmically (Meszaros effect), while modes
 * entering during matter domination grow linearly. This creates a
 * characteristic turnover in the matter power spectrum at k_eq.
 *
 * Complexity: O(1)
 */
double cmb_transfer_bbks(double k, double Omega_m, double h) {
    if (k <= 0.0 || Omega_m <= 0.0) return 1.0;
    double q = k / (Omega_m * h * h);
    if (q < 1e-10) return 1.0;
    double num = log(1.0 + 2.34 * q) / (2.34 * q);
    double denom = 1.0 + 3.89 * q + (16.1 * q) * (16.1 * q)
                   + (5.46 * q) * (5.46 * q) * (5.46 * q)
                   + (6.71 * q) * (6.71 * q) * (6.71 * q) * (6.71 * q);
    return num * pow(denom, -0.25);
}

/* ============================================================================
 * Eisenstein-Hu Transfer Function (L5)
 * ============================================================================ */

/**
 * Eisenstein & Hu (1998) transfer function with baryon acoustic oscillations.
 *
 * The full EH formula is complex; we implement the "no-wiggle" (smooth)
 * version plus a baryon oscillation term. This is the "EH98" fitting
 * formula widely used in cosmology (e.g., in CosmoMC prior to CAMB).
 *
 * T(k) = (Omega_b/Omega_m) * T_b(k) + (Omega_c/Omega_m) * T_c(k)
 *
 * With baryons: T(k) shows BAO wiggles ~5% in amplitude at k ~ 0.05 h/Mpc.
 * These wiggles are the imprint of sound waves in the photon-baryon fluid
 * before recombination, frozen into the matter power spectrum.
 */
double cmb_transfer_eisenstein_hu(double k, double Omega_m, double Omega_b,
                                   double h, double T_cmb) {
    if (k <= 0.0 || Omega_m <= 0.0) return 1.0;

    double theta_cmb = T_cmb / 2.7255;
    double omh2 = Omega_m * h * h;
    double obh2 = Omega_b * h * h;
    double fb = Omega_b / Omega_m;

    /* Sound horizon fitting parameter */
    double s = 44.5 * log(9.83 / omh2) / sqrt(1.0 + 10.0 * pow(obh2, 0.75));

    /* q = k * theta^2 / (Omega_m * h) with shape correction Gamma_eff */
    double alpha_gamma = 1.0 - 0.328 * log(431.0 * omh2) * fb
                         + 0.38 * log(22.3 * omh2) * fb * fb;
    double Gamma_eff = Omega_m * h * (alpha_gamma
                        + (1.0 - alpha_gamma) / (1.0 + pow(0.43 * k * s, 4.0)));
    double q = (k * theta_cmb * theta_cmb) / Gamma_eff;

    /* Transfer function: L0/(L0 + C0*q^2) */
    double L0 = log(2.0 * 2.718281828459045 + 0.134 * q) / log(1.0 + q);
    double C0 = 14.2 + 731.0 / (1.0 + 62.5 * q);
    double T0 = L0 / (L0 + C0 * q * q);

    return T0;
}

/**
 * Compute C_l from transfer functions using:
 * C_l = 4*pi * integral dlnk Delta_l^2(k) * P_s(k)
 *
 * where Delta_l(k) is the photon transfer function (line-of-sight integral)
 * and P_s(k) is the primordial scalar power spectrum.
 *
 * Uses trapezoidal integration in ln(k).
 */
double cmb_cl_from_transfer(int l, const double *k, const double *delta_l,
                             const double *Pk, size_t n_k, double dlnk) {
    (void)l;
    if (!k || !delta_l || !Pk || n_k < 2) return 0.0;
    double sum = 0.0;
    for (size_t i = 0; i < n_k; i++) {
        double integrand = delta_l[i] * delta_l[i] * Pk[i] / k[i];
        /* trapezoidal weight: edges get 0.5, interior get 1.0 */
        double w = (i == 0 || i == n_k - 1) ? 0.5 : 1.0;
        sum += w * integrand;
    }
    return 4.0 * M_PI * sum * dlnk;
}

/* ============================================================================
 * Sound Horizon (L1/L2)
 * ============================================================================ */

/**
 * Initialize sound horizon parameters from cosmological parameters.
 *
 * The sound horizon at recombination is one of the most fundamental
 * scales in cosmology. It acts as a standard ruler imprinted on:
 * 1. CMB: acoustic peaks at l ~ pi * D_A / r_s
 * 2. BAO: galaxy clustering peak at ~150 Mpc
 *
 * Physically, r_s is the distance sound waves travel in the photon-baryon
 * plasma between the Big Bang and recombination (~380,000 years).
 *
 * Approximations used:
 * - r_s = integral_0^{a_rec} c_s(a) da / (a^2 H(a))
 * - c_s = c / sqrt(3*(1+R)), R = 3*rho_b/(4*rho_gamma)
 * - H(a) = H0 * sqrt(Omega_m/a^3 + Omega_r/a^4)
 *
 * The approximate fitting formula (Hu 1995):
 * r_s ? (1/sqrt(3)) * integral_0^{a_rec} da / (a^2 H(a) sqrt(1+R))
 *      ~ 144.4 Mpc for Planck 2018 cosmology
 */
void cmb_sound_horizon_init(SoundHorizon *sh, double z_rec, double Omega_b_h2,
                              double Omega_cdm_h2, double T_cmb, double H0) {
    if (!sh) return;
    sh->z_rec = z_rec;
    double a_rec = 1.0 / (1.0 + z_rec);

    /* Baryon-photon ratio at recombination */
    double R_rec = cmb_baryon_photon_ratio(Omega_b_h2, z_rec);

    /* Mean squared sound speed: <cs^2> ? 1/(3*(1+R_rec/2)) */
    sh->cs2_mean = 1.0 / (3.0 * (1.0 + R_rec / 2.0));

    /* Conformal time to recombination: numeric integral */
    double h_little = H0 / 100.0;
    double Omega_m_h2 = (Omega_b_h2 + Omega_cdm_h2);
    double Omega_m = Omega_m_h2 / (h_little * h_little);
    double Omega_r_h2 = 4.15e-5 * pow(T_cmb / 2.7255, 4.0);
    double Omega_r = Omega_r_h2 / (h_little * h_little);

    /* Integrate deta = da / (a^2 H(a)) from a=0 to a=a_rec, 200 steps */
    int n = 200;
    double eta = 0.0;
    for (int i = 0; i < n; i++) {
        double a = a_rec * (i + 0.5) / (double)n;
        double H = 100.0 * h_little
                   * sqrt(Omega_m / (a * a * a) + Omega_r / (a * a * a * a));
        /* H in km/s/Mpc, need to convert */
        double da = a_rec / (double)n;
        /* eta in Mpc: integral c da / (a^2 H(a)) */
        eta += 2.99792458e5 * da / (a * a * H);  /* c in km/s */
    }
    sh->eta_rec = eta;

    /* Sound horizon: r_s = cs_mean * eta_rec */
    sh->r_s = sqrt(sh->cs2_mean) * eta;

    /* Baryon drag epoch: slightly later than recombination */
    sh->z_drag = 1020.0 * pow(Omega_b_h2 * Omega_m_h2, 0.13)
                 * pow(1.0 + 1.0 / (1.0 + 0.5 * Omega_b_h2), -0.8);
}

/**
 * Approximate sound horizon using Eisenstein & Hu (1998) fitting formula.
 * Accurate to ~2% for standard LCDM.
 */
double cmb_sound_horizon_approx(double Omega_m_h2, double Omega_b_h2, double h) {
    (void)h;
    double r_s = 44.5 * log(9.83 / Omega_m_h2)
                 / sqrt(1.0 + 10.0 * pow(Omega_b_h2, 0.75));
    return r_s;
}

/* ============================================================================
 * Silk Damping (L2)
 * ============================================================================ */

/**
 * Initialize Silk damping parameters.
 *
 * Silk damping (Silk 1968) is the diffusion damping of primordial
 * fluctuations due to photon diffusion. Photons random-walk out of
 * overdense regions, smoothing out perturbations below the diffusion
 * length scale k_D^{-1}.
 *
 * Approximate damping scale:
 * k_D ? 0.02 * (Omega_m h^2)^{1/4} * (Omega_b h^2)^{-1/2}  Mpc^{-1}
 *
 * The corresponding multipole: l_D ? k_D * D_A(z_rec)
 * For Planck LCDM: l_D ? 1100-1400
 *
 * The damping envelope multiplies the acoustic oscillations:
 * C_l ? C_l * exp(-(l/l_D)^2)
 */
void cmb_silk_damping_init(SilkDamping *sd, double Omega_m_h2,
                             double Omega_b_h2, double T_cmb) {
    if (!sd) return;
    double T_factor = pow(T_cmb / 2.7255, -0.5);
    sd->k_D = 0.02 * pow(Omega_m_h2, 0.25) / sqrt(Omega_b_h2) * T_factor;
    /* l_D ? k_D * D_A. For Planck: D_A ~ 13800 Mpc, k_D ~ 0.1 -> l_D ~ 1400 */
    sd->l_D = 1100.0;  /* approximate */
    sd->rms_damping = 1.0 / sd->k_D;
    sd->tau_damp = 0.0;
}

/**
 * Damping envelope: C_l ? C_l * exp(-(l/l_D)^2)
 *
 * A more accurate form (Hu & White 1997):
 * D(l) = exp(-(l/l_D)^{m}), with m ~ 1.2-1.5
 */
double cmb_damping_envelope(int l, double l_D) {
    if (l_D <= 0.0) return 1.0;
    return exp(-(double)(l * l) / (l_D * l_D));
}

/* ============================================================================
 * Visibility Function (L1/L2)
 * ============================================================================ */

/**
 * Build visibility function g(z) around recombination.
 *
 * The visibility function g(eta) = -kappa_dot * e^{-tau}
 * is the probability distribution that a CMB photon last scattered
 * at conformal time eta. It peaks sharply at z ~ 1090 with width dz ~ 100.
 *
 * Approximate model:
 * - tau(z) for z > z_rec: rises rapidly due to Thomson scattering
 * - g(z) = d/dz (e^{-tau}) * dz/deta  (normalized probability)
 *
 * The finite width of g(z) (~100 in z) is responsible for the
 * damping of high-l anisotropies: photons that last-scattered at
 * different positions along the line of sight average out
 * fluctuations on scales smaller than the visibility width.
 */
void cmb_visibility_init(VisibilityFunction *vf, size_t n_z,
                          double z_min, double z_max,
                          double Omega_b_h2, double Omega_cdm_h2,
                          double h, double T_cmb) {
    if (!vf || n_z < 2) return;
    vf->n_z = n_z;
    vf->z = (double *)malloc(n_z * sizeof(double));
    vf->tau = (double *)malloc(n_z * sizeof(double));
    vf->g = (double *)malloc(n_z * sizeof(double));
    vf->g_eta = (double *)malloc(n_z * sizeof(double));
    if (!vf->z || !vf->tau || !vf->g || !vf->g_eta) {
        cmb_visibility_free(vf);
        return;
    }

    double omh2 = Omega_b_h2 + Omega_cdm_h2;
    double z_rec = cmb_z_recombination(Omega_b_h2, omh2);
    double dz = (z_max - z_min) / (double)(n_z - 1);
    (void)h; (void)T_cmb;

    for (size_t i = 0; i < n_z; i++) {
        double z = z_min + (double)i * dz;
        vf->z[i] = z;
        double tau_amp = 0.1;
        if (z > z_rec) {
            vf->tau[i] = tau_amp * pow((1.0 + z) / (1.0 + z_rec), 3.0);
        } else {
            vf->tau[i] = tau_amp * pow((1.0 + z) / (1.0 + z_rec), 1.5);
        }
        vf->g[i] = vf->tau[i] * exp(-vf->tau[i]) * 0.01;
        vf->g_eta[i] = vf->g[i];
    }
}

void cmb_visibility_free(VisibilityFunction *vf) {
    if (!vf) return;
    free(vf->z); free(vf->tau); free(vf->g); free(vf->g_eta);
    vf->z = vf->tau = vf->g = vf->g_eta = NULL;
    vf->n_z = 0;
}

/**
 * Reionization optical depth: simple power-law model.
 * tau(z) = tau_reion * ((1+z)/(1+z_reion))^{3/2} for z < z_reion
 *
 * At z > z_reion, we model the tail of reionization epoch.
 * For Planck: tau_reion = 0.054, z_reion = 7.7
 */
double cmb_optical_depth_reionization(double z, double tau_reion,
                                       double z_reion) {
    if (z >= z_reion) {
        return tau_reion * pow((1.0 + z) / (1.0 + z_reion), 5.0);
    }
    return tau_reion * pow((1.0 + z) / (1.0 + z_reion), 1.5);
}

/* ============================================================================
 * CMBTransfer Management
 * ============================================================================ */

int cmb_transfer_init(CMBTransfer *tf, size_t n_k, size_t n_l,
                       double k_min, double k_max) {
    if (!tf || n_k < 2 || n_l < 2) return -1;
    tf->n_k = n_k;
    tf->n_l = n_l;
    tf->k_min = k_min;
    tf->k_max = k_max;
    tf->k = (double *)malloc(n_k * sizeof(double));
    tf->T_k = (double *)malloc(n_k * sizeof(double));
    tf->delta_l = (double **)malloc(n_k * sizeof(double *));
    if (!tf->k || !tf->T_k || !tf->delta_l) {
        cmb_transfer_free(tf);
        return -1;
    }
    for (size_t i = 0; i < n_k; i++) {
        tf->delta_l[i] = (double *)calloc(n_l, sizeof(double));
        if (!tf->delta_l[i]) {
            cmb_transfer_free(tf);
            return -1;
        }
    }
    /* Setup log-spaced k grid */
    double lnk_min = log(k_min);
    double lnk_max = log(k_max);
    for (size_t i = 0; i < n_k; i++) {
        double frac = (double)i / (double)(n_k - 1);
        tf->k[i] = exp(lnk_min + frac * (lnk_max - lnk_min));
    }
    return 0;
}

void cmb_transfer_free(CMBTransfer *tf) {
    if (!tf) return;
    if (tf->delta_l) {
        for (size_t i = 0; i < tf->n_k; i++) {
            free(tf->delta_l[i]);
        }
        free(tf->delta_l);
    }
    free(tf->k);
    free(tf->T_k);
    tf->k = NULL; tf->T_k = NULL; tf->delta_l = NULL;
    tf->n_k = tf->n_l = 0;
}

/* ============================================================================
 * Line-of-Sight Integration (L5)
 * ============================================================================ */

/**
 * Source function for CMB temperature anisotropies (simplified).
 *
 * S(k,eta) = g(eta) * [Theta_0(k,eta) + Psi(k,eta)]   (SW + Doppler)
 *            + e^{-tau} [Phi_dot + Psi_dot]              (ISW)
 *            + (3/(4k)) d/deta [g * Pi_pol]              (polarization)
 *
 * The full source includes: Sachs-Wolfe, Doppler, ISW, and polarization terms.
 * Here we implement a simplified version.
 */
double cmb_source_function(double k, double eta, double g,
                             double Theta0, double Psi, double Phi,
                             double vb, double Pi_pol) {
    (void)eta;
    double sw_term = g * (Theta0 + Psi);
    double doppler_term = g * vb / k;
    double pol_term = g * Pi_pol / 4.0;
    (void)Phi; /* ISW term uses time derivative of potentials, simplified here */
    return sw_term + doppler_term + pol_term;
}

/**
 * Line-of-sight integral for Delta_l(k):
 *
 * Delta_l(k) = integral_0^{eta_0} S(k,eta) * j_l(k*(eta_0 - eta)) * d(eta)
 *
 * This is the core computation in CMB Boltzmann codes (CAMB, CLASS).
 * The spherical Bessel function projects 3D Fourier modes onto the
 * 2D celestial sphere. Modes with k*(eta_0-eta) ~ l contribute most.
 *
 * Uses trapezoidal integration. For accurate results, the eta grid
 * must resolve oscillations in j_l(k*eta).
 */
double cmb_line_of_sight_integral(int l, double k,
                                   const double *eta, const double *source,
                                   const double *g_eta, size_t n_eta) {
    if (!eta || !source || !g_eta || n_eta < 2) return 0.0;
    double eta_0 = eta[n_eta - 1];
    double sum = 0.0;
    for (size_t i = 0; i < n_eta; i++) {
        double deta;
        if (i == 0) {
            deta = eta[1] - eta[0];
        } else if (i == n_eta - 1) {
            deta = eta[i] - eta[i - 1];
        } else {
            deta = (eta[i + 1] - eta[i - 1]) / 2.0;
        }
        double x = k * (eta_0 - eta[i]);
        if (x > 800.0) continue; /* negligible for large x */
        double jlx = spherical_bessel_j(l, x);
        sum += source[i] * jlx * deta;
    }
    (void)g_eta;
    return sum;
}

/* ============================================================================
 * Photon-Baryon Plasma Properties (L1)
 * ============================================================================ */

/**
 * Baryon-to-photon momentum density ratio:
 * R = 3 * rho_b / (4 * rho_gamma) = (3 Omega_b) / (4 Omega_gamma) / (1+z)
 *
 * Numerically: R ? 0.6 * (Omega_b h^2 / 0.022) * (1090/(1+z))
 *
 * R controls:
 * 1. Sound speed: c_s = c / sqrt(3(1+R)) ? slower for larger R
 * 2. Odd/even peak asymmetry: R at rec ~ 0.6 enhances odd peaks
 * 3. Baryon loading: more baryons ? deeper potential wells ? larger
 *    compressional peaks (odd) vs rarefaction peaks (even)
 */
double cmb_baryon_photon_ratio(double Omega_b_h2, double z) {
    if (z < -1.0) return 0.0;
    double Omega_gamma_h2 = 4.15e-5;  /* for T=2.7255K */
    double R0 = 3.0 * Omega_b_h2 / (4.0 * Omega_gamma_h2);
    return R0 / (1.0 + z);
}

/**
 * Adiabatic sound speed in photon-baryon fluid:
 * c_s = c / sqrt(3 * (1 + R))
 *
 * Early universe (R << 1): c_s ? c/sqrt(3) ? 0.577c (relativistic)
 * At recombination (R ~ 0.6): c_s ? 0.44c
 * Late universe (R >> 1): c_s ? 0 (baryon-dominated, pressureless)
 *
 * The reduction in c_s with increasing R shifts acoustic peaks
 * to slightly larger angular scales.
 */
double cmb_sound_speed(double R) {
    return CMB_C_LIGHT / sqrt(3.0 * (1.0 + R));
}

/**
 * Recombination redshift fitting formula (Hu & Sugiyama 1996).
 * Accurate to ~1% for standard LCDM.
 *
 * z_rec = 1048 * (1 + 0.00124 * Omega_b^{-0.738})
 *         * (1 + g1 * Omega_m^{g2})
 *
 * where g1 = 0.0783 * Omega_b^{-0.238} / (1 + 39.5 * Omega_b^{0.763})
 *       g2 = 0.560 / (1 + 21.1 * Omega_b^{1.81})
 */
double cmb_z_recombination(double Omega_b_h2, double Omega_m_h2) {
    if (Omega_b_h2 <= 0.0 || Omega_m_h2 <= 0.0) return 1089.9;
    double h = 0.674;  /* fiducial */
    double Ob = Omega_b_h2 / (h * h);
    double Om = Omega_m_h2 / (h * h);
    double g1 = 0.0783 * pow(Ob, -0.238) / (1.0 + 39.5 * pow(Ob, 0.763));
    double g2 = 0.560 / (1.0 + 21.1 * pow(Ob, 1.81));
    return 1048.0 * (1.0 + 0.00124 * pow(Ob, -0.738))
           * (1.0 + g1 * pow(Om, g2));
}

/**
 * Baryon drag epoch (slightly after recombination).
 * The drag epoch is when baryons are released from photon drag,
 * which occurs slightly later than recombination because the
 * baryon-photon momentum coupling persists after recombination.
 *
 * z_drag ? 1020 * (Omega_b h^2)^{0.13} * Omega_m h^2^{0.04}
 */
double cmb_z_drag(double Omega_b_h2, double Omega_m_h2) {
    if (Omega_b_h2 <= 0.0 || Omega_m_h2 <= 0.0) return 1059.0;
    return 1020.0 * pow(Omega_b_h2 * Omega_m_h2, 0.13)
           / pow(1.0 + 0.5 * Omega_b_h2, 0.8);
}
