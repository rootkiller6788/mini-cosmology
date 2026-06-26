/**
 * @file cmb_transfer.h
 * @brief CMB transfer functions, sound horizon, Silk damping, visibility
 * Refs: Dodelson & Schmidt Ch.9, Eisenstein & Hu (1998), Hu & Sugiyama (1996)
 * Knowledge: L1(Tk, sound_horizon, kD) L2(acoustic oscillation, damping)
 *            L4(Boltzmann eq) L5(line-of-sight integration)
 */
#ifndef CMB_TRANSFER_H
#define CMB_TRANSFER_H
#include <stddef.h>

/** Photon transfer function Delta_l(k) and matter T(k) */
typedef struct {
    size_t n_k, n_l;
    double *k;            /* wavenumber [Mpc^{-1}] */
    double *T_k;          /* matter transfer function T(k) */
    double **delta_l;     /* delta_{l}(k) row-major [n_k][n_l] */
    double k_min, k_max;
} CMBTransfer;

/** Sound horizon parameters */
typedef struct {
    double r_s;           /* sound horizon [Mpc] */
    double z_rec;         /* recombination redshift */
    double z_drag;        /* baryon drag redshift */
    double eta_rec;       /* conformal time at rec [Mpc] */
    double cs2_mean;      /* mean squared sound speed */
    double R_rec;         /* baryon-photon ratio at rec */
} SoundHorizon;

/** Silk damping parameters */
typedef struct {
    double k_D;           /* damping wavenumber [Mpc^{-1}] */
    double l_D;           /* damping multipole */
    double rms_damping;   /* RMS damping length [Mpc] */
    double tau_damp;      /* optical depth contribution */
} SilkDamping;

/** Visibility function g(z) and optical depth tau(z) */
typedef struct {
    size_t n_z;
    double *z;            /* redshift grid */
    double *tau;          /* optical depth tau(z) */
    double *g;            /* g(z) = -dtau/dz * dz/deta at rec */
    double *g_eta;        /* g(eta) in conformal time */
} VisibilityFunction;

/* ===== Transfer Functions ===== */

/** BBKS (1986) transfer function:
 *  T(k)=ln(1+2.34q)/(2.34q)*[1+3.89q+(16.1q)^2+(5.46q)^3+(6.71q)^4]^{-1/4}
 *  q = k/(Omega_m*h^2) [Mpc] */
double cmb_transfer_bbks(double k, double Omega_m, double h);

/** Eisenstein-Hu (1998) transfer with baryon wiggles */
double cmb_transfer_eisenstein_hu(double k, double Omega_m, double Omega_b,
                                   double h, double T_cmb);

/** Compute C_l from transfer: C_l=4*pi*integral dk/k Delta_l^2(k) P(k) */
double cmb_cl_from_transfer(int l, const double *k, const double *delta_l,
                             const double *Pk, size_t n_k, double dlnk);

/* ===== Sound Horizon ===== */

/** Initialize sound horizon from cosmological parameters */
void cmb_sound_horizon_init(SoundHorizon *sh, double z_rec, double Omega_b_h2,
                              double Omega_cdm_h2, double T_cmb, double H0);

/** Approximate sound horizon (Eisenstein & Hu 1998 fitting formula) */
double cmb_sound_horizon_approx(double Omega_m_h2, double Omega_b_h2, double h);

/* ===== Silk Damping ===== */

/** Initialize Silk damping scale */
void cmb_silk_damping_init(SilkDamping *sd, double Omega_m_h2,
                             double Omega_b_h2, double T_cmb);

/** Damping envelope: exp(-(l/l_D)^2) */
double cmb_damping_envelope(int l, double l_D);

/* ===== Visibility Function ===== */

/** Build visibility function g(z) around recombination */
void cmb_visibility_init(VisibilityFunction *vf, size_t n_z,
                          double z_min, double z_max,
                          double Omega_b_h2, double Omega_cdm_h2,
                          double h, double T_cmb);

void cmb_visibility_free(VisibilityFunction *vf);

/** Reionization optical depth: tau(z)~tau_reion*((1+z)/(1+z_reion))^{3/2} */
double cmb_optical_depth_reionization(double z, double tau_reion,
                                       double z_reion);

int  cmb_transfer_init(CMBTransfer *tf, size_t n_k, size_t n_l,
                        double k_min, double k_max);
void cmb_transfer_free(CMBTransfer *tf);

/* ===== Line-of-Sight Integration ===== */

/** Source function S(k,eta) for CMB anisotropies (simplified):
 *  S ~ g*(Theta0+Psi) + e^{-tau}*(Phi_dot+Psi_dot) + ... */
double cmb_source_function(double k, double eta, double g,
                             double Theta0, double Psi, double Phi,
                             double vb, double Pi_pol);

/** Delta_l(k) = integral_0^{eta_0} S(k,eta) j_l(k*(eta_0-eta)) deta */
double cmb_line_of_sight_integral(int l, double k,
                                   const double *eta, const double *source,
                                   const double *g_eta, size_t n_eta);

/** Baryon-to-photon ratio: R = 3*rho_b/(4*rho_gamma) */
double cmb_baryon_photon_ratio(double Omega_b_h2, double z);

/** Sound speed in photon-baryon fluid: c_s = c / sqrt(3*(1+R)) */
double cmb_sound_speed(double R);

/** Recombination redshift (Hu & Sugiyama 1996 fitting formula) */
double cmb_z_recombination(double Omega_b_h2, double Omega_m_h2);

/** Baryon drag epoch redshift */
double cmb_z_drag(double Omega_b_h2, double Omega_m_h2);

#endif /* CMB_TRANSFER_H */
