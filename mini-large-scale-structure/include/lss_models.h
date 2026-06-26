/**
 * @file lss_models.h
 * @brief Extended Cosmological Models: Distances, Times, BAO, Growth Index
 *
 * Reference: Dodelson & Schmidt (2020); Hogg (1999) astro-ph/9905116
 *            Wright (2006) PASP 118, 1711; Linder (2005) PRD 72, 043529
 */

#ifndef LSS_MODELS_H
#define LSS_MODELS_H

#include "lss_core.h"

/* === L1: Cosmic Time and Age ===
 * t(a) = (1/H0) integral_0^a da'/(a'E(a'))
 */
double lss_cosmic_time(const CosmologicalParameters *cp, double a);
double lss_age_of_universe(const CosmologicalParameters *cp);
double lss_lookback_time(const CosmologicalParameters *cp, double z);

/* === L1: Redshift-Distance Relations === */
double lss_transverse_comoving_distance(const CosmologicalParameters *cp, double z);
double lss_distance_modulus(const CosmologicalParameters *cp, double z);

/* === L2: Cosmic Inventory === */
double lss_Omega_m_at_a(const CosmologicalParameters *cp, double a);
double lss_Omega_L_at_a(const CosmologicalParameters *cp, double a);
double lss_z_eq(const CosmologicalParameters *cp);
double lss_z_acc(const CosmologicalParameters *cp);
double lss_compute_Omega_r(double T_cmb, double N_eff, double h);

/* === L3: BAO Scale ===
 * r_drag = sound horizon at drag epoch
 * D_V(z) = [z * D_M^2 * D_H]^{1/3}
 */
double lss_sound_horizon_drag(const CosmologicalParameters *cp);
double lss_bao_dilation_scale(const CosmologicalParameters *cp, double z, double r_d);
double lss_hubble_distance(const CosmologicalParameters *cp, double z);
double lss_dilation_volume(const CosmologicalParameters *cp, double z);

/* === L7: Alcock-Paczynski Test === */
double lss_alcock_paczynski_F(const CosmologicalParameters *cp, double z);
void lss_ap_distortion(const CosmologicalParameters *cp,
                       const CosmologicalParameters *cp_fid,
                       double z, double *alpha_perp, double *alpha_par);

/* === L3: Growth Index Parameterization ===
 * f(z) = Omega_m(z)^gamma
 */
double lss_growth_index(const CosmologicalParameters *cp);
double lss_growth_factor_gamma(const CosmologicalParameters *cp, double z, double gamma);

typedef struct {
    double z;
    double D_M;
    double D_H;
    double D_V;
    double r_drag;
    double alpha_par;
    double alpha_perp;
    double F_AP;
    double t_age;
} BAOMeasurement;

BAOMeasurement lss_bao_measurement_full(const CosmologicalParameters *cp, double z);

#endif /* LSS_MODELS_H */
