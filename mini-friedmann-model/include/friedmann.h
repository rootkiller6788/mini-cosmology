/**
 * @file friedmann.h
 * @brief Core Friedmann equations - the backbone of modern cosmology
 *
 * Reference: Dodelson & Schmidt, Modern Cosmology (2020), Ch. 2
 *            Weinberg, Cosmology (2008), Ch. 1
 *            Peebles, Principles of Physical Cosmology (1993)
 *
 * Knowledge Map:
 *   L1 - Definitions: FriedmannParams, ScaleFactor, HubbleParam, EoSParam
 *   L2 - Core Concepts: expansion, redshift, Hubble law, critical density
 *   L3 - Math Struct: FLRW metric (implicit), ODE system
 *   L4 - Fundamental Laws: Friedmann eq. (1) & (2), conservation eq.
 *   L6 - Canonical Systems: LCDM, EdS, Milne, radiation-dom.
 */

#ifndef FRIEDMANN_H
#define FRIEDMANN_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ========================================================================
 * SECTION 1 - Physical Constants (CODATA 2022 / Planck 2018)
 * ======================================================================== */

#define FRIEDMANN_C_SI         2.99792458e8
#define FRIEDMANN_G_SI         6.67430e-11
#define FRIEDMANN_H0_PLANCK    67.4
#define FRIEDMANN_H0_SH0ES     74.03
#define FRIEDMANN_H0_DEFAULT   70.0
#define FRIEDMANN_LITTLE_H     0.70
#define FRIEDMANN_TCMB0        2.7255
#define FRIEDMANN_PC_TO_M      3.085677581e16
#define FRIEDMANN_MPC_TO_M     3.085677581e22
#define FRIEDMANN_YR_TO_S      3.15576e7
#define FRIEDMANN_GYR_TO_S     3.15576e16
#define FRIEDMANN_DEG_TO_RAD   0.017453292519943295
#define FRIEDMANN_ARCMIN_TO_RAD 2.908882086657216e-4
#define FRIEDMANN_ARCSEC_TO_RAD 4.84813681109536e-6
#define FRIEDMANN_SIGMA_SB     5.670374419e-8
#define FRIEDMANN_MPL_RED_GEV  2.435e18
#define FRIEDMANN_MPL_GEV      1.221e19
#define FRIEDMANN_KB_SI        1.380649e-23
#define FRIEDMANN_ME_SI        9.1093837015e-31
#define FRIEDMANN_MP_SI        1.67262192369e-27
#define FRIEDMANN_RADIATION_A  7.5657e-16
#define FRIEDMANN_SIGMA_T      6.6524587321e-29

/* ========================================================================
 * SECTION 2 - Enumeration Types
 * ======================================================================== */

typedef enum {
    FRIEDMANN_COMPONENT_MATTER        = 0,
    FRIEDMANN_COMPONENT_RADIATION     = 1,
    FRIEDMANN_COMPONENT_LAMBDA        = 2,
    FRIEDMANN_COMPONENT_CURVATURE     = 3,
    FRIEDMANN_COMPONENT_DARK_ENERGY_W = 4,
    FRIEDMANN_COMPONENT_NEUTRINO      = 5,
    FRIEDMANN_COMPONENT_COUNT         = 6
} FriedmannComponent;

typedef enum {
    FRIEDMANN_CURVATURE_CLOSED =  1,
    FRIEDMANN_CURVATURE_FLAT   =  0,
    FRIEDMANN_CURVATURE_OPEN   = -1
} FriedmannCurvature;

typedef enum {
    FRIEDMANN_MODEL_LCDM,
    FRIEDMANN_MODEL_EINSTEIN_DE_SITTER,
    FRIEDMANN_MODEL_MILNE,
    FRIEDMANN_MODEL_DE_SITTER,
    FRIEDMANN_MODEL_RADIATION_ONLY,
    FRIEDMANN_MODEL_OPEN_MATTER,
    FRIEDMANN_MODEL_CLOSED_MATTER,
    FRIEDMANN_MODEL_WCDM,
    FRIEDMANN_MODEL_CUSTOM
} FriedmannModelType;

typedef enum {
    FRIEDMANN_INTEGRATOR_RK4,
    FRIEDMANN_INTEGRATOR_RK45,
    FRIEDMANN_INTEGRATOR_EULER,
    FRIEDMANN_INTEGRATOR_VERLET,
    FRIEDMANN_INTEGRATOR_SIMPSON,
    FRIEDMANN_INTEGRATOR_ROMBERG
} FriedmannIntegrationMethod;

/* ========================================================================
 * SECTION 3 - Core Data Structures (L1 Definitions)
 * ======================================================================== */

typedef struct {
    double H0;
    double Omega_m;
    double Omega_r;
    double Omega_L;
    double Omega_k;
    double w0;
    double wa;
    double T_cmb0;
    double N_eff;
    double Y_he;
} FriedmannParams;

typedef struct {
    double w0;
    double wa;
    double w_pivot;
    double a_pivot;
} FriedmannEoS;

typedef struct {
    double a;
    double a_dot;
    double a_ddot;
    double a_dddot;
    double t_cosmic;
    double eta;
} FriedmannScaleFactor;

typedef struct {
    double redshift;
    double H_z;
    double H_z_si;
    double E_z;
    double dH_dz;
    double t_hubble;
    double r_hubble;
} FriedmannHubbleData;

typedef struct {
    double rho_crit;
    double rho_m;
    double rho_r;
    double rho_L;
    double rho_total;
    double Omega_m_z;
    double Omega_r_z;
    double Omega_L_z;
    double Omega_k_z;
} FriedmannDensityData;

typedef struct {
    double redshift;
    double hubble_dist;
    double comoving_dist;
    double transv_comoving;
    double ang_diam_dist;
    double lum_dist;
    double dist_modulus;
    double lookback_time;
    double comoving_vol_el;
    double proper_dist;
} FriedmannDistances;

typedef struct {
    double q0;
    double j0;
    double s0;
    double l0;
    double H0;
} FriedmannCosmography;

typedef struct {
    double growth_factor_D;
    double growth_rate_f;
    double sigma_8;
    double f_sigma_8;
} FriedmannGrowthData;

/* ========================================================================
 * SECTION 4 - Core Friedmann Equation API (L4 Fundamental Laws)
 * ======================================================================== */

double friedmann_hubble(const FriedmannParams *params, double z);
double friedmann_e_function(const FriedmannParams *params, double z);
double friedmann_e2_function(const FriedmannParams *params, double z);
double friedmann_acceleration(const FriedmannParams *params, double z);
double friedmann_conservation_density(double rho_now, double w,
                                       double a_now, double a_then);
double friedmann_eos_cpl(double w0, double wa, double a);
double friedmann_effective_eos(const FriedmannParams *params, double z);
double friedmann_component_density_at_z(double rho_i0, double w_i, double z);

/* Hubble Law & Expansion (L2 Core Concepts) */

double friedmann_hubble_law_velocity(double distance_mpc, double H0);
double friedmann_redshift_from_scalefactor(double a);
double friedmann_scalefactor_from_redshift(double z);
double friedmann_dt_dz(const FriedmannParams *params, double z);
double friedmann_deta_da(const FriedmannParams *params, double a);
double friedmann_hubble_time(const FriedmannParams *params, double z);
double friedmann_hubble_radius(const FriedmannParams *params, double z);

/* Thermodynamic History */

double friedmann_cmb_temperature(const FriedmannParams *params, double z);
double friedmann_photon_energy_density(double T);
double friedmann_radiation_density_parameter(double Omega_gamma, double N_eff);
double friedmann_neutrino_temperature(double T_gamma);

/* Redshift Epochs & Transitions (L6 Canonical) */

double friedmann_equality_matter_radiation(const FriedmannParams *params);
double friedmann_transition_acceleration(const FriedmannParams *params);
double friedmann_equality_curvature_matter(const FriedmannParams *params);
double friedmann_equality_temperature_mr(const FriedmannParams *params);

/* Horizons (L3 Mathematical Structures) */

double friedmann_particle_horizon(const FriedmannParams *params,
                                   double a_lower, double a_upper);
double friedmann_event_horizon(const FriedmannParams *params, double a);
double friedmann_sound_horizon(const FriedmannParams *params,
                                double z_drag, double Omega_b);
double friedmann_baryon_photon_ratio(const FriedmannParams *params,
                                      double z, double Omega_b);

/* Parameter Validation & Utility */

int friedmann_validate_params(const FriedmannParams *params);
void friedmann_params_set_planck2018(FriedmannParams *params);
void friedmann_params_set_wmap9(FriedmannParams *params);
void friedmann_params_set_eds(FriedmannParams *params);
void friedmann_params_set_desitter(FriedmannParams *params);
void friedmann_params_set_milne(FriedmannParams *params);
void friedmann_params_set_radiation(FriedmannParams *params);
double friedmann_critical_density_si(double H_z_si);
double friedmann_hubble_to_si(double H_km_s_mpc);
double friedmann_hubble_from_si(double H_si);
int friedmann_compute_hubble_data(const FriedmannParams *params,
                                   double z, FriedmannHubbleData *data);
int friedmann_compute_density_data(const FriedmannParams *params,
                                    double z, FriedmannDensityData *data);
int friedmann_params_summary(const FriedmannParams *params,
                              char *output, size_t output_size);
int friedmann_compute_cosmography(const FriedmannParams *params,
                                   FriedmannCosmography *cosm);

#ifdef __cplusplus
}
#endif

#endif /* FRIEDMANN_H */