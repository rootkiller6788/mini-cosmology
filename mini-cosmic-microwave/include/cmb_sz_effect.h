/* mini-cosmic-microwave/include/cmb_sz_effect.h */
#ifndef CMB_SZ_EFFECT_H
#define CMB_SZ_EFFECT_H
#include "cmb_blackbody.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    double y_compton;
    double optical_depth_tau;
    double electron_temp_keV;
    double electron_density_cm3;
    double peculiar_velocity_kms;
    double angular_size_arcmin;
    double redshift;
    double mass_Msun;
} CMBSZCluster;  /* Galaxy cluster SZ params */

typedef struct {
    double delta_T_uK;
    double delta_I_Jy_sr;
    double y_parameter;
    double tau_optical;
    int sz_type;
    char cluster_name[32];
} CMBSZSignal;  /* SZ signal in band */

typedef struct {
    double delta_T_classical;
    double delta_T_relativistic;
    double correction_factor;
    int expansion_order;
    double electron_temp_keV;
} CMBRelativisticSZ;  /* Relativistic tSZ corrections */

typedef struct {
    int l_min;
    int l_max;
    double* C_l_yy;
    double* C_l_yy_err;
    double sigma8_y;
    double mean_y;
} CMBSZPowerSpectrum;  /* SZ power spectrum */

/* tSZ: DeltaT/T0=y*(x*coth(x/2)-4) */
double cmb_sz_thermal_delta_T(double nu_Hz,double T_e_K,double tau);

/* tSZ intensity change */
double cmb_sz_thermal_delta_I(double nu_Hz,double T_e_K,double tau);

/* kSZ: DeltaT/T0=-tau*v_pec/c */
double cmb_sz_kinetic_delta_T(double tau,double v_pec_kms);

/* y=int(kT_e/m_ec^2)*n_e*sigma_T dl */
double cmb_sz_compton_y(double n_e_cm3,double T_e_keV,double L_Mpc);

/* tau=int n_e*sigma_T dl */
double cmb_sz_optical_depth(double n_e_cm3,double L_Mpc);

/* tSZ null frequency x=3.83 */
double cmb_sz_null_frequency(double T_CMB_K);

/* Relativistic tSZ correction (Itoh+1998) */
double cmb_sz_relativistic_correction(double nu_Hz,double T_e_keV,double tau,int order);

/* Full SZ signal from cluster */
CMBSZSignal cmb_sz_cluster_signal(const CMBSZCluster*cluster,double nu_Hz);

/* C_l^{yy} from halo model */
CMBSZPowerSpectrum cmb_sz_power_spectrum(int l_max,double sigma_8);

/* tSZ spectral fn f(x)=x*coth(x/2)-4 */
double cmb_sz_spectral_function(double x);

/* DeltaT_RJ/T0=-2*y in RJ */
double cmb_sz_rj_brightness(double nu_Hz,double y);

#ifdef __cplusplus
}
#endif
#endif