/* mini-cosmic-microwave/include/cmb_scattering.h */
#ifndef CMB_SCATTERING_H
#define CMB_SCATTERING_H
#include "cmb_blackbody.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    double sigma_T;
    double optical_depth;
    double polarization_fraction;
    double differential_cross_section;
    double cos_theta;
} CMBThomsonScattering;  /* Thomson scattering parameters */

typedef struct {
    double nu_initial_Hz;
    double nu_final_Hz;
    double energy_shift;
    double electron_gamma;
    double scattering_angle;
} CMBComptonScattering;  /* Compton scattering (photon-electron) */

typedef struct {
    double lambda_mfp_Mpc;
    double lambda_mfp_comoving_Mpc;
    double optical_depth_per_Mpc;
    double redshift;
    double X_e;
} CMBMeanFreePath;  /* Photon mean free path in cosmic plasma */

typedef struct {
    double cross_section;
    double nu_Hz;
    double lambda_m;
    int is_resonant;
} CMBRayleighScattering;  /* Rayleigh scattering limit (CMB + neutral H) */

/* sigma_T = 8*pi/3*(e^2/m_ec^2)^2 = 6.652e-29 m^2 */
double cmb_thomson_cross_section(void);

/* dsigma/dOmega = 3*sigma_T/16*pi*(1+cos^2 theta) */
double cmb_thomson_differential(double cos_theta);

/* Polarization fraction from Thomson scattering */
double cmb_thomson_polarization(double cos_theta);

/* Delta_nu/nu = (h*nu/m_ec^2)*(1-cos theta) */
double cmb_compton_wavelength_shift(double nu_Hz,double theta);

/* y = (kT_e/m_ec^2)*n_e*sigma_T*L */
double cmb_compton_y_parameter(double n_e,double T_e,double L);

/* tau = n_e*sigma_T*L */
double cmb_optical_depth(double n_e,double L);

/* Photon mfp in cosmic plasma */
CMBMeanFreePath cmb_photon_mean_free_path(double z,double X_e);

/* sigma_R = sigma_T*(lambda_Ly_alpha/lambda)^4 */
double cmb_rayleigh_cross_section(double lambda_m);

/* Compton scattering kernel for CMB */
double cmb_scattering_kernel_CMB(double nu_Hz,double T_e_K,double tau);

/* Kompaneets eq solution: Delta_n = y*g(x) */
double cmb_sz_kompaneets(double nu_Hz,double y);

#ifdef __cplusplus
}
#endif
#endif