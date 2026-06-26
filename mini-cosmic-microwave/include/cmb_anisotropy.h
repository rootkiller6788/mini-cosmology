/* mini-cosmic-microwave/include/cmb_anisotropy.h
 * CMB Temperature Anisotropies
 * Ref: Dodelson&Schmidt(2020), Hu&Dodelson(2002)
 * L1:6structs L2:aniso+SW+acoustic+Silk L3:Y_lm,Legendre,C_l
 * L4:SW+Doppler+ISW L5:C_l+Limber L6:TT spectrum,peaks
 */
#ifndef CMB_ANISOTROPY_H
#define CMB_ANISOTROPY_H
#include "cmb_blackbody.h"
#include <math.h>
#include <complex.h>
#ifdef I
#undef I
#endif
#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    int n_pix;
    int n_side;
    double* delta_T_over_T;
    double* theta_rad;
    double* phi_rad;
    double noise_rms;
    double fwhm_arcmin;
} CMBTemperatureMap;  /* Pixelized CMB sky T=T0(1+Theta) */

typedef struct {
    int l_min;
    int l_max;
    double* C_l_TT;
    double* C_l_TT_err;
    double* l_values;
    char spectrum_type[32];
} CMBAngularPowerSpectrum;  /* C_l^TT spectrum */

typedef struct {
    int l;
    int n_k;
    double* k_Mpc;
    double* Delta_l;
    double* Delta_l_ISW;
    double* Delta_l_SW;
    double* Delta_l_Doppler;
} CMBTransferFunction;  /* Radiation transfer Delta_l(k) */

typedef struct {
    double sw_amplitude;
    double isw_amplitude;
    double doppler_amplitude;
    double sw_contribution_l10;
    double isw_contribution_l10;
} CMBSachsWolfe;  /* SW effect components */

typedef struct {
    int n_peaks;
    int* peak_l;
    double* peak_C_l;
    double* peak_height_uK2;
    double sound_horizon_Mpc;
    double angular_diameter_distance_Mpc;
} CMBAcousticPeaks;  /* Acoustic peak parameters */

typedef struct {
    double damping_scale_Mpc;
    double damping_multipole_l_D;
    double photon_diffusion_length_Mpc;
    double optical_depth_at_recombination;
} CMBSilkDamping;  /* Silk damping parameters */

/* P_l(x) via recurrence O(l) */
double cmb_legendre_polynomial(int l, double x);

/* P_l^m(x) O(l+m) */
double cmb_legendre_associated(int l, int m, double x);

/* Y_lm(theta,phi) */
void cmb_spherical_harmonic(int l,int m,double theta,double phi,double*re,double*im);

/* C_l=sum|a_lm|^2/(2l+1) */
double cmb_C_l_from_alm(int l,const double*alm_re,const double*alm_im);

/* SW: DeltaT/T=-Phi/3 */
double cmb_sachs_wolfe_temperature(double Phi);

/* ISW integral */
double cmb_isw_contribution(double z,double dPhi_dz);

/* Doppler: n*v_b */
double cmb_doppler_contribution(double v_b);

/* r_s at recombination */
double cmb_sound_horizon_at_recombination(void);

/* d_A to LSS */
double cmb_angular_diameter_distance_LSS(void);

/* C_l=(2/pi)int k^2 P_R|Delta_l|^2 */
double cmb_C_l_TT_compute(int l,int nk,const double*k,const double*PR,const double*Dl);

/* exp(-(l/lD)^1.2) */
double cmb_silk_damping_envelope(int l,double lD);

/* Limber LOS integration */
double cmb_los_integration_C_l(int l,int nz,const double*z,const double*W,const double*Pk);

/* sqrt(l(l+1)C_l/2pi) in uK */
double cmb_primary_anisotropy_uK(int l);

/* C_l^TT for l=2..l_max */
CMBAngularPowerSpectrum cmb_power_spectrum_TT(int l_max);

/* SW plateau amplitude */
double cmb_sw_plateau_amplitude(void);

/* Peak extraction */
CMBAcousticPeaks cmb_find_acoustic_peaks(const CMBAngularPowerSpectrum*cl);

/* Silk damping params */
CMBSilkDamping cmb_silk_damping_compute(double ob,double oc,double H0,double z_re);

/* Delta_l(k) transfer function */
CMBTransferFunction cmb_transfer_function(int l,int nk,const double*k);

/* RMS T in beam-smoothed map */
double cmb_theta_rms_arcmin(double fwhm);

/* Simulate Gaussian CMB map */
CMBTemperatureMap cmb_map_simulate_gaussian(int nside,const CMBAngularPowerSpectrum*cl);

#ifdef __cplusplus
}
#endif
#endif