/* mini-cosmic-microwave/include/cmb_lensing.h */
#ifndef CMB_LENSING_H
#define CMB_LENSING_H
#include "cmb_blackbody.h"
#include "cmb_anisotropy.h"
#include "cmb_polarization.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    int l_min;
    int l_max;
    double* C_l_phiphi;
    double* phi_lm_real;
    double* phi_lm_imag;
    double rms_deflection_arcmin;
} CMBLensingPotential;  /* CMB lensing potential phi(n) */

typedef struct {
    int l_min;
    int l_max;
    double* C_l_kappakappa;
    double* kappa_map;
    int n_pix;
    double mean_kappa;
} CMBLensingConvergence;  /* Lensing convergence kappa = 1/2*Delta phi */

typedef struct {
    double alpha_ra_arcmin;
    double alpha_dec_arcmin;
    double alpha_mag_arcmin;
    double gradient_phi_ra;
    double gradient_phi_dec;
} CMBDeflectionAngle;  /* Deflection angle alpha = grad phi */

typedef struct {
    int n_pix;
    double* T_lensed;
    double* Q_lensed;
    double* U_lensed;
    double* T_unlensed;
    double* Q_unlensed;
    double* U_unlensed;
    double rms_deflection;
} CMBLensedCMB;  /* Lensed CMB temperature and polarization */

/* C_l^{phi phi} O(l_max) */
CMBLensingPotential cmb_lensing_potential_spectrum(int l_max);

/* C_l^{kappa kappa} = l(l+1)*C_l^{phi phi}/4 */
CMBLensingConvergence cmb_lensing_convergence_spectrum(int l_max);

/* RMS deflection angle ~2.7 arcmin */
double cmb_lensing_deflection_rms(int l_max);

/* BB = r*BB_prim + A_lens*BB_lens */
CMBBPolarization cmb_lensing_B_template(int l,double r,double A_lens);

/* Lens a CMB map O(n_pix) */
CMBLensedCMB cmb_lens_map(const CMBTemperatureMap*unlensed,const CMBLensingPotential*phi);

/* Lensing kernel W(z,z_s) */
double cmb_lensing_kernel(double z,double z_s);

/* Quadratic estimator for phi */
CMBLensingPotential cmb_lensing_quadratic_estimator(const CMBTemperatureMap*T,int l_max);

/* N0 bias from C_l^TT+C_l^EE */
double cmb_lensing_bias_N0(int l);

/* Delensed B modes */
CMBBPolarization cmb_delensed_B_modes(int l_max,double r,const CMBLensingPotential*phi);

#ifdef __cplusplus
}
#endif
#endif