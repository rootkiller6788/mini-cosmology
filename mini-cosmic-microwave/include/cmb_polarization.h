/* mini-cosmic-microwave/include/cmb_polarization.h */
#ifndef CMB_POLARIZATION_H
#define CMB_POLARIZATION_H
#include "cmb_blackbody.h"
#include "cmb_anisotropy.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    double Intensity;
    double Q;
    double U;
    double V;
    double P;
    double polarization_angle;
} CMBStokesParameters;  /* Stokes I,Q,U,V for CMB polarization */

typedef struct {
    int l_min;
    int l_max;
    double* C_l_EE;
    double* C_l_TE;
    double* a_lm_E_real;
    double* a_lm_E_imag;
} CMBEPolarization;  /* E-mode polarization (gradient/curl-free) */

typedef struct {
    int l_min;
    int l_max;
    double* C_l_BB;
    double* C_l_BB_lensing;
    double* C_l_BB_primordial;
    double tensor_to_scalar_ratio_r;
} CMBBPolarization;  /* B-mode polarization (primordial GW + lensing) */

typedef struct {
    double rotation_angle_deg;
    double rotation_angle_rad;
    int is_anomalous;
    double chi_squared;
} CMBPolarizationRotation;  /* Faraday rotation / cosmic birefringence */

/* Compute P and angle from Q,U */
CMBStokesParameters cmb_stokes_from_Q_U(double Intensity,double Q,double U);

/* Spin-2 E/B decomposition */
void cmb_E_B_decomposition(int l,const double*a2,const double*a_2,double*E,double*B);

/* EE power spectrum O(l_max) */
CMBEPolarization cmb_C_l_EE_compute(int l_max,double r);

/* BB from tensor modes O(1) */
double cmb_C_l_BB_primordial(int l,double r,double n_t);

/* BB from lensing conversion O(1) */
double cmb_C_l_BB_lensing(int l);

/* TE cross-correlation O(1) */
double cmb_C_l_TE_cross(int l);

/* P/I polarization fraction */
double cmb_polarization_fraction(double Intensity,double Q,double U);

/* Faraday rotation measure */
double cmb_rotation_measure(double ne_cm3,double B_parallel_uG,double L_pc);

/* Rotation = RM*lambda^2 */
double cmb_polarization_angle_rotation(double RM,double lambda_m);

/* Quadratic estimator for E modes */
double cmb_quadratic_estimator_E(int l,const double*T_map,const double*Q_map,const double*U_map,int n_pix);

/* Quadratic estimator for B modes */
double cmb_quadratic_estimator_B(int l,const double*T_map,const double*Q_map,const double*U_map,int n_pix);

/* BB = r*BB_primordial + A_lens*BB_lensing */
CMBBPolarization cmb_lensing_B_template(int l_max,double r,double A_lens);

#ifdef __cplusplus
}
#endif
#endif