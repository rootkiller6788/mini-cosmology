/* mini-cosmic-microwave/include/cmb_recombination.h */
#ifndef CMB_RECOMBINATION_H
#define CMB_RECOMBINATION_H
#include "cmb_blackbody.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    int n_z;
    double* z;
    double* X_e;
    double* tau;
    double* visibility;
    double z_rec;
    double z_drag;
    double tau_reion;
    double z_reion;
} CMBRecombinationHistory;  /* Hydrogen recombination history X_e(z) */

typedef struct {
    double z;
    double X_e;
    double X_HII;
    double X_HeII;
    double X_HeIII;
    double tau_sofar;
    double g_visibility;
    double dtau_dz;
} CMBIonizationState;  /* Ionization state at given z */

typedef struct {
    int n_z;
    double* z;
    double* g;
    double* tau;
    double z_peak;
    double dz_fwhm;
    double g_peak;
} CMBVisibilityFunction;  /* Visibility g(z)=dtau/dz*exp(-tau) */

typedef struct {
    double z_reion;
    double dz_reion;
    double tau_reion;
    double X_e_reion;
    double z_reion_start;
    double z_reion_end;
} CMBCosmicReionization;  /* Reionization model parameters */

/* Saha ionization fraction O(1) */
double cmb_saha_equation(double z);

/* Peebles (1968) recombination O(1) */
double cmb_peebles_recombination(double z,double omega_b,double omega_m,double H0);

/* Full recombination history O(n_z) */
CMBRecombinationHistory cmb_recombination_history(int n_z,double z_min,double z_max,double omega_b,double omega_m,double H0);

/* g(z)=-dtau/dz*exp(-tau) O(n_z) */
CMBVisibilityFunction cmb_visibility_function(const CMBRecombinationHistory*rec);

/* tau(z) from electron scattering */
double cmb_optical_depth_to_z(double z,const CMBRecombinationHistory*rec);

/* z_rec where X_e=0.5 */
double cmb_recombination_redshift(const CMBRecombinationHistory*rec);

/* z_drag for baryon drag */
double cmb_drag_redshift(const CMBRecombinationHistory*rec);

/* Reionization model */
CMBCosmicReionization cmb_reionization_history(double z_reion,double dz_reion,double tau_reion);

/* tau from reionization */
double cmb_optical_depth_reionization(double z_reion,double dz_reion);

/* HeI->HeII recombination */
double cmb_helium_recombination(double z,int helium_model);

/* Ionization at single redshift */
CMBIonizationState cmb_ionization_state(double z,const CMBRecombinationHistory*rec);

/* Peebles C factor for recombination rate */
double cmb_peebles_c_factor(double T);

#ifdef __cplusplus
}
#endif
#endif