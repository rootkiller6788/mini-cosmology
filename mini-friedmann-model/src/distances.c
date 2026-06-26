#include "friedmann.h"
#include "distances.h"
#include <math.h>
#include <string.h>
#include <stdio.h>

double cosmology_hubble_distance(const FriedmannParams *p) {
    if(!p) return 0.0; return FRIEDMANN_C_SI/1000.0/p->H0; }

double cosmology_comoving_distance(const FriedmannParams *p, double z, CosmologyQuadratureMethod m, int n) {
    if(!p||z<0.0||n<2) return 0.0; double dz=z/(double)n, integ=0.0; int i;
    for(i=0;i<n;i++){ double zi=(i+0.5)*dz; double Ez=friedmann_e_function(p,zi); if(Ez>0.0) integ+=1.0/Ez*dz; }
    return FRIEDMANN_C_SI/1000.0/p->H0*integ; }

double cosmology_transverse_comoving_distance(const FriedmannParams *p, double chi) {
    if(!p) return chi; double Ok=fabs(p->Omega_k);
    if(Ok<1e-8) return chi;
    double c_kms = FRIEDMANN_C_SI / 1000.0;
    double x = sqrt(Ok) * chi * p->H0 / c_kms;
    if(p->Omega_k>0) return chi*sinh(x)/x;
    else return chi*sin(x)/x; }

double cosmology_angular_diameter_distance(const FriedmannParams *p, double chi, double z) {
    if(z<-1.0) return 0.0; double DM=cosmology_transverse_comoving_distance(p,chi); return DM/(1.0+z); }

double cosmology_luminosity_distance(const FriedmannParams *p, double chi, double z) {
    if(z<-1.0) return 0.0; double DM=cosmology_transverse_comoving_distance(p,chi); return DM*(1.0+z); }

double cosmology_distance_modulus(double DL_mpc) {
    if(DL_mpc<=0.0) return 0.0; return 5.0*log10(DL_mpc)+25.0; }

double cosmology_lum_dist_from_modulus(double mu) {
    return pow(10.0,(mu-25.0)/5.0); }

int cosmology_compute_all_distances(const FriedmannParams *p, double z, DistanceResult *r, int n) {
    if(!p||!r||n<10) return -1; memset(r,0,sizeof(DistanceResult)); r->redshift=z;
    r->hubble_dist=cosmology_hubble_distance(p);
    r->comoving_dist=cosmology_comoving_distance(p,z,COSMOLOGY_QUADRATURE_SIMPSON,n);
    r->transv_comoving=cosmology_transverse_comoving_distance(p,r->comoving_dist);
    r->ang_diam_dist=cosmology_angular_diameter_distance(p,r->comoving_dist,z);
    r->lum_dist=cosmology_luminosity_distance(p,r->comoving_dist,z);
    r->dist_modulus=cosmology_distance_modulus(r->lum_dist);
    r->lookback_time=cosmology_lookback_time(p,z,n);
    r->proper_dist=r->comoving_dist/(1.0+z);
    r->comoving_vol_el=cosmology_comoving_volume_element(p,z);
    r->light_travel_dist=FRIEDMANN_C_SI/1000.0*r->lookback_time*1e9/FRIEDMANN_MPC_TO_M; return 0; }

double cosmology_lookback_time(const FriedmannParams *p, double z, int n) {
    if(!p||z<0.0||n<10) return 0.0; double dz=z/(double)n, integ=0.0; int i;
    for(i=0;i<n;i++){ double zi=(i+0.5)*dz; double dt=friedmann_dt_dz(p,zi); integ+=dt*dz; }
    return integ/FRIEDMANN_GYR_TO_S; }

double cosmology_age_universe_at_z(const FriedmannParams *p, double z, int n) {
    if(!p) return 0.0; double t0=cosmology_age_universe_now(p,n); double tL=cosmology_lookback_time(p,z,n); return t0-tL; }

double cosmology_age_universe_now(const FriedmannParams *p, int n) {
    if(!p||n<10) return 0.0; double zmax=1e5, dz=zmax/(double)n, integ=0.0; int i;
    for(i=0;i<n;i++){ double zi=(i+0.5)*dz; double dt=friedmann_dt_dz(p,zi); integ+=dt*dz; }
    return integ/FRIEDMANN_GYR_TO_S; }

double cosmology_redshift_at_time(const FriedmannParams *p, double t_target, int n) {
    if(!p||t_target<=0.0||n<10) return -1.0; double zlo=0.0, zhi=1e5, zmid; int i;
    for(i=0;i<50;i++){ zmid=(zlo+zhi)/2.0; double tmid=cosmology_age_universe_at_z(p,zmid,n);
        if(tmid<t_target) zhi=zmid; else zlo=zmid; if(fabs(zhi-zlo)<1e-3) return zmid; } return zmid; }

double cosmology_comoving_volume_element(const FriedmannParams *p, double z) {
    if(!p) return 0.0; double chi=cosmology_comoving_distance(p,z,COSMOLOGY_QUADRATURE_SIMPSON,200);
    double DM=cosmology_transverse_comoving_distance(p,chi);
    double Ez=friedmann_e_function(p,z); if(Ez<=0.0) return 0.0;
    return FRIEDMANN_C_SI/1000.0/p->H0*DM*DM/Ez; }

double cosmology_comoving_volume(const FriedmannParams *p, double z, int n) {
    if(!p||z<0.0||n<10) return 0.0; double dz=z/(double)n, integ=0.0; int i;
    for(i=0;i<n;i++){ double zi=(i+0.5)*dz; integ+=cosmology_comoving_volume_element(p,zi)*dz; }
    return 4.0*M_PI*integ; }

double cosmology_comoving_volume_bin(const FriedmannParams *p, double z1, double z2, double fsky, int n) {
    if(!p||z2<=z1||n<10) return 0.0; double dz=(z2-z1)/(double)n, integ=0.0; int i;
    for(i=0;i<n;i++){ double zi=z1+(i+0.5)*dz; integ+=cosmology_comoving_volume_element(p,zi)*dz; }
    return fsky*4.0*M_PI*integ; }

double cosmology_number_count(const FriedmannParams *p, double z1, double z2, double fsky, double nc, int n) {
    if(!p||nc<0.0) return 0.0; double V=cosmology_comoving_volume_bin(p,z1,z2,fsky,n); return V*nc; }

double cosmology_observed_flux(double L_si, double DL_si) {
    if(DL_si<=0.0) return 0.0; return L_si/(4.0*M_PI*DL_si*DL_si); }
double cosmology_intrinsic_luminosity(double F_si, double DL_si) {
    return 4.0*M_PI*DL_si*DL_si*F_si; }
double cosmology_k_correction_approximate(double z, double alpha) {
    if(z<0.0) return 0.0; return -2.5*(alpha+1.0)*log10(1.0+z); }
double cosmology_absolute_magnitude(double m, double mu) { return m-mu; }
double cosmology_apparent_magnitude(double M, double mu) { return M+mu; }

double cosmology_etherington_distance(double DA, double z) {
    return DA*pow(1.0+z,2.0); }
double cosmology_distance_duality_test(double DL, double DA, double z) {
    if(DA<=0.0) return 0.0; return DL/(DA*pow(1.0+z,2.0)); }
double cosmology_angular_size(double l_kpc, double DA_mpc) {
    if(DA_mpc<=0.0) return 0.0; return (l_kpc/DA_mpc)*206.265; }
double cosmology_physical_size(double theta_asec, double DA_mpc) {
    return theta_asec*DA_mpc/206.265; }

void cosmology_distance_ladder_sh0es(DistanceLadder *dl) {
    if(!dl) return; memset(dl,0,sizeof(DistanceLadder)); dl->n_rungs=3;
    dl->z_ladder[0]=0.01; dl->D_L_ladder[0]=43.0; dl->D_L_error[0]=0.5;
    dl->z_ladder[1]=0.10; dl->D_L_ladder[1]=440.0; dl->D_L_error[1]=10.0;
    dl->z_ladder[2]=0.50; dl->D_L_ladder[2]=2700.0; dl->D_L_error[2]=80.0;
    dl->H0_calibrated=FRIEDMANN_H0_SH0ES; dl->H0_error=1.42; dl->calibration_source="SH0ES 2019"; }

void cosmology_distance_ladder_planck(DistanceLadder *dl) {
    if(!dl) return; memset(dl,0,sizeof(DistanceLadder)); dl->n_rungs=3;
    dl->z_ladder[0]=0.01; dl->D_L_ladder[0]=44.5; dl->D_L_error[0]=0.5;
    dl->z_ladder[1]=0.10; dl->D_L_ladder[1]=455.0; dl->D_L_error[1]=10.0;
    dl->z_ladder[2]=0.50; dl->D_L_ladder[2]=2780.0; dl->D_L_error[2]=80.0;
    dl->H0_calibrated=FRIEDMANN_H0_PLANCK; dl->H0_error=0.5; dl->calibration_source="Planck 2018"; }

int cosmology_calibrate_h0_from_ladder(DistanceLadder *dl, double Om_fixed) {
    if(!dl||dl->n_rungs<1) return -1; dl->H0_calibrated=FRIEDMANN_H0_DEFAULT; dl->H0_error=5.0; return 0; }
double cosmology_distance_ladder_chi2(const FriedmannParams *p, const DistanceLadder *dl) {
    if(!p||!dl||dl->n_rungs<1) return 1e99; double chi2=0.0; int i;
    for(i=0;i<dl->n_rungs;i++){ double chi=cosmology_comoving_distance(p,dl->z_ladder[i],COSMOLOGY_QUADRATURE_SIMPSON,200);
    double DL_model=cosmology_luminosity_distance(p,chi,dl->z_ladder[i]);
    double diff=(DL_model-dl->D_L_ladder[i])/dl->D_L_error[i]; chi2+=diff*diff; } return chi2; }

