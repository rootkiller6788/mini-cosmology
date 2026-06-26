#include "friedmann.h"
#include "cosmology_params.h"
#include <math.h>
#include <string.h>
#include <stdio.h>

double cosmology_omega_from_physical(double wh2, double H0) { return wh2/((H0/100.0)*(H0/100.0)); }
double cosmology_physical_from_omega(double Om, double H0) { return Om*(H0/100.0)*(H0/100.0); }
double cosmology_h_from_H0(double H0) { return H0/100.0; }
double cosmology_H0_from_h(double h) { return 100.0*h; }

void cosmology_convert_parameter_set(CosmologyParameterSet *ps, int to_omega) {
    if(!ps) return;
    if(to_omega) {
        double h=ps->H0/100.0; ps->Omega_b=ps->omega_b_h2/(h*h); ps->Omega_c=ps->omega_c_h2/(h*h);
        ps->Omega_m=ps->Omega_b+ps->Omega_c; }
    else {
        double h=ps->H0/100.0; ps->omega_b_h2=ps->Omega_b*h*h; ps->omega_c_h2=ps->Omega_c*h*h; } }


double cosmology_density_matter(const FriedmannParams *p, double z) {
    if(!p) return 0.0;
    double H0si=friedmann_hubble_to_si(p->H0);
    double rc=3.0*H0si*H0si/(8.0*M_PI*FRIEDMANN_G_SI);
    return rc*p->Omega_m*pow(1.0+z, 3.0); }

double cosmology_density_radiation(const FriedmannParams *p, double z) {
    if(!p) return 0.0;
    double H0si=friedmann_hubble_to_si(p->H0);
    double rc=3.0*H0si*H0si/(8.0*M_PI*FRIEDMANN_G_SI);
    return rc*p->Omega_r*pow(1.0+z, 4.0); }

double cosmology_density_curvature(const FriedmannParams *p, double z) {
    if(!p) return 0.0;
    double H0si=friedmann_hubble_to_si(p->H0);
    double rc=3.0*H0si*H0si/(8.0*M_PI*FRIEDMANN_G_SI);
    return rc*p->Omega_k*pow(1.0+z, 2.0); }

double cosmology_density_dark_energy(const FriedmannParams *p, double z) {
    if(!p) return 0.0;
    double H0si=friedmann_hubble_to_si(p->H0);
    double rc=3.0*H0si*H0si/(8.0*M_PI*FRIEDMANN_G_SI);
    if(p->wa!=0.0||p->w0!=-1.0) {
        double ex=3.0*(1.0+p->w0+p->wa), ar=-3.0*p->wa*z/(1.0+z);
        return rc*p->Omega_L*pow(1.0+z,ex)*exp(ar); }
    else return rc*p->Omega_L; }

double cosmology_density_total(const FriedmannParams *p, double z) {
    if(!p) return 0.0;
    return cosmology_density_matter(p,z)+cosmology_density_radiation(p,z)
         +cosmology_density_dark_energy(p,z)+cosmology_density_curvature(p,z); }

double cosmology_density_baryon(const FriedmannParams *p, double Obh2, double z) {
    if(!p) return 0.0; double Ob=Obh2/((p->H0/100.0)*(p->H0/100.0));
    double H0si=friedmann_hubble_to_si(p->H0);
    double rc=3.0*H0si*H0si/(8.0*M_PI*FRIEDMANN_G_SI);
    return rc*Ob*pow(1.0+z,3.0); }

double cosmology_density_cdm(const FriedmannParams *p, double Ob, double z) {
    if(!p) return 0.0; double Oc=p->Omega_m-Ob; if(Oc<0.0) Oc=0.0;
    double H0si=friedmann_hubble_to_si(p->H0);
    double rc=3.0*H0si*H0si/(8.0*M_PI*FRIEDMANN_G_SI);
    return rc*Oc*pow(1.0+z,3.0); }

double cosmology_omega_m_z(const FriedmannParams *p, double z) {
    if(!p) return 0.0; double e2=friedmann_e2_function(p,z); if(e2<=0.0) return 0.0; return p->Omega_m*pow(1.0+z,3.0)/e2; }
double cosmology_omega_r_z(const FriedmannParams *p, double z) {
    if(!p) return 0.0; double e2=friedmann_e2_function(p,z); if(e2<=0.0) return 0.0; return p->Omega_r*pow(1.0+z,4.0)/e2; }
double cosmology_omega_L_z(const FriedmannParams *p, double z) {
    if(!p) return 0.0; double e2=friedmann_e2_function(p,z); if(e2<=0.0) return 0.0; return p->Omega_L/e2; }
double cosmology_omega_k_z(const FriedmannParams *p, double z) {
    if(!p) return 0.0; double e2=friedmann_e2_function(p,z); if(e2<=0.0) return 0.0; return p->Omega_k*pow(1.0+z,2.0)/e2; }
int cosmology_curvature_sign_change(const FriedmannParams *p, double *zc) { if(!p||!zc) return 0; *zc=-1.0-p->Omega_k/p->Omega_m; return (*zc>0)?1:0; }
double cosmology_eos_component(FriedmannComponent c) {
    switch(c){case FRIEDMANN_COMPONENT_MATTER:return 0.0; case FRIEDMANN_COMPONENT_RADIATION:return 1.0/3.0; case FRIEDMANN_COMPONENT_LAMBDA:return -1.0; case FRIEDMANN_COMPONENT_CURVATURE:return -1.0/3.0; default:return 0.0;}}
double cosmology_eos_cpl_z(double w0, double wa, double z) { return w0+wa*z/(1.0+z); }
double cosmology_effective_eos_from_omegas(double Omz, double Orz, double OLz, double Okz, double wde) {
    double num=(1.0/3.0)*Orz+wde*OLz-(1.0/3.0)*Okz; double den=Omz+Orz+OLz+Okz; if(fabs(den)<1e-15) return 0.0; return num/den; }
double cosmology_de_density_integral(double w0, double wa, double z) {
    double ex=3.0*(1.0+w0+wa), ar=-3.0*wa*z/(1.0+z); return pow(1.0+z,ex)*exp(ar); }
double cosmology_photon_number_density(double T) {
    if(T<=0.0) return 0.0; return 4.107e8*T*T*T; }
double cosmology_photon_entropy_density(double T) {
    if(T<=0.0) return 0.0; return 3.723e-15*T*T*T; }
double cosmology_baryon_photon_ratio_eta(double Obh2, double T0) {
    if(T0<=0.0) return 0.0; double n_g=4.107e8*T0*T0*T0; double rho_c=3.0*2.19e-18*2.19e-18/(8.0*M_PI*FRIEDMANN_G_SI);
    double Ob=Obh2/0.49; double n_b=rho_c*Ob/FRIEDMANN_MP_SI; return n_b/n_g; }
double cosmology_neutrino_energy_density_one_species(double T) {
    if(T<=0.0) return 0.0; double Tnu=T*0.713766; return FRIEDMANN_RADIATION_A*Tnu*Tnu*Tnu*Tnu*0.875; }
double cosmology_radiation_density_total(double T, double Neff) {
    if(T<=0.0) return 0.0; double rg=FRIEDMANN_RADIATION_A*T*T*T*T; return rg*(1.0+Neff*0.875*pow(4.0/11.0,4.0/3.0)); }
double cosmology_omega_sum_deviation(const FriedmannParams *p) {
    if(!p) return 0.0; return p->Omega_m+p->Omega_r+p->Omega_L+p->Omega_k-1.0; }
int cosmology_check_bbn_consistency(double Obh2) { return (Obh2>0.021&&Obh2<0.023)?1:0; }
int cosmology_is_flat(const FriedmannParams *p, double tol) {
    if(!p) return 0; return fabs(cosmology_omega_sum_deviation(p))<tol?1:0; }
double cosmology_age_at_redshift(const FriedmannParams *p, double z, int n_steps) {
    if(!p||n_steps<10) return 0.0; int i,n=n_steps; double zmax=1e5,dz=(zmax-z)/(double)n,integ=0.0;
    for(i=0;i<n;i++){ double zi=z+(i+0.5)*dz; double Hz=friedmann_hubble(p,zi); if(Hz>0.0){ double dtdz=1.0/((1.0+zi)*friedmann_hubble_to_si(Hz)); integ+=dtdz*dz;}}
    return integ/FRIEDMANN_GYR_TO_S; }
double cosmology_conformal_time_at_z(const FriedmannParams *p, double z) {
    if(!p) return 0.0; int i,n=2000; double zmax=1e5,dz=(zmax-z)/(double)n,integ=0.0;
    for(i=0;i<n;i++){ double zi=z+(i+0.5)*dz; double Hz=friedmann_hubble(p,zi); if(Hz>0.0) integ+=dz/friedmann_hubble_to_si(Hz);}
    return integ/FRIEDMANN_GYR_TO_S; }
void cosmology_priors_set_default(CosmologyPriors *pr) {
    if(!pr) return; memset(pr,0,sizeof(CosmologyPriors));
    pr->omega_b_h2_min=0.005; pr->omega_b_h2_max=0.040; pr->omega_c_h2_min=0.01; pr->omega_c_h2_max=0.50;
    pr->H0_min=20.0; pr->H0_max=100.0; pr->n_s_min=0.8; pr->n_s_max=1.2; pr->w0_min=-3.0; pr->w0_max=0.0; }
int cosmology_params_within_priors(const CosmologyParameterSet *ps, const CosmologyPriors *pr) {
    if(!ps||!pr) return 0; if(ps->omega_b_h2<pr->omega_b_h2_min||ps->omega_b_h2>pr->omega_b_h2_max) return 0; return 1; }
double cosmology_sigma8_approximate(const FriedmannParams *p, double As, double ns) {
    if(!p) return 0.0; double D1=0.76; return sqrt(As)*D1*pow(p->Omega_m,0.3)*pow(p->H0/100.0,-0.1); }
double cosmology_s8_from_sigma8(double s8, double Om) { return s8*sqrt(Om/0.3); }
double cosmology_reionization_tau_approximate(const FriedmannParams *p, double zr, double dzr, double ob) {
    if(!p) return 0.0; return 0.06*ob/0.022*(1.0+zr)/8.0; }
int cosmology_params_print_table(const CosmologyParameterSet *ps, char *out, size_t sz) {
    if(!ps||!out||sz<1024) return -1;
    return snprintf(out,sz,
        "=== Cosmological Parameters ===\n"
        "omega_b_h2=%.4f  omega_c_h2=%.4f\n"
        "Omega_m=%.4f  Omega_L=%.4f\n"
        "H0=%.1f  sigma_8=%.4f  S8=%.4f\n"
        "n_s=%.4f  tau=%.4f\n"
        "==============================\n",
        ps->omega_b_h2,ps->omega_c_h2,ps->Omega_m,ps->Omega_L,
        ps->H0,ps->sigma_8,ps->S8,ps->n_s,ps->tau_reio); }
void cosmology_params_load_planck2018(CosmologyParameterSet *ps) {
    if(!ps) return; memset(ps,0,sizeof(CosmologyParameterSet));
    ps->omega_b_h2=0.02237; ps->omega_c_h2=0.1200; ps->theta_s=1.04092; ps->tau_reio=0.0544;
    ps->ln10As=3.044; ps->n_s=0.9649; ps->H0=67.36; ps->flat_prior=1;
    double h=ps->H0/100.0; ps->Omega_b=ps->omega_b_h2/(h*h); ps->Omega_c=ps->omega_c_h2/(h*h);
    ps->Omega_m=ps->Omega_b+ps->Omega_c; ps->Omega_L=1.0-ps->Omega_m; ps->sigma_8=0.811; ps->S8=0.832; }
int cosmology_derive_parameters(CosmologyParameterSet *ps) {
    if(!ps) return -1; double h=ps->H0/100.0; ps->Omega_b=ps->omega_b_h2/(h*h); ps->Omega_c=ps->omega_c_h2/(h*h);
    ps->Omega_m=ps->Omega_b+ps->Omega_c; ps->Omega_L=1.0-ps->Omega_m; ps->S8=ps->sigma_8*sqrt(ps->Omega_m/0.3); return 0; }
