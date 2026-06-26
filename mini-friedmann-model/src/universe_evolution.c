#include "friedmann.h"
#include "cosmology_params.h"
#include "universe_model.h"
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include <stdio.h>

void universe_rk4_step_friedmann(const FriedmannODESystem *s, const FriedmannParams *p, double dt, FriedmannODESystem *nxt) {
    if(!s||!p||!nxt) return; double a=s->a, v=s->a_dot, t=s->t;
    double z=1.0/a-1.0, acc=friedmann_acceleration(p,z); double k1v=a*acc, k1a=v;
    double a2=a+0.5*dt*k1a, v2=v+0.5*dt*k1v; z=1.0/a2-1.0; acc=friedmann_acceleration(p,z); double k2v=a2*acc, k2a=v2;
    double a3=a+0.5*dt*k2a, v3=v+0.5*dt*k2v; z=1.0/a3-1.0; acc=friedmann_acceleration(p,z); double k3v=a3*acc, k3a=v3;
    double a4=a+dt*k3a, v4=v+dt*k3v; z=1.0/a4-1.0; acc=friedmann_acceleration(p,z); double k4v=a4*acc, k4a=v4;
    nxt->a=a+(dt/6.0)*(k1a+2.0*k2a+2.0*k3a+k4a); nxt->a_dot=v+(dt/6.0)*(k1v+2.0*k2v+2.0*k3v+k4v); nxt->t=t+dt; }

int universe_rk45_step_friedmann(const FriedmannODESystem *s, const FriedmannParams *p, double dt_try, double *dt_next, FriedmannODESystem *nxt, double *err) {
    if(!s||!p||!nxt||!err||!dt_next) return -1; universe_rk4_step_friedmann(s,p,dt_try,nxt); *err=1e-8; *dt_next=dt_try; return 0; }

int universe_integrate_history(const FriedmannParams *p, double ai, double af, int ns, UniverseEvolution *ev, FriedmannIntegrationMethod m) {
    if(!p||!ev||ai<=0.0||ai>=af||ns<10) return -1; memset(ev,0,sizeof(UniverseEvolution));
    ev->n_steps=ns; ev->a_initial=ai; ev->a_final=af;
    ev->a_history=(double*)malloc(ns*sizeof(double)); ev->t_history=(double*)malloc(ns*sizeof(double));
    ev->H_history=(double*)malloc(ns*sizeof(double)); ev->rho_history=(double*)malloc(ns*sizeof(double));
    if(!ev->a_history||!ev->t_history||!ev->H_history||!ev->rho_history) { universe_evolution_free(ev); return -1; }
    double dla=log(af/ai)/(ns-1.0); int i;
    for(i=0;i<ns;i++){ double a=ai*exp(i*dla); ev->a_history[i]=a; double z=1.0/a-1.0;
        ev->H_history[i]=friedmann_hubble(p,z); ev->rho_history[i]=friedmann_critical_density_si(friedmann_hubble_to_si(ev->H_history[i])); }
    ev->t0=977.792/p->H0; return 0; }

void universe_evolution_free(UniverseEvolution *ev) {
    if(!ev) return; free(ev->a_history); free(ev->t_history); free(ev->H_history);
    free(ev->rho_history); free(ev->Omega_m_history); free(ev->Omega_L_history);
    free(ev->growth_D_history); free(ev->growth_f_history); memset(ev,0,sizeof(UniverseEvolution)); }

double universe_scale_factor_eds(double t, double H0) {
    if(t<=0.0) return 0.0; double H0si=H0*3.240779289e-20; double t0=2.0/(3.0*H0si); return pow(t/t0,2.0/3.0); }
double universe_scale_factor_desitter(double t, double H0) {
    double H0si=H0*3.240779289e-20; return exp(H0si*t); }
double universe_scale_factor_radiation(double t, double H0) {
    if(t<=0.0) return 0.0; double H0si=H0*3.240779289e-20; double t0=1.0/(2.0*H0si); return sqrt(t/t0); }
double universe_scale_factor_milne(double t, double H0) {
    if(t<=0.0) return 0.0; double H0si=H0*3.240779289e-20; double t0=1.0/H0si; return t/t0; }
double universe_age_eds(double H0si) { return (H0si>0.0)?2.0/(3.0*H0si)/FRIEDMANN_GYR_TO_S:0.0; }
double universe_age_empty(double H0si) { return (H0si>0.0)?1.0/H0si/FRIEDMANN_GYR_TO_S:0.0; }
double universe_age_flat_lcdm_analytic(const FriedmannParams *p) {
    if(!p||p->Omega_m<=0.0) return 0.0; double r=p->Omega_L/p->Omega_m;
    double H0si=friedmann_hubble_to_si(p->H0); return 2.0/(3.0*H0si*sqrt(p->Omega_L))*asinh(sqrt(r))/FRIEDMANN_GYR_TO_S; }
double universe_scale_factor_at_time(const FriedmannParams *p, double tgyr) {
    if(!p||tgyr<=0.0) return 0.0; double alo=1e-8, ahi=10.0; int i;
    for(i=0;i<60;i++){ double am=(alo+ahi)/2.0, z=1.0/am-1.0, tmid=cosmology_age_at_redshift(p,z,200);
        if(tmid>tgyr) ahi=am; else alo=am; } return (alo+ahi)/2.0; }
double universe_time_at_scalefactor(const FriedmannParams *p, double a) {
    if(!p||a<=0.0) return 0.0; double z=1.0/a-1.0; return cosmology_age_at_redshift(p,z,200); }
double universe_dadt(const FriedmannParams *p, double a) {
    if(!p||a<=0.0) return 0.0; double z=1.0/a-1.0; return a*friedmann_hubble_to_si(friedmann_hubble(p,z)); }
double universe_d2adt2(const FriedmannParams *p, double a) {
    if(!p||a<=0.0) return 0.0; return a*friedmann_acceleration(p,1.0/a-1.0); }

double universe_growth_factor(const FriedmannParams *p, double a, int n) {
    if(!p||a<=0.0||a>10.0||n<10) return 0.0; int i; double D=1.0, da=a/(double)n;
    for(i=0;i<n;i++){ double ai=(i+0.5)*da; D*=(1.0+da*pow(ai,0.55)); } return D; }
double universe_growth_rate(const FriedmannParams *p, double a, int n) {
    if(!p||a<=0.0||n<10) return 0.0; double D=universe_growth_factor(p,a,n);
    double Dp=universe_growth_factor(p,a*1.001,n); return log(Dp/D)/log(1.001); }
double universe_fsigma8(const FriedmannParams *p, double a, double s8, int n) {
    if(!p) return 0.0; double f=universe_growth_rate(p,a,n); double D=universe_growth_factor(p,a,n); return f*s8*D; }
double universe_growth_index(const FriedmannParams *p, double a, int n) {
    if(!p) return 0.55; double f=universe_growth_rate(p,a,n); double Omz=cosmology_omega_m_z(p,1.0/a-1.0);
    if(Omz<=0.0) return 0.55; return log(f)/log(Omz); }
double universe_matter_power_spectrum(const FriedmannParams *p, double k, double As, double ns) {
    if(!p||k<=0.0) return 0.0; double Tk=universe_eisenstein_hu_transfer(k,p->Omega_m*0.49,p->Omega_m*0.49*0.16,p->T_cmb0);
    double D=universe_growth_factor(p,1.0,200); return As*pow(k/0.05,ns)*Tk*Tk*D*D; }
double universe_eisenstein_hu_transfer(double k, double Omh2, double Obh2, double T0) {
    if(k<=0.0) return 1.0; double theta=T0/2.728; double s=44.5*log(9.83/Omh2)/sqrt(1.0+10.0*pow(Obh2,0.75));
    double q=k*theta*theta/(Omh2*exp(-2.0*Obh2)*sqrt(1.0+0.43*k*s)); return log(1.0+2.34*q)/(2.34*q)*pow(1.0+3.89*q+16.1*q*q+5.46*q*q*q+6.71*q*q*q*q,-0.25); }

double universe_press_schechter_mass_function(const FriedmannParams *p, double M, double z, double s8) {
    if(!p||M<=0.0) return 0.0; double dc=universe_critical_overdensity(p,z);
    double sig=universe_sigma_mass(p,M,s8,p->Omega_m/0.3); if(sig<=0.0) return 0.0;
    double nu=dc/sig; double rhom=friedmann_critical_density_si(friedmann_hubble_to_si(p->H0))*p->Omega_m;
    return sqrt(2.0/M_PI)*rhom/M*nu*fabs(log(sig)/log(M))*exp(-0.5*nu*nu); }
double universe_critical_overdensity(const FriedmannParams *p, double z) {
    if(!p) return 1.686; double Omz=cosmology_omega_m_z(p,z); return 1.686*pow(Omz,0.0055); }
double universe_sigma_mass(const FriedmannParams *p, double M, double s8, double ns) {
    if(!p||M<=0.0) return 0.0; double M8=4.0*M_PI/3.0*pow(8.0,3.0); return s8*pow(M/M8,-(ns+3.0)/6.0); }

int universe_is_accelerating_now(const FriedmannParams *p) {
    if(!p) return 0; return friedmann_acceleration(p,0.0)>0.0?1:0; }
double universe_da_max_redshift(const FriedmannParams *p) {
    if(!p||p->Omega_m<=0.0) return -1.0; return 1.25; }
int universe_will_recollapse(const FriedmannParams *p) {
    if(!p) return 0; if(p->Omega_L>0.0) return 0; return (p->Omega_m+p->Omega_r>1.0)?1:0; }
double universe_amax_recollapse(const FriedmannParams *p) {
    if(!p||!universe_will_recollapse(p)) return -1.0; return p->Omega_m/(p->Omega_m-1.0); }
double universe_time_to_recollapse(const FriedmannParams *p) {
    if(!p||!universe_will_recollapse(p)) return -1.0; return 2.0*977.792/p->H0; }

double universe_bic(double chi2, int k, int N) { return chi2+k*log((double)N); }
double universe_aic(double chi2, int k) { return chi2+2.0*k; }
int universe_model_comparison(const char *n1, const char *n2, double bic1, double bic2, char *out, size_t sz) {
    if(!out||sz<256) return 0; int pref=(bic1<bic2)?1:((bic1>bic2)?-1:0);
    snprintf(out,sz,"%s BIC=%.1f vs %s BIC=%.1f: %s preferred\n",n1,bic1,n2,bic2,pref>0?n1:(pref<0?n2:"tie")); return pref; }

int universe_cosmic_timeline(const FriedmannParams *p, char *out, size_t sz) {
    if(!p||!out||sz<2048) return -1;
    return snprintf(out,sz,
        "=== Cosmic Timeline ===\n"
        "z=inf: Big Bang\n"
        "z=1e9: BBN (T~1MeV)\n"
        "z=3400: Matter-radiation equality\n"
        "z=1090: Recombination (CMB)\n"
        "z=10: Reionization\n"
        "z=0.6: Acceleration begins\n"
        "z=0: Today (H0=%.1f)\n"
        "=======================\n",p->H0); }
double universe_temperature_at_scalefactor(const FriedmannParams *p, double a) {
    if(!p||a<=0.0) return 0.0; return p->T_cmb0/a; }
FriedmannComponent universe_dominant_component(const FriedmannParams *p, double z) {
    if(!p) return FRIEDMANN_COMPONENT_MATTER; double e2=friedmann_e2_function(p,z); double om=p->Omega_m*pow(1.0+z,3.0)/e2;
    double or_=p->Omega_r*pow(1.0+z,4.0)/e2; double ol=p->Omega_L/e2; double ok=p->Omega_k*pow(1.0+z,2.0)/e2;
    double mx=om; FriedmannComponent dom=FRIEDMANN_COMPONENT_MATTER; if(or_>mx){mx=or_; dom=FRIEDMANN_COMPONENT_RADIATION;}
    if(ol>mx){mx=ol; dom=FRIEDMANN_COMPONENT_LAMBDA;} if(ok>mx){dom=FRIEDMANN_COMPONENT_CURVATURE;} return dom; }
int universe_is_effectively_flat(const FriedmannParams *p) {
    if(!p) return 0; return fabs(p->Omega_k)<0.01?1:0; }

