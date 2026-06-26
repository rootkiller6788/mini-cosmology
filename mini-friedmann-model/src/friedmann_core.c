#include "friedmann.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

static double opz_pow(double z, double n) {
    double b=1.0+z; if(b<=0.0) return 0.0; return pow(b,n); }
static double safe_sqrt(double x) { return (x>0.0)?sqrt(x):0.0; }


double friedmann_e2_function(const FriedmannParams *p, double z) {
    if(!p) return 0.0;
    double Om=p->Omega_m*opz_pow(z,3.0); double Or=p->Omega_r*opz_pow(z,4.0); double Ok=p->Omega_k*opz_pow(z,2.0); double Ode=(p->wa!=0.0||p->w0!=-1.0)?p->Omega_L*opz_pow(z,3.0*(1.0+p->w0+p->wa))*exp(-3.0*p->wa*z/(1.0+z)):p->Omega_L; return Om+Or+Ok+Ode;
}

double friedmann_e_function(const FriedmannParams *p, double z) {
    if(!p) return 0.0;
    return safe_sqrt(friedmann_e2_function(p,z));
}

double friedmann_hubble(const FriedmannParams *p, double z) {
    if(!p) return 0.0;
    return p->H0*friedmann_e_function(p,z);
}

double friedmann_acceleration(const FriedmannParams *p, double z) {
    if(!p) return 0.0;
    double a=1.0/(1.0+z), H2=p->H0*p->H0; double Om=p->Omega_m/(a*a*a), Or=p->Omega_r/(a*a*a*a), Ol=p->Omega_L; return -0.5*H2*(Om+2.0*Or-2.0*Ol);
}

double friedmann_conservation_density(double r0, double w, double an, double at) {
    if(an<=0.0||at<=0.0||r0<0.0) return 0.0; return r0*pow(an/at,3.0*(1.0+w));
}

double friedmann_eos_cpl(double w0, double wa, double a) {
    if(a<0.0) a=0.0; return w0+wa*(1.0-a);
}

double friedmann_effective_eos(const FriedmannParams *p, double z) {
    if(!p) return 0.0;
    double e2=friedmann_e2_function(p,z); if(e2<=0.0) return 0.0; double Omz=p->Omega_m*opz_pow(z,3.0)/e2; double Orz=p->Omega_r*opz_pow(z,4.0)/e2; double OLz=p->Omega_L/e2; double Okz=p->Omega_k*opz_pow(z,2.0)/e2; double num=(1.0/3.0)*Orz-OLz-(1.0/3.0)*Okz; double den=Omz+Orz+OLz+Okz; if(fabs(den)<1e-15) return 0.0; return num/den;
}

double friedmann_component_density_at_z(double ri0, double wi, double z) {
    return ri0*opz_pow(z,3.0*(1.0+wi));
}

double friedmann_hubble_law_velocity(double d, double H0) {
    return H0*d;
}

double friedmann_redshift_from_scalefactor(double a) {
    if(a<=0.0) return INFINITY; return 1.0/a-1.0;
}

double friedmann_scalefactor_from_redshift(double z) {
    if(z<-1.0) return INFINITY; return 1.0/(1.0+z);
}

double friedmann_dt_dz(const FriedmannParams *p, double z) {
    if(!p) return 0.0;
    double Hz=friedmann_hubble(p,z); if(Hz<=0.0) return 0.0; return 1.0/((1.0+z)*friedmann_hubble_to_si(Hz));
}

double friedmann_deta_da(const FriedmannParams *p, double a) {
    if(!p) return 0.0;
    double z=1.0/a-1.0, Hz=friedmann_hubble(p,z); if(Hz<=0.0) return 0.0; return 1.0/(a*a*friedmann_hubble_to_si(Hz));
}

double friedmann_hubble_time(const FriedmannParams *p, double z) {
    if(!p) return 0.0;
    double Hz=friedmann_hubble(p,z); if(Hz<=0.0) return 0.0; return 977.792/Hz;
}

double friedmann_hubble_radius(const FriedmannParams *p, double z) {
    if(!p) return 0.0;
    double Hz=friedmann_hubble(p,z); if(Hz<=0.0) return 0.0; return FRIEDMANN_C_SI/1000.0/Hz;
}

double friedmann_cmb_temperature(const FriedmannParams *p, double z) {
    if(!p) return 0.0;
    return p->T_cmb0*(1.0+z);
}

double friedmann_photon_energy_density(double T) {
    if(T<=0.0) return 0.0; return FRIEDMANN_RADIATION_A*T*T*T*T;
}

double friedmann_radiation_density_parameter(double Og, double Neff) {
    return Og*(1.0+Neff*0.875*0.227107317);
}

double friedmann_neutrino_temperature(double Tg) {
    if(Tg<=0.0) return 0.0; return Tg*0.713766;
}

double friedmann_equality_matter_radiation(const FriedmannParams *p) {
    if(!p||p->Omega_r<=0.0) return 0.0; return p->Omega_m/p->Omega_r-1.0; }

double friedmann_transition_acceleration(const FriedmannParams *p) {
    if(!p||p->Omega_m<=0.0||p->Omega_L<=0.0) return -1.0;
    double r=2.0*p->Omega_L/p->Omega_m; if(r<=0.0) return -1.0; return pow(r,1.0/3.0)-1.0; }

double friedmann_equality_curvature_matter(const FriedmannParams *p) {
    if(!p||p->Omega_m<=0.0||fabs(p->Omega_k)<1e-12) return -1.0; return p->Omega_k/p->Omega_m-1.0; }

double friedmann_equality_temperature_mr(const FriedmannParams *p) {
    if(!p) return 0.0; double zeq=friedmann_equality_matter_radiation(p); if(zeq<0.0) return 0.0; return p->T_cmb0*(1.0+zeq); }

double friedmann_particle_horizon(const FriedmannParams *p, double alo, double ahi) {
    int i,n=2000; if(!p||alo>=ahi||alo<=0.0) return 0.0;
    double da=(ahi-alo)/(double)n, se=0.0, so=0.0;
    double z=1.0/alo-1.0, Ha=friedmann_hubble(p,z), si=friedmann_hubble_to_si(Ha);
    double fl=(si>0.0)?FRIEDMANN_C_SI/(alo*alo*si):0.0;
    z=1.0/ahi-1.0; Ha=friedmann_hubble(p,z); si=friedmann_hubble_to_si(Ha);
    double fh=(si>0.0)?FRIEDMANN_C_SI/(ahi*ahi*si):0.0;
    for(i=1;i<n;i++){
        double aa=alo+i*da; z=1.0/aa-1.0; Ha=friedmann_hubble(p,z); si=friedmann_hubble_to_si(Ha);
        double f=(si>0.0)?FRIEDMANN_C_SI/(aa*aa*si):0.0;
        if(i%2==0) se+=f; else so+=f; }
    return (da/3.0)*(fl+fh+4.0*so+2.0*se)/FRIEDMANN_MPC_TO_M; }

double friedmann_event_horizon(const FriedmannParams *p, double a) {
    int i,n=2000; if(!p||a<=0.0) return 0.0;
    if(p->Omega_L<=0.0&&p->w0>=-0.9) return -1.0;
    double ahi=100.0, la=log(ahi/a), dla=la/(double)n, isum=0.0;
    for(i=0;i<n;i++){
        double ai=a*exp(i*dla), an=a*exp((i+1)*dla), am=0.5*(ai+an);
        double zi=1.0/am-1.0; if(zi<-0.999) zi=-0.999;
        double Ha=friedmann_hubble(p,zi), si=friedmann_hubble_to_si(Ha);
        if(si>0.0) isum+=FRIEDMANN_C_SI/(am*am*si)*(an-ai); }
    return isum/FRIEDMANN_MPC_TO_M; }

double friedmann_sound_horizon(const FriedmannParams *p, double zd, double Ob) {
    int i,n=2000; if(!p||zd<0.0||Ob<=0.0) return 0.0;
    double zmax=1e6, dz=(zmax-zd)/(double)n, integ=0.0;
    double H0si=friedmann_hubble_to_si(p->H0);
    double rc=3.0*H0si*H0si/(8.0*M_PI*FRIEDMANN_G_SI);
    double rg=FRIEDMANN_RADIATION_A*pow(p->T_cmb0,4.0)/(FRIEDMANN_C_SI*FRIEDMANN_C_SI); double Og=rg/rc; if(Og<=0.0) return 0.0;
    for(i=0;i<n;i++){
        double z=zd+(i+0.5)*dz, aa=1.0/(1.0+z);
        double R=3.0*Ob/(4.0*Og)*aa;
        double cs=FRIEDMANN_C_SI/sqrt(3.0*(1.0+R));
        double Hz=friedmann_hubble(p,z), Hzsi=friedmann_hubble_to_si(Hz);
        if(Hzsi>0.0) integ+=cs/Hzsi*dz; }
    return integ/FRIEDMANN_MPC_TO_M; }

double friedmann_baryon_photon_ratio(const FriedmannParams *p, double z, double Ob) {
    if(!p||Ob<=0.0) return 0.0;
    double H0si=friedmann_hubble_to_si(p->H0);
    double rc=3.0*H0si*H0si/(8.0*M_PI*FRIEDMANN_G_SI);
    double rg=FRIEDMANN_RADIATION_A*pow(p->T_cmb0,4.0)/(FRIEDMANN_C_SI*FRIEDMANN_C_SI); double Og=rg/rc; if(Og<=0.0) return 0.0;
    double aa=1.0/(1.0+z); return (3.0*Ob/(4.0*Og))*aa; }

int friedmann_validate_params(const FriedmannParams *p) {
    if(!p) return -10; if(p->H0<=0.0) return -1;
    if(p->Omega_m<0.0||p->Omega_r<0.0||p->Omega_L<0.0) return -2;
    double s=p->Omega_m+p->Omega_r+p->Omega_L+p->Omega_k; if(fabs(s-1.0)>1e-6) return -3;
    if(p->T_cmb0<=0.0) return -4; if(p->N_eff<0.0||p->N_eff>10.0) return -5;
    if(p->Y_he<0.2||p->Y_he>0.4) return -6; return 0; }

void friedmann_params_set_planck2018(FriedmannParams *p) {
    if(!p) return; memset(p,0,sizeof(FriedmannParams));
    p->H0=67.4; p->Omega_m=0.3153; p->Omega_L=0.6847; p->Omega_k=0.0;
    p->T_cmb0=FRIEDMANN_TCMB0;
    p->N_eff=3.044; p->w0=-1.0; p->wa=0.0; p->Y_he=0.245;
    double H0si=friedmann_hubble_to_si(p->H0);
    double rc=3.0*H0si*H0si/(8.0*M_PI*FRIEDMANN_G_SI);
    double rg=FRIEDMANN_RADIATION_A*pow(p->T_cmb0,4.0)/(FRIEDMANN_C_SI*FRIEDMANN_C_SI);
    double Og=rg/rc; p->Omega_r=friedmann_radiation_density_parameter(Og,p->N_eff);
    p->Omega_k=1.0-p->Omega_m-p->Omega_r-p->Omega_L; }

void friedmann_params_set_wmap9(FriedmannParams *p) {
    if(!p) return; memset(p,0,sizeof(FriedmannParams));
    p->H0=69.32; p->Omega_m=0.2865; p->Omega_L=0.7135; p->Omega_k=0.0;
    p->T_cmb0=FRIEDMANN_TCMB0;
    p->N_eff=3.046; p->w0=-1.0; p->wa=0.0; p->Y_he=0.248;
    double H0si=friedmann_hubble_to_si(p->H0);
    double rc=3.0*H0si*H0si/(8.0*M_PI*FRIEDMANN_G_SI);
    double rg=FRIEDMANN_RADIATION_A*pow(p->T_cmb0,4.0)/(FRIEDMANN_C_SI*FRIEDMANN_C_SI);
    double Og=rg/rc; p->Omega_r=friedmann_radiation_density_parameter(Og,p->N_eff);
    p->Omega_k=1.0-p->Omega_m-p->Omega_r-p->Omega_L; }

void friedmann_params_set_eds(FriedmannParams *p) {
    if(!p) return; memset(p,0,sizeof(FriedmannParams));
    p->H0=70.0; p->Omega_m=1.0; p->Omega_L=0.0; p->Omega_k=0.0;
    p->T_cmb0=FRIEDMANN_TCMB0;
    p->N_eff=3.044; p->w0=-1.0; p->wa=0.0; p->Y_he=0.245;
    double H0si=friedmann_hubble_to_si(p->H0);
    double rc=3.0*H0si*H0si/(8.0*M_PI*FRIEDMANN_G_SI);
    double rg=FRIEDMANN_RADIATION_A*pow(p->T_cmb0,4.0)/(FRIEDMANN_C_SI*FRIEDMANN_C_SI);
    double Og=rg/rc; p->Omega_r=friedmann_radiation_density_parameter(Og,p->N_eff);
    p->Omega_k=1.0-p->Omega_m-p->Omega_r-p->Omega_L; }

void friedmann_params_set_desitter(FriedmannParams *p) {
    if(!p) return; memset(p,0,sizeof(FriedmannParams));
    p->H0=70.0; p->Omega_m=0.0; p->Omega_L=1.0; p->Omega_k=0.0;
    p->T_cmb0=FRIEDMANN_TCMB0;
    p->N_eff=0.0; p->w0=-1.0; p->wa=0.0; p->Y_he=0.0;
    double H0si=friedmann_hubble_to_si(p->H0);
    double rc=3.0*H0si*H0si/(8.0*M_PI*FRIEDMANN_G_SI);
    double rg=FRIEDMANN_RADIATION_A*pow(p->T_cmb0,4.0)/(FRIEDMANN_C_SI*FRIEDMANN_C_SI);
    double Og=rg/rc; p->Omega_r=friedmann_radiation_density_parameter(Og,p->N_eff);
    p->Omega_k=1.0-p->Omega_m-p->Omega_r-p->Omega_L; }

void friedmann_params_set_milne(FriedmannParams *p) {
    if(!p) return; memset(p,0,sizeof(FriedmannParams));
    p->H0=70.0; p->Omega_m=0.0; p->Omega_L=0.0; p->Omega_k=1.0;
    p->T_cmb0=FRIEDMANN_TCMB0;
    p->N_eff=0.0; p->w0=-1.0; p->wa=0.0; p->Y_he=0.0;
    double H0si=friedmann_hubble_to_si(p->H0);
    double rc=3.0*H0si*H0si/(8.0*M_PI*FRIEDMANN_G_SI);
    double rg=FRIEDMANN_RADIATION_A*pow(p->T_cmb0,4.0)/(FRIEDMANN_C_SI*FRIEDMANN_C_SI);
    double Og=rg/rc; p->Omega_r=friedmann_radiation_density_parameter(Og,p->N_eff);
    p->Omega_k=1.0-p->Omega_m-p->Omega_r-p->Omega_L; }

void friedmann_params_set_radiation(FriedmannParams *p) {
    if(!p) return; memset(p,0,sizeof(FriedmannParams));
    p->H0=70.0; p->Omega_m=0.0; p->Omega_L=0.0; p->Omega_k=0.0;
    p->T_cmb0=FRIEDMANN_TCMB0;
    p->N_eff=0.0; p->w0=-1.0; p->wa=0.0; p->Y_he=0.0;
    double H0si=friedmann_hubble_to_si(p->H0);
    double rc=3.0*H0si*H0si/(8.0*M_PI*FRIEDMANN_G_SI);
    double rg=FRIEDMANN_RADIATION_A*pow(p->T_cmb0,4.0)/(FRIEDMANN_C_SI*FRIEDMANN_C_SI);
    double Og=rg/rc; p->Omega_r=friedmann_radiation_density_parameter(Og,p->N_eff);
    p->Omega_k=1.0-p->Omega_m-p->Omega_r-p->Omega_L; }

double friedmann_critical_density_si(double Hsi) {
    if(Hsi<=0.0) return 0.0; return 3.0*Hsi*Hsi/(8.0*M_PI*FRIEDMANN_G_SI); }

double friedmann_hubble_to_si(double H) { return H*3.240779289e-20; }

double friedmann_hubble_from_si(double Hsi) { if(Hsi<=0.0) return 0.0; return Hsi/3.240779289e-20; }

int friedmann_compute_hubble_data(const FriedmannParams *p, double z, FriedmannHubbleData *d) {
    if(!p||!d) return -1; memset(d,0,sizeof(FriedmannHubbleData)); d->redshift=z;
    double e2=friedmann_e2_function(p,z); d->E_z=safe_sqrt(e2); d->H_z=p->H0*d->E_z;
    d->H_z_si=friedmann_hubble_to_si(d->H_z);
    if(d->H_z>0.0){d->t_hubble=977.792/d->H_z; d->r_hubble=FRIEDMANN_C_SI/1000.0/d->H_z;}
    double dz=0.001; d->dH_dz=(friedmann_hubble(p,z+dz)-friedmann_hubble(p,z-dz))/(2.0*dz); return 0; }

int friedmann_compute_density_data(const FriedmannParams *p, double z, FriedmannDensityData *d) {
    if(!p||!d) return -1; memset(d,0,sizeof(FriedmannDensityData));
    double Hz=friedmann_hubble(p,z), Hzsi=friedmann_hubble_to_si(Hz); d->rho_crit=friedmann_critical_density_si(Hzsi);
    double o3=opz_pow(z,3.0),o4=opz_pow(z,4.0),o2=opz_pow(z,2.0);
    d->rho_m=d->rho_crit*p->Omega_m*o3; d->rho_r=d->rho_crit*p->Omega_r*o4;
    d->rho_L=d->rho_crit*p->Omega_L; d->rho_total=d->rho_m+d->rho_r+d->rho_L;
    double e2=friedmann_e2_function(p,z); if(e2>0.0){
        d->Omega_m_z=p->Omega_m*o3/e2; d->Omega_r_z=p->Omega_r*o4/e2;
        d->Omega_L_z=p->Omega_L/e2; d->Omega_k_z=p->Omega_k*o2/e2; } return 0; }

int friedmann_params_summary(const FriedmannParams *p, char *out, size_t sz) {
    if(!p||!out||sz<512) return -1; double tH=friedmann_hubble_time(p,0.0);
    double zeq=friedmann_equality_matter_radiation(p);
    double zacc=friedmann_transition_acceleration(p);
    return snprintf(out,sz,
        "=== Friedmann Model ===\n"
        "H0=%.1f km/s/Mpc (h=%.3f)  t_H=%.1f Gyr\n"
        "Om=%.4f Or=%.2e OL=%.4f Ok=%+.4f\n"
        "Sum=%.6f T0=%.4fK Neff=%.3f YHe=%.4f\n"
        "z_eq=%.1f z_acc=%.3f w_eff0=%.4f\n"
        "==========================\n",
        p->H0,p->H0/100.0,tH, p->Omega_m,p->Omega_r,p->Omega_L,p->Omega_k,
        p->Omega_m+p->Omega_r+p->Omega_L+p->Omega_k, p->T_cmb0,p->N_eff,p->Y_he,
        zeq,zacc,friedmann_effective_eos(p,0.0)); }

int friedmann_compute_cosmography(const FriedmannParams *p, FriedmannCosmography *c) {
    if(!p||!c) return -1; memset(c,0,sizeof(FriedmannCosmography)); c->H0=p->H0;
    c->q0=p->Omega_m/2.0+p->Omega_r-p->Omega_L; c->j0=p->Omega_m+2.0*p->Omega_r+p->Omega_L;
    c->s0=1.0-4.5*p->Omega_m-9.0*p->Omega_r+p->Omega_L;
    c->l0=1.0+3.0*p->Omega_m+6.0*p->Omega_r+p->Omega_L; return 0; }
