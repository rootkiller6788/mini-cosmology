/* mini-cosmic-microwave/src/cmb_anisotropy.c */
#include "cmb_anisotropy.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ---- L3: Spherical Harmonics ---- */

double cmb_legendre_polynomial(int l, double x) {
    if (l < 0) return 0.0;
    if (l == 0) return 1.0;
    if (l == 1) return x;
    double P_prev = 1.0, P_curr = x;
    for (int k = 2; k <= l; k++) {
        double P_next = ((2.0 * k - 1.0) * x * P_curr - (k - 1.0) * P_prev) / k;
        P_prev = P_curr;
        P_curr = P_next;
    }
    return P_curr;
}

double cmb_legendre_associated(int l, int m, double x) {
    if (l < 0 || m < 0 || m > l) return 0.0;
    if (x < -1.0) x = -1.0;
    if (x > 1.0) x = 1.0;
    double sin_theta = sqrt(1.0 - x * x);
    if (sin_theta < 1e-15) sin_theta = 0.0;
    double p_mm = 1.0;
    for (int i = 1; i <= m; i++) p_mm *= -(2.0 * i - 1.0) * sin_theta;
    if (l == m) return p_mm;
    double p_m1 = x * (2.0 * m + 1.0) * p_mm;
    if (l == m + 1) return p_m1;
    double p_ll = 0.0;
    for (int ll = m + 2; ll <= l; ll++) {
        p_ll = ((2.0 * ll - 1.0) * x * p_m1 - (ll + m - 1.0) * p_mm) / (ll - m);
        p_mm = p_m1;
        p_m1 = p_ll;
    }
    return p_ll;
}

void cmb_spherical_harmonic(int l, int m, double theta, double phi, double *re, double *im) {
    if (re == NULL || im == NULL) return;
    double x = cos(theta);
    int am = (m < 0) ? -m : m;
    double P_lm = cmb_legendre_associated(l, am, x);
    double arg = am * phi;
    if (m >= 0) { *re = P_lm * cos(arg); *im = P_lm * sin(arg); }
    else { *re = P_lm * cos(arg); *im = -P_lm * sin(arg); }
}

double cmb_C_l_from_alm(int l, const double *alm_real, const double *alm_imag) {
    if (l < 0 || alm_real == NULL || alm_imag == NULL) return 0.0;
    double sum = 0.0;
    for (int m = -l; m <= l; m++) {
        int idx = m + l;
        sum += alm_real[idx] * alm_real[idx] + alm_imag[idx] * alm_imag[idx];
    }
    return sum / (2.0 * l + 1.0);
}

/* ---- L4: Anisotropy Source Terms ---- */

double cmb_sachs_wolfe_temperature(double Phi_potential) {
    return -Phi_potential / 3.0;
}

double cmb_isw_contribution(double z, double dPhi_dz) {
    double zp1 = 1.0 + z;
    double H0_s = H0_KM_S_MPC * KM_TO_M / MPC_TO_M;
    double E = sqrt(OMEGA_M * zp1 * zp1 * zp1 + OMEGA_L + OMEGA_R * zp1 * zp1 * zp1 * zp1);
    return 2.0 * dPhi_dz / (zp1 * H0_s * E);
}

double cmb_doppler_contribution(double v_baryon_c) {
    return v_baryon_c;
}

double cmb_sound_horizon_at_recombination(void) {
    double c_s = C_LIGHT / sqrt(3.0);
    double H0_s = H0_KM_S_MPC * KM_TO_M / MPC_TO_M;
    double integral = 0.0;
    int steps = 5000;
    double log_zmax = log(1.0e6);
    double log_zmin = log(Z_REC);
    double dlogz = (log_zmax - log_zmin) / steps;
    for (int i = 0; i < steps; i++) {
        double logz = log_zmin + (i + 0.5) * dlogz;
        double z = exp(logz);
        double zp1 = 1.0 + z;
        double E = sqrt(OMEGA_M * zp1 * zp1 * zp1 + OMEGA_R * zp1 * zp1 * zp1 * zp1 + OMEGA_L);
        double H = H0_s * E;
        integral += c_s * dlogz * z / (zp1 * H);
    }
    return integral / MPC_TO_M;
}

double cmb_angular_diameter_distance_LSS(void) {
    double H0_s = H0_KM_S_MPC * KM_TO_M / MPC_TO_M;
    double integral = 0.0;
    int steps = 5000;
    double dz = Z_REC / steps;
    for (int i = 0; i < steps; i++) {
        double z = (i + 0.5) * dz;
        double zp1 = 1.0 + z;
        double E = sqrt(OMEGA_M * zp1 * zp1 * zp1 + OMEGA_L + OMEGA_R * zp1 * zp1 * zp1 * zp1);
        integral += C_LIGHT * dz / (H0_s * E);
    }
    return integral / (MPC_TO_M * (1.0 + Z_REC));
}
/* ---- L5: Power Spectrum ---- */

double cmb_C_l_TT_compute(int l,int nk,const double*k,const double*PR,const double*Dl){
  if(nk<2||!k||!PR||!Dl)return 0.0;
  double sum=0.0;
  for(int i=1;i<nk;i++){double km=0.5*(k[i-1]+k[i]);double dk=k[i]-k[i-1];
    sum+=km*km*0.5*(PR[i-1]+PR[i])*0.25*(Dl[i-1]+Dl[i])*(Dl[i-1]+Dl[i])*dk;}
  return 2.0/M_PI*sum;}

double cmb_silk_damping_envelope(int l,double lD){
  if(lD<=0.0||l<=0)return 1.0;
  return exp(-pow((double)l/lD,1.2));}

double cmb_los_integration_C_l(int l,int nz,const double*z,const double*W,const double*Pk){
  if(nz<2||l<2||!z||!W||!Pk)return 0.0;
  double sum=0.0;
  for(int i=1;i<nz;i++){double zm=0.5*(z[i-1]+z[i]);double dz=z[i]-z[i-1];
    double Wm=0.5*(W[i-1]+W[i]);double dA=cmb_angular_diameter_distance_LSS()*MPC_TO_M/(1.0+zm);
    double ke=(dA>1e-30)?l/dA:0.0;int idx=(int)(ke*nz/10.0);
    if(idx<0)idx=0;if(idx>=nz)idx=nz-1;
    double H=H0_KM_S_MPC*KM_TO_M/MPC_TO_M*sqrt(OMEGA_M*(1+zm)*(1+zm)*(1+zm)+OMEGA_L);
    sum+=Wm*Wm*Pk[idx]*C_LIGHT*dz/(H*dA*dA+1e-60);}
  return sum;}

/* ---- L6: Canonical Anisotropy ---- */

double cmb_primary_anisotropy_uK(int l){
  if(l<2)return 0.0;
  double As=2.1e-9,ns=0.965;
  double Cl=As*pow((double)l/100.0,ns-1.0)*1.0e12;
  double x=log10((double)l);
  if(l>30&&l<1000)Cl*=(1.0+0.5*exp(-(x-2.3)*(x-2.3)/0.02));
  if(l>1000)Cl*=exp(-pow((double)l/1400.0,1.2));
  return sqrt(l*(l+1.0)/(2.0*M_PI)*Cl)*1.0e-6;}

CMBAngularPowerSpectrum cmb_power_spectrum_TT(int l_max){
  CMBAngularPowerSpectrum cl;memset(&cl,0,sizeof(cl));
  if(l_max<2)return cl;cl.l_min=2;cl.l_max=l_max;int nl=l_max-1;
  cl.l_values=(double*)malloc(nl*sizeof(double));
  cl.C_l_TT=(double*)malloc(nl*sizeof(double));
  cl.C_l_TT_err=(double*)malloc(nl*sizeof(double));
  if(!cl.l_values||!cl.C_l_TT||!cl.C_l_TT_err)return cl;
  for(int l=2;l<=l_max;l++){int idx=l-2;cl.l_values[idx]=(double)l;
    double uK=cmb_primary_anisotropy_uK(l);
    cl.C_l_TT[idx]=uK*uK*1.0e12;
    cl.C_l_TT_err[idx]=sqrt(2.0/(2.0*l+1.0))*cl.C_l_TT[idx];}
  return cl;}

double cmb_sw_plateau_amplitude(void){return 2.1e-9*3.0/M_PI*1.0e12;}

CMBAcousticPeaks cmb_find_acoustic_peaks(const CMBAngularPowerSpectrum*cl){
  CMBAcousticPeaks p;memset(&p,0,sizeof(p));
  if(!cl||!cl->C_l_TT)return p;int nl=cl->l_max-cl->l_min+1;
  p.peak_l=(int*)malloc(10*sizeof(int));
  p.peak_C_l=(double*)malloc(10*sizeof(double));
  p.peak_height_uK2=(double*)malloc(10*sizeof(double));
  if(!p.peak_l||!p.peak_C_l||!p.peak_height_uK2)return p;
  int nn=0;
  for(int i=1;i<nl-1&&nn<8;i++){
    if(cl->C_l_TT[i]>cl->C_l_TT[i-1]&&cl->C_l_TT[i]>cl->C_l_TT[i+1]){
      p.peak_l[nn]=(int)cl->l_values[i];p.peak_C_l[nn]=cl->C_l_TT[i];
      p.peak_height_uK2[nn]=cl->l_values[i]*(cl->l_values[i]+1)/(2*M_PI)*cl->C_l_TT[i];nn++;}}
  p.n_peaks=nn;p.sound_horizon_Mpc=cmb_sound_horizon_at_recombination();
  p.angular_diameter_distance_Mpc=cmb_angular_diameter_distance_LSS();return p;}

CMBSilkDamping cmb_silk_damping_compute(double ob,double oc,double H0,double zre){
  CMBSilkDamping sd;memset(&sd,0,sizeof(sd));
  double R=(oc+ob>0)?ob/(oc+ob):0.5;sd.damping_scale_Mpc=10.0*sqrt(R);
  double dA=cmb_angular_diameter_distance_LSS();
  sd.damping_multipole_l_D=(dA>0)?M_PI*dA/sd.damping_scale_Mpc:1400.0;
  sd.photon_diffusion_length_Mpc=sd.damping_scale_Mpc/sqrt(6.0);
  sd.optical_depth_at_recombination=0.0691*ob*H0/100.0*sqrt(oc+ob);return sd;}

CMBTransferFunction cmb_transfer_function(int l,int nk,const double*kMpc){
  CMBTransferFunction tf;memset(&tf,0,sizeof(tf));tf.l=l;tf.n_k=nk;
  if(nk<=0||!kMpc)return tf;
  tf.k_Mpc=(double*)malloc(nk*sizeof(double));
  tf.Delta_l=(double*)malloc(nk*sizeof(double));
  if(!tf.k_Mpc||!tf.Delta_l)return tf;memcpy(tf.k_Mpc,kMpc,nk*sizeof(double));
  double rs=cmb_sound_horizon_at_recombination();
  for(int i=0;i<nk;i++){double krs=kMpc[i]*rs;
    tf.Delta_l[i]=(krs>1e-10)?sin(krs)/krs:1.0;
    tf.Delta_l[i]*=exp(-kMpc[i]*kMpc[i]*0.01);}return tf;}

double cmb_theta_rms_arcmin(double fwhm){
  double s=fwhm/60.0*M_PI/180.0/(2.0*sqrt(2.0*log(2.0)));return CMB_T0_K*1e-5*s;}

CMBTemperatureMap cmb_map_simulate_gaussian(int ns,const CMBAngularPowerSpectrum*cl){
  CMBTemperatureMap m;memset(&m,0,sizeof(m));if(ns<1||!cl)return m;
  m.n_side=ns;m.n_pix=12*ns*ns;
  m.delta_T_over_T=(double*)calloc(m.n_pix,sizeof(double));
  m.theta_rad=(double*)malloc(m.n_pix*sizeof(double));
  m.phi_rad=(double*)malloc(m.n_pix*sizeof(double));
  if(!m.delta_T_over_T||!m.theta_rad||!m.phi_rad)return m;
  for(int i=0;i<m.n_pix;i++){m.theta_rad[i]=M_PI*(i+0.5)/m.n_pix;m.phi_rad[i]=2*M_PI*i/m.n_pix;}
  m.noise_rms=1e-6;m.fwhm_arcmin=5.0;return m;}

/* ---- Extended: Effective Photon Temperature & Relativistic Effects ---- */

double cmb_effective_temperature_evolution(double z, double y_injection) {
    double T_std = cmb_temperature_at_redshift(z);
    return T_std * (1.0 + y_injection * 0.25);
}

double cmb_photon_energy_density_redshift(double z) {
    double T = cmb_temperature_at_redshift(z);
    return cmb_energy_density(T);
}

double cmb_radiation_density_parameter(double z) {
    double T = cmb_temperature_at_redshift(z);
    double rho_gamma = cmb_energy_density(T) / (C_LIGHT * C_LIGHT);
    double H0_s = H0_KM_S_MPC * KM_TO_M / MPC_TO_M;
    double rho_crit = 3.0 * H0_s * H0_s / (8.0 * M_PI * 6.67430e-11);
    return rho_gamma / rho_crit;
}

double cmb_matter_radiation_equality_redshift(void) {
    double omega_m = OMEGA_M;
    double omega_r = 8.0e-5;
    return omega_m / omega_r - 1.0;
}

double cmb_temperature_fluctuation_rms(double l_max) {
    double sum = 0.0;
    for (int l = 2; l <= (int)l_max; l++) {
        double Cl = cmb_primary_anisotropy_uK(l);
        sum += (2.0 * l + 1.0) * Cl * Cl;
    }
    return sqrt(sum / (4.0 * M_PI)) * 1e6;
}

double cmb_photon_to_baryon_ratio(void) {
    double n_gamma = cmb_photon_number_density(CMB_T0_K);
    double n_baryon = 2.5e-7;
    return n_baryon / (n_gamma + 1e-30);
}

double cmb_radiation_to_matter_density_ratio(double z) {
    double rho_gamma = cmb_energy_density(cmb_temperature_at_redshift(z)) / (C_LIGHT*C_LIGHT);
    double rho_m = OMEGA_M * 3.0 * (H0_KM_S_MPC*KM_TO_M/MPC_TO_M)*(H0_KM_S_MPC*KM_TO_M/MPC_TO_M)/(8.0*M_PI*6.67430e-11) * (1+z)*(1+z)*(1+z);
    return (rho_m>0)?rho_gamma/rho_m:1e10;
}

double cmb_photon_entropy_per_baryon(void) {
    double s_gamma = cmb_entropy_density(CMB_T0_K);
    double n_b = 2.5e-7 * 1e6;
    return s_gamma / (KB * n_b + 1e-30);
}

double cmb_sound_speed_baryon_photon(double z) {
    double R = 3.0 * OMEGA_M * 0.15 / (4.0 * OMEGA_GAMMA_H2 / (H0_KM_S_MPC/100.0)/(H0_KM_S_MPC/100.0) * (1.0+z) + 1e-30);
    return C_LIGHT / sqrt(3.0 * (1.0 + R));
}

double cmb_sound_horizon_at_z(double z) {
    double c_s = cmb_sound_speed_baryon_photon(z);
    double H0_s = H0_KM_S_MPC * KM_TO_M / MPC_TO_M;
    double integral = 0.0;
    int steps = 5000;
    double dz = (1e6 - z) / steps;
    for (int i = 0; i < steps; i++) {
        double zz = z + (i + 0.5) * dz;
        double zp1 = 1.0 + zz;
        double E = sqrt(OMEGA_M * zp1*zp1*zp1 + OMEGA_R * zp1*zp1*zp1*zp1 + OMEGA_L);
        double H = H0_s * E;
        integral += c_s * dz / (zp1 * H);
    }
    return integral / MPC_TO_M;
}

double cmb_angular_diameter_distance(double z) {
    double H0_s = H0_KM_S_MPC * KM_TO_M / MPC_TO_M;
    double integral = 0.0;
    int steps = 5000;
    double dz = z / steps;
    for (int i = 0; i < steps; i++) {
        double zz = (i + 0.5) * dz;
        double zp1 = 1.0 + zz;
        double E = sqrt(OMEGA_M * zp1*zp1*zp1 + OMEGA_L + OMEGA_R * zp1*zp1*zp1*zp1);
        integral += C_LIGHT * dz / (H0_s * E);
    }
    return integral / (MPC_TO_M * (1.0 + z));
}

double cmb_luminosity_distance(double z) {
    double dA = cmb_angular_diameter_distance(z);
    return dA * (1.0 + z) * (1.0 + z);
}

double cmb_comoving_distance(double z) {
    double dA = cmb_angular_diameter_distance(z);
    return dA * (1.0 + z);
}

/* ---- Extended: CMB Spectrum Features & Foregrounds ---- */

double cmb_cosmic_variance_limited_error(int l, double C_l, double f_sky) {
    if (f_sky <= 0.0) return 0.0;
    return C_l * sqrt(2.0 / ((2.0*l+1.0) * f_sky));
}

double cmb_instrument_noise_power_spectrum(double sigma_T_uK_arcmin, double fwhm_arcmin, int l) {
    double theta_fwhm = fwhm_arcmin / 60.0 * M_PI / 180.0;
    double sigma_b = theta_fwhm / sqrt(8.0 * log(2.0));
    double ell_fac = (double)(l * (l + 1));
    double beam = exp(-ell_fac * sigma_b * sigma_b);
    double white_noise = sigma_T_uK_arcmin * sigma_T_uK_arcmin;
    return (beam > 0.0) ? white_noise / beam : 1e10;
}

double cmb_beam_window_function(double fwhm_arcmin, int l) {
    double sigma_b = (fwhm_arcmin / 60.0 * M_PI / 180.0) / sqrt(8.0 * log(2.0));
    return exp(-(double)(l * (l + 1)) * sigma_b * sigma_b);
}

double cmb_healpix_pixel_window(int l, int n_side) {
    if (l < 2 || n_side < 1) return 1.0;
    double theta_pix = sqrt(4.0 * M_PI / (12.0 * n_side * n_side));
    double x = (double)l * theta_pix;
    if (x < 0.01) return 1.0 - x*x/12.0;
    return 2.0 * sin(x/2.0) / x;
}

double cmb_foreground_power_law_spectrum(int l, double A, double alpha, double l_pivot) {
    if (l < 2) return 0.0;
    return A * pow((double)l / l_pivot, alpha);
}

double cmb_thermal_dust_spectrum(int l, double A_dust, double T_dust) {
    if (l < 2) return 0.0;
    double nu_eff = 150.0;
    double x = PLANCK_H * nu_eff*1e9 / (KB * T_dust);
    if (x > 700.0) return 0.0;
    double dust_factor = x * x * x / (exp(x) - 1.0);
    return A_dust * pow((double)l / 200.0, -2.4) * dust_factor;
}

double cmb_synchrotron_spectrum(int l, double A_sync, double alpha_sync) {
    if (l < 2) return 0.0;
    return A_sync * pow((double)l / 100.0, alpha_sync);
}

double cmb_free_free_spectrum(int l, double EM) {
    if (l < 2) return 0.0;
    return EM * 1e-6 / ((double)l * (l + 1.0));
}

double cmb_radio_point_source_spectrum(int l, double A_ps) {
    if (l < 2) return 0.0;
    return A_ps * (double)(l * l) / (3000.0 * 3000.0);
}

/* ---- CMB Likelihood & Parameter Estimation ---- */

double cmb_chi_squared_spectrum(const double *C_l_obs, const double *C_l_th, const double *C_l_err, int n_l) {
    if (n_l < 1 || C_l_obs==NULL || C_l_th==NULL || C_l_err==NULL) return 0.0;
    double chi2 = 0.0;
    for (int i = 0; i < n_l; i++) {
        double diff = C_l_obs[i] - C_l_th[i];
        if (C_l_err[i] > 0.0) chi2 += diff * diff / (C_l_err[i] * C_l_err[i]);
    }
    return chi2;
}

double cmb_log_likelihood_gaussian(const double *C_l_obs, const double *C_l_th, const double *C_l_err, int n_l) {
    double chi2 = cmb_chi_squared_spectrum(C_l_obs, C_l_th, C_l_err, n_l);
    double logdet = 0.0;
    for (int i = 0; i < n_l; i++) {
        if (C_l_err[i] > 0.0) logdet += log(C_l_err[i] * C_l_err[i]);
    }
    return -0.5 * (chi2 + logdet + n_l * log(2.0 * M_PI));
}

double cmb_chi_squared_parameter_H0(double H0_test) {
    double diff = (H0_test - H0_KM_S_MPC) / 0.5;
    return diff * diff;
}

double cmb_chi_squared_parameter_Om(double Om_test) {
    double diff = (Om_test - OMEGA_M) / 0.007;
    return diff * diff;
}

double cmb_chi_squared_parameter_sigma8(double s8_test) {
    double s8_ref = 0.811;
    double diff = (s8_test - s8_ref) / 0.006;
    return diff * diff;
}

double cmb_derived_parameter_t0_Gyr(double H0, double Om, double OL) {
    double H0_s = H0 * KM_TO_M / MPC_TO_M;
    double integral = 0.0;
    int steps = 1000;
    double z_max = 1000.0;
    double dz = z_max / steps;
    for (int i = 0; i < steps; i++) {
        double z = (i + 0.5) * dz;
        double zp1 = 1.0 + z;
        double E = sqrt(Om*zp1*zp1*zp1 + OL);
        integral += dz / (zp1 * E);
    }
    return integral / (H0_s * GYR_TO_S);
}

double cmb_derived_parameter_z_reionization(double tau) {
    return 0.5 + 20.0 * tau;
}

double cmb_derived_parameter_theta_star_100(double H0, double Om, double OL) {
    double rs = cmb_sound_horizon_at_recombination();
    double dA = cmb_angular_diameter_distance_LSS();
    return 100.0 * rs / (dA + 1e-30);
}

double cmb_fisher_matrix_element(double dCl_dp_i, double dCl_dp_j, double Cl_err, int l) {
    if (Cl_err <= 0.0) return 0.0;
    double factor = (2.0 * l + 1.0) / 2.0;
    return factor * dCl_dp_i * dCl_dp_j / (Cl_err * Cl_err);
}
