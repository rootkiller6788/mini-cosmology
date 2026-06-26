
#include "dark_energy_model.h"
#include <math.h>
#include <stdio.h>

double comoving_distance(double z, const cosmology_params_t *p) {
    double DH = C_LIGHT_MPS/(p->h*100.0*1000.0/Mpc_TO_M)/Mpc_TO_M;
    int n = 2000;
    double dz = z/n;
    double integral = 0.0;
    for (int i = 0; i <= n; i++) {
        double zi = i*dz;
        double ai = 1.0/(1.0+zi);
        double Ei = sqrt(hubble_squared_normalized(ai,p));
        double fi = 1.0/Ei;
        double w = (i==0||i==n) ? 1.0 : (i%2==0?2.0:4.0);
        integral += w*fi;
    }
    integral *= dz/3.0;
    return DH * integral;
}

double transverse_comoving_distance(double z, const cosmology_params_t *p) {
    double DC = comoving_distance(z,p);
    double DH = C_LIGHT_MPS/(p->h*100.0*1000.0/Mpc_TO_M)/Mpc_TO_M;
    double Ok = p->Omega_k;
    if (fabs(Ok) < 1e-8) return DC;
    double sqrt_ok = sqrt(fabs(Ok));
    double x = sqrt_ok * DC / DH;
    if (Ok > 0) return DH/sqrt_ok * sinh(x);
    else return DH/sqrt_ok * sin(x);
}

double luminosity_distance(double z, const cosmology_params_t *p) {
    double DM = transverse_comoving_distance(z,p);
    return (1.0+z)*DM;
}

double angular_diameter_distance(double z, const cosmology_params_t *p) {
    double DM = transverse_comoving_distance(z,p);
    return DM/(1.0+z);
}

double distance_modulus(double z, const cosmology_params_t *p) {
    double DL = luminosity_distance(z,p);
    return 5.0*log10(DL) + 25.0;
}

double distance_modulus_dark_energy(double z, const cosmology_params_t *p) {
    return distance_modulus(z,p);
}

double dL_integrand(double z, const cosmology_params_t *p) {
    double a = 1.0/(1.0+z);
    double E = sqrt(hubble_squared_normalized(a,p));
    double DH = C_LIGHT_MPS/(p->h*100.0*1000.0/Mpc_TO_M)/Mpc_TO_M;
    return DH * (1.0+z) / E;
}

double D_V(double z, const cosmology_params_t *p) {
    double DM = transverse_comoving_distance(z,p);
    double DH_val = C_LIGHT_MPS/(p->h*100.0*1000.0/Mpc_TO_M)/Mpc_TO_M;
    double a = 1.0/(1.0+z);
    double Ez = sqrt(hubble_squared_normalized(a,p));
    double DH_z = DH_val/Ez;
    return pow(z*DM*DM*DH_z, 1.0/3.0);
}

double D_M(double z, const cosmology_params_t *p) {
    return transverse_comoving_distance(z,p);
}

double D_H(double z, const cosmology_params_t *p) {
    double DH = C_LIGHT_MPS/(p->h*100.0*1000.0/Mpc_TO_M)/Mpc_TO_M;
    double a = 1.0/(1.0+z);
    double Ez = sqrt(hubble_squared_normalized(a,p));
    return DH/Ez;
}

void alcock_paczynski(double z, const cosmology_params_t *p, double *F_AP_par, double *F_AP_perp) {
    cosmology_params_t fid;
    cosmology_params_planck2018(&fid);
    *F_AP_par = D_H(z,p) / D_H(z,&fid);
    *F_AP_perp = D_M(z,p) / D_M(z,&fid);
}

double comoving_volume_element(double z, const cosmology_params_t *p) {
    double DH = C_LIGHT_MPS/(p->h*100.0*1000.0/Mpc_TO_M)/Mpc_TO_M;
    double DA = angular_diameter_distance(z,p);
    double a = 1.0/(1.0+z);
    double Ez = sqrt(hubble_squared_normalized(a,p));
    return DH*(1.0+z)*(1.0+z)*DA*DA/Ez;
}

double comoving_volume(double z, const cosmology_params_t *p) {
    int n = 1000;
    double dz = z/n;
    double vol = 0.0;
    for (int i = 0; i <= n; i++) {
        double zi = i*dz;
        double dV = comoving_volume_element(zi,p);
        double w = (i==0||i==n) ? 1.0 : (i%2==0?2.0:4.0);
        vol += w * dV;
    }
    vol *= dz/3.0;
    return vol * 4.0*M_PI;
}

double lensing_optical_depth(double z_source, const cosmology_params_t *p) {
    double DA_s = angular_diameter_distance(z_source,p);
    int n = 500;
    double dz = z_source/n;
    double tau = 0.0;
    for (int i = 0; i <= n; i++) {
        double zl = i*dz;
        double DA_l = angular_diameter_distance(zl,p);
        if (DA_l < 1e-10) continue;
        double DA_ls_simple = DA_s - DA_l;
        if (DA_ls_simple < 0) DA_ls_simple = 0;
        double integrand = (1.0+zl)*(1.0+zl)*DA_l*DA_ls_simple/DA_s;
        double w = (i==0||i==n) ? 1.0 : (i%2==0?2.0:4.0);
        tau += w * integrand;
    }
    tau *= dz/3.0;
    return 1.5 * p->Omega_m * tau;
}


double proper_distance(double z, const cosmology_params_t *p) {
    double DC = comoving_distance(z, p);
    return DC/(1.0+z);
}

double lookback_time_Gyr(double z, const cosmology_params_t *p) {
    double H0_kmsMpc = p->h*100.0;
    double t_H_Gyr = (Mpc_TO_M/1000.0)/H0_kmsMpc/31556952.0/1e9;
    int n = 1000; double dz = z/n; double sum = 0.0;
    for (int i = 0; i <= n; i++) {
        double zi = i*dz; double ai = 1.0/(1.0+zi);
        double Ei = sqrt(hubble_squared_normalized(ai,p));
        double fi = 1.0/((1.0+zi)*Ei);
        sum += ((i==0||i==n)?1.0:(i%2==0?2.0:4.0))*fi;
    }
    return t_H_Gyr*sum*dz/3.0;
}

double diff_comoving_volume(double z, double dz, const cosmology_params_t *p) {
    double dV_dz = comoving_volume_element(z, p);
    return dV_dz * dz;
}

double angular_scale(double z, double physical_size_kpc, const cosmology_params_t *p) {
    double DA_Mpc = angular_diameter_distance(z, p);
    if (DA_Mpc < 1e-30) return 0.0;
    return (physical_size_kpc/1000.0)/DA_Mpc * 206265.0;
}

double luminosity_distance_modulus_relation(double DL_Mpc) {
    return 5.0*log10(DL_Mpc) + 25.0;
}

double distance_dual_check(double z, const cosmology_params_t *p) {
    double DL = luminosity_distance(z, p);
    double DA = angular_diameter_distance(z, p);
    double ratio = DL/((1.0+z)*(1.0+z)*DA);
    return ratio;
}

double peak_luminosity_distance(double z, double DL_Mpc) {
    return DL_Mpc * (1.0+z);
}

double etherington_reciprocity_test(double z, const cosmology_params_t *p) {
    double DL = luminosity_distance(z, p);
    double DA = angular_diameter_distance(z, p);
    return DL/((1.0+z)*(1.0+z)*DA);
}

double hubble_parameter_at_z_si(double z, const cosmology_params_t *p) {
    double H_kmsMpc = hubble_z(z, p);
    return H_kmsMpc * 1000.0 / Mpc_TO_M;
}

double dA_dz_numerical(double z, const cosmology_params_t *p) {
    double dz_eps = 0.001;
    double DA_plus = angular_diameter_distance(z+dz_eps, p);
    double DA_minus = angular_diameter_distance(z-dz_eps, p);
    return (DA_plus - DA_minus)/(2.0*dz_eps);
}

double dL_dz_numerical(double z, const cosmology_params_t *p) {
    double dz_eps = 0.001;
    double DL_plus = luminosity_distance(z+dz_eps, p);
    double DL_minus = luminosity_distance(z-dz_eps, p);
    return (DL_plus - DL_minus)/(2.0*dz_eps);
}

double distance_indicatrix(double z1, double z2, const cosmology_params_t *p) {
    return angular_diameter_distance(z1, p) * angular_diameter_distance(z2, p);
}

double transverse_scale_angle(double physical_scale_Mpc, double z, const cosmology_params_t *p) {
    double DA = angular_diameter_distance(z, p);
    if (DA < 1e-30) return 0.0;
    return physical_scale_Mpc/DA;
}

double radial_scale_redshift(double physical_scale_Mpc, double z, const cosmology_params_t *p) {
    double a = 1.0/(1.0+z);
    double E = sqrt(hubble_squared_normalized(a, p));
    double DH = C_LIGHT_MPS/(p->h*100.0*1000.0/Mpc_TO_M)/Mpc_TO_M;
    return physical_scale_Mpc*E/DH*(1.0+z);
}

double flux_to_luminosity(double flux_Wm2, double DL_m) {
    return flux_Wm2*4.0*M_PI*DL_m*DL_m;
}

double apparent_magnitude_to_flux(double m) {
    return pow(10.0, -0.4*(m+48.6));
}

double absolute_magnitude_k_correction(double m, double DL_Mpc, double K_corr) {
    return m - 5.0*log10(DL_Mpc) - 25.0 - K_corr;
}

double k_correction_approx(double z, double alpha_nu) {
    return -2.5*(alpha_nu+1.0)*log10(1.0+z);
}

double evolution_correction(double z, double epsilon) {
    return epsilon*z;
}

double distance_modulus_with_corrections(double z, const cosmology_params_t *p, double K, double E_corr) {
    double mu = distance_modulus(z, p);
    return mu + K + E_corr;
}
