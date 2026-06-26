/**
 * @file cmb_core.h
 * @brief CMB core definitions: blackbody spectrum, temperature, constants
 * Refs: Fixsen 2009, Dodelson & Schmidt 2020 Ch.9, MIT 8.942
 * Knowledge: L1-L4 (BB spectrum, Planck law, relic radiation, photon entropy)
 */
#ifndef CMB_CORE_H
#define CMB_CORE_H
#include <stddef.h>

/* ===== Physical Constants (CODATA 2018 / PDG 2022) ===== */
#define CMB_K_B        1.380649e-23   /* Boltzmann constant [J/K] */
#define CMB_H_PLANCK   6.62607015e-34 /* Planck constant [J*s] */
#define CMB_C_LIGHT    2.99792458e8   /* Speed of light [m/s] */
#define CMB_G_NEWTON   6.67430e-11    /* Newton G [m3/(kg*s2)] */
#define CMB_SIGMA_T    6.65245873e-29 /* Thomson cross section [m2] */
#define CMB_M_E        9.1093837015e-31  /* Electron mass [kg] */
#define CMB_M_P        1.67262192369e-27 /* Proton mass [kg] */
#define CMB_HBAR_C     3.161526e-26      /* hbar*c = h*c/(2*pi) [J*m] */
#define CMB_SIGMA_SB   5.670374419e-8    /* Stefan-Boltzmann [W/(m2*K4)] */
#define CMB_A_RAD      7.5657e-16        /* Radiation constant a=4*sigma/c [J/(m3*K4)] */
#define CMB_MPC_TO_M   3.085677581e22    /* Mpc to meters */
#define CMB_EV_TO_J    1.602176634e-19   /* eV to Joules */
#define CMB_PI          3.14159265358979323846

/* ===== CMB Observational Constants (Planck 2018, Fixsen 2009) ===== */
#define CMB_T0         2.7255      /* Monopole temperature [K] */
#define CMB_DIPOLE_AMP 3.362e-3    /* Dipole DT amplitude [K] */
#define CMB_V_PECULIAR 3.697e5     /* Solar v relative to CMB [m/s] */
#define CMB_DIPOLE_L   264.021     /* Dipole direction l [deg] */
#define CMB_DIPOLE_B   48.253      /* Dipole direction b [deg] */
#define CMB_N_GAMMA_CM3 410.7      /* Photon number density [cm-3] */
#define CMB_Z_REC      1089.9      /* Recombination redshift */
#define CMB_Z_EQ       3402.0      /* Matter-radiation equality z */
#define CMB_Z_REION    7.7         /* Reionization redshift */
#define CMB_TAU_REION  0.054       /* Optical depth to reionization */
#define CMB_H0         67.4        /* Hubble constant [km/s/Mpc] */
#define CMB_H_LITTLE   0.674       /* Reduced Hubble h=H0/100 */
#define CMB_R_S_DRAG   147.1       /* Sound horizon at drag [Mpc] */
#define CMB_D_A_STAR   13.81       /* D_A to LSS [Mpc] */
#define CMB_THETA_STAR 0.01041     /* Acoustic scale [rad] */
#define CMB_L_SILK     1100.0      /* Silk damping multipole */
#define CMB_A_S        2.100e-9    /* Primordial A_s (Planck 2018) */
#define CMB_N_S        0.9649      /* Scalar spectral index n_s */
#define CMB_K_PIVOT    0.05        /* Pivot scale [Mpc-1] */

/* ============ L1 Typedefs ============ */

/** CMB temperature components: monopole + dipole + RMS fluctuations */
typedef struct {
    double T0;          /* monopole [K] */
    double dipole_amp;  /* dipole DT [K] */
    double dipole_l;    /* dipole direction l [deg] */
    double dipole_b;    /* dipole direction b [deg] */
    double rms;         /* anisotropy RMS [uK] */
    double sigma;       /* pixel sigma [uK] */
} CMBTemperature;

/** CMB blackbody intensity spectrum I_nu(nu, T) */
typedef struct {
    double nu_low, nu_high;
    size_t n_points;
    double *nu;
    double *intensity;
    double *brightness_T;
    double T_cmb;
} BlackbodySpectrum;

/** CMB kinematic dipole from solar system motion */
typedef struct {
    double v_amplitude;   /* v_pec [m/s] */
    double beta;          /* v/c */
    double delta_T_T;     /* DT/T amplitude */
    double l_dir, b_dir;  /* direction [deg] */
    double quadrupole;    /* O(beta^2) quadrupole */
} CMBDipole;

/** CMB spectral energy distribution summary */
typedef struct {
    double peak_nu_I;      /* I_nu peak freq [Hz] (~160 GHz) */
    double peak_nu_u;      /* u_nu peak freq [Hz] (~213 GHz) */
    double peak_lambda;    /* I_lambda peak [m] (~1.06 mm) */
    double total_energy;   /* u = a*T^4 [J/m3] */
    double photon_density; /* n_gamma [m-3] */
    double mean_energy;    /* mean photon E [eV] */
    double entropy_density; /* s_gamma [J/K/m3] */
} CMBSED;

/* ============ API ============ */

void cmb_temperature_init(CMBTemperature *temp);
double cmb_spectral_radiance(double nu, double T);
double cmb_brightness_temperature(double nu, double I_nu);
double cmb_energy_density_per_freq(double nu, double T);
double cmb_total_energy_density(double T);
double cmb_photon_number_density(double T);
double cmb_entropy_density(double T);
double cmb_sz_y_parameter(double T_e, double n_e, double l_path);
double cmb_sz_spectral_function(double nu, double T_cmb);
double cmb_ksz_amplitude(double tau_T, double v_pec_radial);
int    cmb_blackbody_spectrum_init(BlackbodySpectrum *spec, double nu_low, double nu_high, size_t n, double T);
void   cmb_blackbody_spectrum_free(BlackbodySpectrum *spec);
double cmb_dimensionless_frequency(double nu, double T);
double cmb_wien_peak_wavelength(double T);
double cmb_wien_peak_frequency(double T);
double cmb_dipole_temperature_ratio(double v);
void   cmb_dipole_init(CMBDipole *dipole);
void   cmb_sed_summary(CMBSED *sed, double T);
double cmb_temperature_at_redshift(double z);
double cmb_rayleigh_jeans_limit(double nu, double T);
double cmb_wien_tail_limit(double nu, double T);
double cmb_dI_dT(double nu, double T);
double cmb_photon_baryon_ratio(double Omega_b_h2);

#endif /* CMB_CORE_H */
