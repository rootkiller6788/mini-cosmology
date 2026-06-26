/**
 * @file cmb_cosmology.h
 * @brief Cosmological distances, times, background evolution in flat LCDM
 * Refs: Hogg (1999), Dodelson & Schmidt Ch.2, Planck 2018, MIT 8.942
 * Knowledge: L1(H0,Omega,distance) L2(Friedmann) L4(Einstein-FLRW)
 *            L5(numerical integration) L6(LCDM cosmology)
 */
#ifndef CMB_COSMOLOGY_H
#define CMB_COSMOLOGY_H

/** Flat LCDM cosmological parameters */
typedef struct {
    double H0;            /* Hubble constant [km/s/Mpc] */
    double h;             /* h = H0/100 */
    double Omega_m;       /* matter density */
    double Omega_b;       /* baryon density */
    double Omega_cdm;     /* CDM density */
    double Omega_Lambda;  /* dark energy density */
    double Omega_k;       /* curvature (0=flat) */
    double Omega_gamma;   /* radiation density */
    double Omega_nu;      /* neutrino density */
    double T_cmb;         /* CMB temp [K] */
    double N_eff;         /* effective neutrino species */
    double w0;            /* dark energy EoS */
    double wa;            /* EoS evolution */
} CosmologicalParams;

/** Distance measures at redshift z */
typedef struct {
    double chi;           /* comoving distance [Mpc] */
    double D_M;           /* transverse comoving [Mpc] */
    double D_A;           /* angular diameter [Mpc] */
    double D_L;           /* luminosity [Mpc] */
    double D_V;           /* volume-averaged [Mpc] */
    double z;
} CosmologicalDistances;

/** Cosmological times at redshift z */
typedef struct {
    double t_age;         /* age at z [Gyr] */
    double t_lookback;    /* lookback time [Gyr] */
    double eta;           /* conformal time [Mpc] */
    double z;
} CosmologicalTimes;

/* ===== Initialization ===== */

/** Planck 2018 TT+lowE best-fit flat LCDM */
void cmb_cosmology_init_planck2018(CosmologicalParams *cp);

/** Custom parameter initialization */
void cmb_cosmology_init(CosmologicalParams *cp,
                         double H0, double Omega_m, double Omega_b,
                         double T_cmb, double w0, double wa);

/* ===== Hubble Parameter ===== */

/** H(z) = H0*sqrt(Omega_m*(1+z)^3 + Omega_r*(1+z)^4 + Omega_DE*f(z) + Omega_k*(1+z)^2) */
double cmb_hubble_z(double z, const CosmologicalParams *cp);

/** E(z) = H(z)/H0 */
double cmb_efunc(double z, const CosmologicalParams *cp);

/* ===== Distances (L1,L2,L5) ===== */

/** Comoving distance: chi(z) = integral_0^z c/H(z') dz'   [Mpc] */
double cmb_comoving_distance(double z, const CosmologicalParams *cp, int n_int);

/** Transverse comoving: D_M(z) */
double cmb_transverse_comoving_distance(double z, const CosmologicalParams *cp,
                                         int n_int);

/** Angular diameter: D_A = D_M/(1+z)  [Mpc] */
double cmb_angular_diameter_distance(double z, const CosmologicalParams *cp,
                                      int n_int);

/** Luminosity: D_L = (1+z)*D_M  [Mpc] */
double cmb_luminosity_distance(double z, const CosmologicalParams *cp, int n_int);

/** Distance modulus: mu = 5*log10(D_L/pc) - 5 */
double cmb_distance_modulus(double z, const CosmologicalParams *cp, int n_int);

/** dV/dz/dOmega = D_M^2 * c*(1+z)^2 / H(z)  [Mpc^3/sr] */
double cmb_differential_comoving_volume(double z, const CosmologicalParams *cp);

/* ===== Times (L1,L5) ===== */

/** Age at z: t(z) = integral_z^inf dz'/((1+z') H(z'))  [Gyr] */
double cmb_age_at_z(double z, const CosmologicalParams *cp, int n_int);

/** Lookback: t_L(z) = t(0) - t(z)  [Gyr] */
double cmb_lookback_time(double z, const CosmologicalParams *cp, int n_int);

/** Conformal time: eta(z) = integral_z^inf c/H(z') dz'  [Mpc] */
double cmb_conformal_time(double z, const CosmologicalParams *cp, int n_int);

/** Age of universe today [Gyr] */
double cmb_age_today(const CosmologicalParams *cp, int n_int);

/** Time to recombination [kyr] */
double cmb_time_to_recombination(const CosmologicalParams *cp);

/* ===== Recombination (L1,L2) ===== */

/** Recombination z from fitting formula (Hu & Sugiyama 1996) */
double cmb_z_recombination(double Omega_b_h2, double Omega_m_h2);

/** Baryon drag z */
double cmb_z_drag(double Omega_b_h2, double Omega_m_h2);

/** Matter-radiation equality: 1+z_eq = Omega_m/Omega_r */
double cmb_z_equality(const CosmologicalParams *cp);

/* ===== Derived Parameters ===== */

double cmb_omega_m_h2(const CosmologicalParams *cp);
double cmb_omega_b_h2(const CosmologicalParams *cp);

/** Omega_r*h^2 = 4.15e-5 * (T_cmb/2.7255)^4 * (1 + 0.2271*N_eff) */
double cmb_omega_r_h2(double T_cmb, double N_eff);

/** Distance to LSS: D_A(z_rec) [Mpc] */
double cmb_distance_to_lss(const CosmologicalParams *cp, int n_int);

/** Sound horizon at LSS (approximate) [Mpc] */
double cmb_sound_horizon_lss(const CosmologicalParams *cp);

/** Acoustic scale: theta_* = r_s / D_A [rad] */
double cmb_acoustic_scale(const CosmologicalParams *cp, int n_int);

/** Shift parameter: R = sqrt(Omega_m)*H0*(1+z_rec)*D_A(z_rec)/c */
double cmb_shift_parameter(const CosmologicalParams *cp, int n_int);

/** Peak scale: l_A = pi * D_A(z_rec) / r_s */
double cmb_acoustic_peak_scale(const CosmologicalParams *cp, int n_int);

/** Hubble time: t_H = 1/H0 [Gyr] */
double cmb_hubble_time(double H0);

/** Critical density: rho_crit = 3*H0^2/(8*pi*G) [kg/m3] */
double cmb_critical_density(double H0);

#endif /* CMB_COSMOLOGY_H */
