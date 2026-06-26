/* cmb_blackbody.h */
#ifndef CMB_BLACKBODY_H
#define CMB_BLACKBODY_H
#include <math.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#ifdef __cplusplus
extern "C" {
#endif
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define CMB_T0_K 2.7255
#define PLANCK_H 6.62607015e-34
#define KB 1.380649e-23
#define C_LIGHT 299792458.0
#define SIGMA_SB 5.670374419e-8
#define RAD_A 7.5657e-16
#define SIGMA_T 6.6524587321e-29
#define M_E 9.1093837015e-31
#define MEC2 8.187105776e-14
#define CMB_PEAK_GHZ 160.23
#define CMB_N0_CM3 410.7
#define WIEN_LAMBDA 2.897771955e-3
#define WIEN_NU 5.878925757e10
#define ZETA3 1.2020569031595942854
#define Z_REC 1100.0
#define H0_KM_S_MPC 67.4
#define OMEGA_M 0.315
#define OMEGA_L 0.685
#define GYR_TO_S 3.15576e16

/* CMBBlackbody - CMB photon gas EOS w=1/3 */

#define CMB_T0_UNCERTAINTY 0.0006
#define HBAR 1.054571817e-34
#define CMB_PEAK_MM 1.871
#define CMB_EDENS_JM3 4.17e-14
#define OMEGA_GAMMA_H2 2.473e-5
#define T_REC 3000.0
#define OMEGA_R 9.2e-5
#define KM_TO_M 1000.0
#define MPC_TO_M 3.085677581e22
#define EV_TO_J 1.602176634e-19
typedef struct {
    double temperature;
    double redshift;
    double temperature_at_z;
    double energy_density;
    double number_density;
    double entropy_density;
    double pressure;
    double energy_density_ev_cm3;
    double mean_photon_energy_ev;
} CMBBlackbody;

/* CMBSpectralDistortion - Spectral distortions */
typedef struct {
    double mu_amplitude;
    double y_amplitude;
    double delta_eps_over_eps;
    double injection_redshift;
    int distortion_type;
    double rms_deviation_ppm;
} CMBSpectralDistortion;

/* CMBFrequencyBand - Instrument band */
typedef struct {
    double nu_center_ghz;
    double nu_low_hz;
    double nu_high_hz;
    double fractional_bw;
    double transmission;
    double sensitivity_uk_arcmin;
    double fwhm_arcmin;
    char band_label[16];
} CMBFrequencyBand;

/* CMBPhotonStatistics - Bose-Einstein stats */
typedef struct {
    double mean_occupation_peak;
    double photon_energy_mean_ev;
    double photon_energy_rms_ev;
    double variance_factor;
    double peak_B_nu_MJy_sr;
    double peak_B_nu_W_m2_sr_Hz;
    double mean_occupation_100ghz;
    double mean_occupation_217ghz;
    double mean_occupation_353ghz;
} CMBPhotonStatistics;

/* CMBThermodynamicHistory - Thermal evolution */
typedef struct {
    double z;
    double a;
    double T_K;
    double t_age_gyr;
    double t_lookback_gyr;
    double H_kms_Mpc;
    double dH_gpc;
    double rho_gamma_kg_m3;
    double rho_gamma_over_rho_crit;
    double photon_mean_free_path_m;
} CMBThermodynamicHistory;

/* CMBBlackbodyFit - Spectral fit */
typedef struct {
    double best_fit_T0;
    double best_fit_T0_err;
    double chi_squared_per_dof;
    double rms_residual_ppm;
    double residual_at_peak_ppm;
    double mu_upper_limit;
    double y_upper_limit;
} CMBBlackbodyFit;

double cmb_spectral_radiance_nu(double nu_Hz, double T_K);
double cmb_spectral_radiance_lambda(double lambda_m, double T_K);
double cmb_dimensionless_planck(double x);
double cmb_photon_occupation_num(double nu_Hz, double T_K);
double cmb_d_planck_dx(double x);
double cmb_spectral_distortion_func(double x);
double cmb_spectral_distortion_small_x(double x);
double cmb_d2_planck_dx2(double x);
double cmb_energy_density(double T_K);
double cmb_photon_number_density(double T_K);
double cmb_entropy_density(double T_K);
double cmb_radiation_pressure(double T_K);
double cmb_wien_peak_wavelength(double T_K);
double cmb_wien_peak_frequency(double T_K);
double cmb_rayleigh_jeans_nu(double nu_Hz, double T_K);
double cmb_wien_approx_nu(double nu_Hz, double T_K);
double cmb_band_averaged_radiance(double nu_low_Hz, double nu_high_Hz, double T_K);
double cmb_brightness_temperature(double nu_Hz, double B_meas);
double cmb_antenna_temperature(double nu_Hz, double B_nu);
double cmb_thermo_to_antenna_conversion(double nu_Hz);
double cmb_color_correction(double nu_Hz, double spectral_index);
double cmb_adaptive_simpson(double (*f)(double, void*), void *p, double a, double b, double tol, int max_depth);
CMBBlackbody cmb_blackbody_init(void);
double cmb_temperature_at_redshift(double z);
double cmb_cosmic_time(double z);
CMBThermodynamicHistory cmb_thermal_history(double z);
double cmb_mu_distortion(double delta_eps_frac);
double cmb_y_distortion(double delta_eps_frac);
CMBPhotonStatistics cmb_photon_statistics_full(double T_K);
CMBBlackbodyFit cmb_blackbody_fit(int n, const double *nu, const double *B_meas, const double *B_err);

/* Cosmological distance measures */
double cmb_hubble_parameter_at_z(double z);
double cmb_angular_diameter_distance(double z);
double cmb_comoving_distance(double z);
double cmb_luminosity_distance(double z);
double cmb_comoving_volume(double z);
double cmb_distance_modulus(double z);

#ifdef __cplusplus
}
#endif
#endif