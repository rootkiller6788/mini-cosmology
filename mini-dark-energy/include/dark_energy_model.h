
/**
 * @file dark_energy_model.h
 * @brief Dark energy model definitions, structs, and API.
 *
 * L1 Definitions:  DE model types, cosmological parameter set, EoS structs,
 *                  SN/BAO data points, statefinder, cosmography, CPL.
 * L2 Core Concepts: Lambda, quintessence, phantom, thawing/freezing,
 *                   Hubble evolution, critical density.
 * L3 Math Structures: Scalar field dynamics, distance measures,
 *                     growth factor ODE, Fisher matrix, statefinder.
 *
 * Refs:
 *   Dodelson & Schmidt, Modern Cosmology (2020)
 *   Amendola & Tsujikawa, Dark Energy (2010)
 *   Copeland, Sami & Tsujikawa, IJMPD 15, 1753 (2006)
 *   Planck Collaboration, A&A 641, A6 (2020)
 *   Riess et al., ApJL 934, L7 (2022) [SH0ES H0]
 *   DESI Collaboration, arXiv:2404.03002 (2024)
 */
#ifndef DARK_ENERGY_MODEL_H
#define DARK_ENERGY_MODEL_H
#include <stddef.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * Fundamental Constants (CODATA 2018, Planck 2018)
 * ================================================================ */
#define C_LIGHT_MPS          299792458.0
#define G_NEWTON_M3KG1S2     6.67430e-11
#define H0_PLANCK_2018       67.4
#define H0_SH0ES_2022        73.04
#define Mpc_TO_M             3.085677581e22
#define KM_TO_M              1000.0
#define YEAR_TO_S            31556952.0
#define K_BOLTZMANN          1.380649e-23
#define M_PLANCK_EV          1.220890e28
#define RHO_CRIT0_SI         8.522e-10
#define OMEGA_M_PLANCK       0.3153
#define OMEGA_LAMBDA_PLANCK  0.6847
#define OMEGA_R_PLANCK       9.0e-5
#define OMEGA_K_PLANCK       0.0007
#define OMEGA_B_PLANCK       0.0493
#define SIGMA8_PLANCK        0.811
#define N_S_PLANCK           0.9649
#define T_CMB_PLANCK         2.7255
#define Z_EQ_PLANCK          3402.0
#define RHO_CRIT_H2          2.77536627e11
#define M_PL_REDUCED_EV      2.435e27

/* ================================================================
 * Model Type Enumeration (L1)
 * ================================================================ */
typedef enum {
    DE_MODEL_LCDM,
    DE_MODEL_WCDM,
    DE_MODEL_CPL,
    DE_MODEL_QUINTESSENCE,
    DE_MODEL_PHANTOM,
    DE_MODEL_KESSENCE,
    DE_MODEL_EARLY_DARK_ENERGY,
    DE_MODEL_INTERACTING_DE,
    DE_MODEL_DGP,
    DE_MODEL_FR,
    DE_MODEL_COUNT
} de_model_type_t;

typedef enum {
    THAWING_FREEZING_UNDEFINED,
    THAWING,
    FREEZING
} thawing_freezing_t;

/* ================================================================
 * Cosmological Parameters (L1)
 * ================================================================ */
typedef struct {
    double h;
    double Omega_m;
    double Omega_Lambda;
    double Omega_r;
    double Omega_k;
    double Omega_b;
    double w0;
    double wa;
    double sigma8;
    double n_s;
    double A_s;
    double tau_reio;
    double T_cmb;
    double N_eff;
    double sum_mnu;
    double Omega_de;
} cosmology_params_t;

/* ================================================================
 * Quintessence Scalar Field (L2, L3)
 * ================================================================ */
typedef enum {
    POTENTIAL_EXPONENTIAL,
    POTENTIAL_INVERSE_POWER,
    POTENTIAL_PNGB,
    POTENTIAL_SUGRA,
    POTENTIAL_DOUBLE_EXPONENTIAL,
    POTENTIAL_COUNT
} quintessence_potential_t;

typedef struct {
    double phi;
    double phi_dot;
    double H;
    double a;
    double rho_phi;
    double p_phi;
    double w_phi;
    double Omega_phi;
} scalar_field_state_t;

/* ================================================================
 * Observational Data Structures
 * ================================================================ */
typedef struct {
    double z;
    double mu_obs;
    double mu_err;
} supernova_point_t;

typedef struct {
    double z_eff;
    double D_V_over_rd;
    double D_V_over_rd_err;
} bao_point_t;

/* ================================================================
 * Statefinder Diagnostic (Sahni et al. 2003)
 * ================================================================ */
typedef struct {
    double r;
    double s;
    double q;
    double j;
} statefinder_t;

/* ================================================================
 * Cosmography (Visser 2004)
 * ================================================================ */
typedef struct {
    double H0;
    double q0;
    double j0;
    double s0;
    double l0;
} cosmography_t;

/* ================================================================
 * CPL Parameterization (L1)
 * ================================================================ */
typedef struct {
    double w0;
    double wa;
    double w_pivot;
    double z_pivot;
} cpl_params_t;

/* ================================================================
 * Linear Growth Factor (L2, L4)
 * ================================================================ */
typedef struct {
    double D_plus;
    double D_minus;
    double f;
    double f_sigma8;
    double gamma;
} growth_factor_t;

/* ================================================================
 * Statistical Tools (L5)
 * ================================================================ */
typedef struct {
    double chi2;
    int dof;
    double chi2_reduced;
    double ln_likelihood;
    double aic;
    double bic;
    double delta_aic;
    double delta_bic;
} chi2_result_t;

typedef struct {
    int n_params;
    double **F;
    double **inv_F;
    double *sigma;
} fisher_matrix_t;

typedef struct {
    double H0_early;
    double H0_late;
    double sigma_early;
    double sigma_late;
    double tension_sigma;
    double H0_combined;
    double sigma_combined;
} hubble_tension_t;

/* ================================================================
 * Survey Specification (L7)
 * ================================================================ */
typedef struct {
    double z_min;
    double z_max;
    double z_eff;
    double n_gal;
    double bias;
} tomo_bin_t;

typedef struct {
    const char *name;
    double f_sky;
    double area;
    int n_tomo_bins;
    tomo_bin_t *bins;
    double z_max_survey;
} survey_spec_t;

/* ================================================================
 * Bayesian Evidence (L8)
 * ================================================================ */
typedef struct {
    double ln_evidence;
    double ln_evidence_err;
    double bayes_factor;
} bayesian_evidence_t;

/* ================================================================
 * API Function Declarations
 * ================================================================ */

/* L1: Model Classification */
const char *de_model_name(de_model_type_t type);
thawing_freezing_t classify_thawing_freezing(double Gamma);

/* L1: EoS Parameterizations */
double eos_cpl(double a, double w0, double wa);
double eos_constant(double w);
double eos_cpl_dwda(double a, double wa);
double eos_pivot_redshift(const cpl_params_t *cpl);
double eos_jbp(double a, double w0, double wa);
double eos_ba(double z, double w0, double wa);
double eos_generalized_cpl(double a, double w0, double wa, double beta);
double eos_logarithmic(double a, double w0, double wa);
double eos_hannestad_mortsell(double a, double w_early, double w_late, double a_trans, double width);
double effective_w(double z, const cosmology_params_t *p);
double w_a_binned(double a, const double *w_i, const double *a_edges, int n_bins);
double dark_energy_density_ratio(double a, const cosmology_params_t *p);

/* L2: Hubble Evolution */
double hubble_squared_normalized(double a, const cosmology_params_t *p);
double hubble_z(double z, const cosmology_params_t *p);
double hubble_parameter_si(double z, const cosmology_params_t *p);
double hubble_time_Gyr(const cosmology_params_t *p);
double lookback_time(double z, const cosmology_params_t *p);
double cosmic_time(double z, const cosmology_params_t *p);
double conformal_time(double z, const cosmology_params_t *p);
double comoving_horizon(double z, const cosmology_params_t *p);
double deceleration_parameter(double z, const cosmology_params_t *p);
double jerk_parameter(double z, const cosmology_params_t *p);
double particle_horizon(double z, const cosmology_params_t *p);

/* L1/L2: Critical Density & Lambda */
double critical_density_si(double H);
double critical_density_planck(void);
double density_parameter_to_si(double Omega_i, double H);
double cosmological_constant_rho_Lambda(double Lambda_CC);
double cosmological_constant_from_H0_Omegade(double H0_kmsMpc, double Omega_de);
double Omegade_to_Lambda_si(double Omega_de, double H0_kmsMpc);

/* L2/L3: Quintessence */
double quintessence_potential(double phi, quintessence_potential_t type, double V0, double lambda);
double quintessence_potential_derivative(double phi, quintessence_potential_t type, double V0, double lambda);
void scalar_field_eos(scalar_field_state_t *state);
double tracker_parameter(quintessence_potential_t type, double lambda);
int is_phantom(double w);
void scalar_field_init(scalar_field_state_t *state, double phi0, double phi_dot0, double H0);
void scalar_field_step_rk4(scalar_field_state_t *state, double dt, quintessence_potential_t pot_type, double V0, double lambda);
double Omegade_derivative_ln_a(double a, const cosmology_params_t *p);

/* L2: Phantom & K-essence */
double phantom_big_rip_time(const cosmology_params_t *p);
double phantom_energy_density_future(double t_Gyr, const cosmology_params_t *p);
double kessence_pressure(double X, double V0, double alpha);
double kessence_sound_speed(double X, double alpha);

/* L3/L6: Distance Measures */
double comoving_distance(double z, const cosmology_params_t *p);
double transverse_comoving_distance(double z, const cosmology_params_t *p);
double luminosity_distance(double z, const cosmology_params_t *p);
double angular_diameter_distance(double z, const cosmology_params_t *p);
double distance_modulus(double z, const cosmology_params_t *p);
double distance_modulus_dark_energy(double z, const cosmology_params_t *p);
double dL_integrand(double z, const cosmology_params_t *p);
double D_V(double z, const cosmology_params_t *p);
double D_M(double z, const cosmology_params_t *p);
double D_H(double z, const cosmology_params_t *p);
double proper_distance(double z, const cosmology_params_t *p);
double lookback_time_Gyr(double z, const cosmology_params_t *p);
double comoving_volume_element(double z, const cosmology_params_t *p);
double comoving_volume(double z, const cosmology_params_t *p);
double diff_comoving_volume(double z, double dz, const cosmology_params_t *p);
double angular_scale(double z, double physical_size_kpc, const cosmology_params_t *p);
double luminosity_distance_modulus_relation(double DL_Mpc);
double distance_dual_check(double z, const cosmology_params_t *p);
double peak_luminosity_distance(double z, double DL_Mpc);
double lensing_optical_depth(double z_source, const cosmology_params_t *p);
void alcock_paczynski(double z, const cosmology_params_t *p, double *F_AP_par, double *F_AP_perp);

/* L4: Growth Factor & Power Spectrum */
double growth_factor_D(double a, const cosmology_params_t *p);
double growth_rate_f(double a, const cosmology_params_t *p);
double growth_index_gamma(double a, const cosmology_params_t *p);
double growth_index_ode(double a, const cosmology_params_t *p);
double sigma_rz(double R, double z, const cosmology_params_t *p);
double sigma_r_tophat(double R, double z, const cosmology_params_t *p);
double f_sigma8(double z, const cosmology_params_t *p);
double sigma8_z0(const cosmology_params_t *p);
double transfer_function_bbks(double k, const cosmology_params_t *p);
double transfer_function_eh(double k, const cosmology_params_t *p);
double dimensionless_power(double k, double z, const cosmology_params_t *p);
double matter_power_spectrum_normalization(double z, const cosmology_params_t *p);
double effective_spectral_index(double k, const cosmology_params_t *p);
double nonlinear_scale(double z, const cosmology_params_t *p);
double window_function_tophat(double kR);
double correlation_function_xi(double r, double z, const cosmology_params_t *p);

/* L5: Statistical Methods */
double chi2_supernova(const supernova_point_t *data, int n, const cosmology_params_t *p);
double chi2_bao(const bao_point_t *data, int n, const cosmology_params_t *p);
double total_chi2(double chi2_sn, double chi2_bao, double chi2_cmb);
double chi2_linear_combination(const double *data, const double *model, const double *icov, int n);
void chi2_result_init(chi2_result_t *r, double chi2, int dof, int n_data);
fisher_matrix_t *fisher_alloc(int n_params);
void fisher_free(fisher_matrix_t *f);
double fisher_forecast_error(const fisher_matrix_t *f, int i);
int fisher_matrix_dark_energy(fisher_matrix_t *f, const supernova_point_t *data, int n, const cosmology_params_t *p);
double gaussian_ln_likelihood(double x, double mu, double sigma);
double ln_likelihood_gaussian(double x, double mu, double sigma);
double chi2_pvalue(double chi2, int dof);
double aic_criterion(int n_params, double ln_likelihood);
double bic_criterion(int n_params, int n_data, double ln_likelihood);
double box_muller(double u1, double u2);
int metropolis_hastings_accept(double ln_L_current, double ln_L_proposed);
double gelman_rubin(double *chain_means, double *chain_vars, int n_chains, int n_samples);
void covariance_from_fisher(const fisher_matrix_t *f, double *cov);
double correlation_coefficient(const fisher_matrix_t *f, int i, int j);
double degrees_of_freedom_effective(const double *chi2_chain, int n_samples);
double waic_from_chain(const double *lnL_chain, int n_samples);
double dic_from_chain(const double *lnL_chain, int n_samples);
double inverse_variance_weighted_mean(double x1, double sigma1, double x2, double sigma2);
double chi2_per_data_point(double chi2, int n);
double chi2_difference_significance(double chi2_1, int dof_1, double chi2_2, int dof_2);
void fisher_prior_add(fisher_matrix_t *f, int i, double prior_sigma);
void fisher_marginalize(fisher_matrix_t *f, int i_marg);
double aic_delta_threshold(double delta_aic);
double bic_delta_threshold(double delta_bic);
int model_selection_consensus(double delta_aic, double delta_bic, double ln_B);
double profile_likelihood_max(const double *chi2_grid, int n_grid);
void marginalize_over_nuisance(double *F_reduced, const double *F_full, int n_total, int n_nuisance);
double kullback_leibler_divergence(double mu1, double sigma1, double mu2, double sigma2);
double ks_test_statistic(const double *sample1, int n1, const double *sample2, int n2);

/* L6: Canonical Systems */
cosmography_t cosmography_compute(const cosmology_params_t *p);
void statefinder_compute(double a, const cosmology_params_t *p, statefinder_t *sf);
double cpl_pivot_redshift_gauss(const supernova_point_t *data, int n);
double cpl_figure_of_merit(const fisher_matrix_t *f);
double detf_fom(const fisher_matrix_t *f);
double sound_horizon_rd(const cosmology_params_t *p);
double drag_epoch_zd(const cosmology_params_t *p);
double cmb_shift_parameter(double z_star, const cosmology_params_t *p);
double cmb_acoustic_scale(double z_star, const cosmology_params_t *p);
double bao_alpha_parallel(double z, const cosmology_params_t *p);
double bao_alpha_perp(double z, const cosmology_params_t *p);
double friedmann_acceleration(double a, const cosmology_params_t *p);
double friedmann_third_derivative(double a, const cosmology_params_t *p);
double w_reconstruction_gaussian_process(double z, const double *z_nodes, const double *w_nodes, int n_nodes, double correlation_length);

/* L7: Hubble Tension & Applications */
hubble_tension_t hubble_tension_compute(double H0_early, double sigma_early, double H0_late, double sigma_late);
double hubble_tension_pvalue(double tension_sigma);
double tension_gaussian_pvalue(double tension_sigma);
double hubble_tension_quantile(double alpha, const hubble_tension_t *ht);
double combined_h0_error(double sigma_early, double sigma_late);
double H0_from_cmb(double theta_star, double r_d, double D_M_star);
double H0_distance_ladder(double mu_host, double z_host, double mu_calibrator, double z_calibrator);
double S8_parameter(double Omega_m, double sigma8);
double s8_tension(double S8_1, double sig_S8_1, double S8_2, double sig_S8_2);
double sigma8_tension_prediction(double H0, double Omega_m, double sigma8);
int is_tension_significant(double tension_sigma, double threshold);

/* L7: EDE and modified gravity */
double ede_fraction(double z, double f_ede_max, double z_c, double sigma_z);
double hubble_z_ede(double z, const cosmology_params_t *p, double f_ede_max, double z_c);
double hubble_z_interacting_de(double z, const cosmology_params_t *p, double xi);
double hubble_z_ddm(double z, const cosmology_params_t *p, double Gamma_ddm, double f_ddm);
double modified_gravity_hubble(double z, double mu0, double Sigma0, const cosmology_params_t *p);
double effective_gravitational_constant(double z, double mu0, double G_N);

/* L7: Supernova Cosmology */
int generate_mock_supernova_data(supernova_point_t **data_out, int *n_out);
double supernova_hubble_residual(double z, const cosmology_params_t *p);
int fit_supernova_cpl(const supernova_point_t *data, int n, double *w0_out, double *wa_out, double *chi2_out);
double hubble_diagram_slope(const supernova_point_t *data, int n);
double distance_modulus_residuals_rms(const supernova_point_t *data, int n, const cosmology_params_t *p);
double absolute_magnitude_from_distance_modulus(double mu, double DL_Mpc);
double sn_standardizable_residual(double stretch, double color, double alpha, double beta, double M0);
double tripp_estimator(double mu_obs, double stretch, double color, double alpha, double beta, double M0);
double hubble_constant_from_sn_absolute_mag(double M_B, double sigma_M);
double peculiar_velocity_error(double z, double v_pec);
double lensing_dispersion_holz(double z);
int sn_quality_cut(double z, double mu_err, double stretch_err, double z_min, double mu_err_max);

/* L8: Advanced */
double bayes_factor_jeffreys(double ln_B);
double bayes_factor_interpretation(double B);
double savage_dickey_density_ratio(double post_mode, double post_sd, double prior_mean, double prior_sd);
double w_a_binned(double a, const double *w_i, const double *a_edges, int n_bins);
void eos_grid_params(double *w0_grid, double *wa_grid, int n_w0, int n_wa, double w0_min, double w0_max, double wa_min, double wa_max);
double eos_to_density_exponent(double a, double w0, double wa);
double eos_average(double a1, double a2, const cosmology_params_t *p);
int w_crosses_phantom(double a, double w0, double wa);
double eos_redshift_derivative(double z, double w0, double wa);

/* L1: Cosmological Parameter Utilities */
void cosmology_params_planck2018(cosmology_params_t *p);
void cosmology_params_wmap9(cosmology_params_t *p);
void cosmology_params_desi2024(cosmology_params_t *p);
void cosmology_params_euclid_fiducial(cosmology_params_t *p);
void cosmology_params_flat_lcdm(cosmology_params_t *p);
void cosmology_params_wcdm(cosmology_params_t *p, double w, double Om);
void cosmology_params_cpl(cosmology_params_t *p, double w0, double wa, double Om);
int cosmology_params_validate(const cosmology_params_t *p);
void cosmology_params_print(const cosmology_params_t *p);
double cosmology_params_derived(cosmology_params_t *p);
double age_of_universe(const cosmology_params_t *p);
double acceleration_redshift(const cosmology_params_t *p);
double Omega_m_a(double a, const cosmology_params_t *p);
double Omega_de_a(double a, const cosmology_params_t *p);
double H0_to_si(const cosmology_params_t *p);
double hubble_distance_Mpc(const cosmology_params_t *p);
void physical_densities(const cosmology_params_t *p, double *omch2, double *ombh2, double *onuh2);
double recombination_redshift(const cosmology_params_t *p);
double equality_redshift(const cosmology_params_t *p);
double optical_depth_to_reionization(const cosmology_params_t *p, double z_reion);

/* L4: Energy Conditions */
int check_null_energy_condition(double rho, double p);
int check_weak_energy_condition(double rho, double p);
int check_strong_energy_condition(double rho, double p);
int check_dominant_energy_condition(double rho, double p);

/* Additional forecast & survey functions */
double euclid_sigma_w0_forecast(void);
double euclid_sigma_wa_forecast(void);
double roman_sigma_w0_forecast(void);
double roman_sigma_wa_forecast(void);
double lsst_sigma_w0_forecast(void);
double lsst_sigma_wa_forecast(void);
double desi_survey_area(void);
double euclid_survey_area(void);
double roman_survey_area(void);
double lsst_survey_area(void);
double spherex_survey_area(void);
double planck2018_h0_value(void);
double sh0es2022_h0_value(void);
double planck2018_sigma8(void);
double planck2018_omega_m(void);
double planck2018_ns(void);
double planck2018_h0_sigma(void);
double sh0es2022_h0_sigma(void);
double desi_y1_Omega_m(void);
double desi_y1_H0(void);
double desi_y1_w0(void);
double desi_y1_wa(void);
double desi_y1_w0_sigma(void);
double desi_y1_wa_sigma(void);
double desi_y1_w0_wa_correlation(void);
double pantheon_plus_H0_residual_rms(void);
double union3_H0_residual_rms(void);
double pantheon_plus_sample_size(void);
double desi_bao_sample_size(void);
double union3_sample_size(void);
double sh0es_cepheids_n(void);
double webb_h0_precision_forecast(void);
double planck_cdm_density(void);
double planck_baryon_density(void);
double planck_theta_star(void);
double planck_tau_reio(void);
double planck_lnA_s(void);
double n_eff_bf_planck(void);
double y_he_planck(void);
double z_reio_planck_bf(void);
double tau_planck_bf(void);
double act_dr6_tau(void);
double spt_3g_tau(void);
double planck_pr4_tau(void);
double amplitude_planck_2018_A_s_exp10(void);
double ns_planck_2018_mean(void);
double ns_running_planck_2018(void);
double tensor_scalar_ratio_constraint_planck_bicep(void);
double scalar_spectral_index_running_constraint(void);
double power_spectrum_k_pivot_planck(void);
double power_spectrum_k_pivot_desi(void);
double planck_optical_depth(void);
double des_h0_68cl_mean(void);
double kids_h0_68cl_mean(void);
double planck_s8_68cl_mean(void);
double kids_s8_68cl_mean(void);
double des_s8_68cl_mean(void);
double desi_first_year_significance(void);
double bao_rd_consistency(double rd_cmb, double rd_bao, double sigma_cmb, double sigma_bao);

#endif /* DARK_ENERGY_MODEL_H */
