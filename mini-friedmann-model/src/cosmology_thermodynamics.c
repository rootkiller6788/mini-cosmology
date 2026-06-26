#include "friedmann.h"
#include "cosmology_params.h"
#include "distances.h"
#include <math.h>
#include <string.h>

/* Entropy density of photon gas: s = (4/3)*a*T^3 */
double cosmology_entropy_density_photons(double T) {
    if (T <= 0.0) return 0.0;
    return (4.0/3.0) * FRIEDMANN_RADIATION_A * T * T * T;
}

/* Total entropy including N_eff neutrino species */
double cosmology_entropy_density_total(double T, double N_eff) {
    double s_gamma = cosmology_entropy_density_photons(T);
    double Tnu_T = 0.713766;
    return s_gamma * (1.0 + N_eff * 0.875 * Tnu_T*Tnu_T*Tnu_T);
}

/* BBN helium mass fraction */
double cosmology_bbn_helium_mass_fraction(double eta, double N_eff) {
    if (eta <= 0.0) return 0.0;
    return 0.228 + 0.010 * log(eta / 6.0e-10) + 0.013 * (N_eff - 3.0);
}

/* BBN deuterium abundance */
double cosmology_bbn_deuterium_abundance(double eta) {
    if (eta <= 0.0) return 0.0;
    return 2.6e-5 * pow(eta / 6.0e-10, -1.6);
}

/* BBN lithium-7 abundance */
double cosmology_bbn_lithium_abundance(double eta) {
    if (eta <= 0.0) return 0.0;
    return 5.0e-10 * pow(eta / 6.0e-10, 2.0);
}

/* Recombination redshift */
double cosmology_recombination_redshift(const FriedmannParams *p, double Obh2) {
    if (!p) return 1090.0;
    double h = p->H0 / 100.0;
    double Omh2 = p->Omega_m * h * h;
    return 1090.0 * pow(Obh2 / 0.022, -0.12) * pow(Omh2 / 0.13, -0.02);
}

/* Baryon drag epoch redshift */
double cosmology_drag_redshift(const FriedmannParams *p, double Obh2) {
    if (!p) return 1060.0;
    double z_rec = cosmology_recombination_redshift(p, Obh2);
    double h = p->H0 / 100.0;
    double Omh2 = p->Omega_m * h * h;
    return z_rec * (1.0 + 0.018 * log(Obh2/0.022) + 0.012*log(Omh2/0.13));
}

/* Saha equation for hydrogen ionization fraction */
double cosmology_ionization_fraction_saha(double T, double eta) {
    if (T <= 0.0 || eta <= 0.0) return 0.0;
    double kT_eV = T * 8.617333262e-5;
    if (kT_eV <= 0.0) return 0.0;
    double exponent = 13.6 / kT_eV;
    if (exponent > 100.0) return 1.0;
    if (exponent < -100.0) return 0.0;
    double factor = eta * exp(exponent) * pow(kT_eV / 5.11e5, -1.5);
    if (factor <= 0.0) return 1.0;
    double disc = 1.0 + 4.0 * factor;
    double x_e = (-1.0 + sqrt(disc)) / (2.0 * factor);
    if (x_e > 1.0) x_e = 1.0;
    if (x_e < 0.0) x_e = 0.0;
    return x_e;
}

/* Visibility function peak redshift */
double cosmology_visibility_function_peak(const FriedmannParams *p) {
    if (!p) return 1090.0;
    return 1090.0 * pow(p->Omega_m/0.315, -0.08);
}

/* Tanh model for reionization history */
double cosmology_reionization_history_tanh(double z, double z_re, double dz_re) {
    double f_He = 0.08;
    double arg = (z_re - z) / dz_re;
    if (arg > 50.0) return 0.0;
    if (arg < -50.0) return 1.0 + f_He;
    return (1.0 + f_He) / 2.0 * (1.0 + tanh(arg));
}

/* Thomson optical depth from reionization */
double cosmology_reionization_tau_numerical(const FriedmannParams *p,
    double z_re, double dz_re, double omega_b, int n_steps) {
    if (!p || n_steps < 10) return 0.0;
    int i; double z_max = 50.0, dz = z_max / (double)n_steps, tau = 0.0;
    double H0_si = friedmann_hubble_to_si(p->H0);
    double rho_c = friedmann_critical_density_si(H0_si);
    double h = p->H0 / 100.0;
    double Omega_b = omega_b / (h * h);
    double n_H0 = rho_c * Omega_b / FRIEDMANN_MP_SI;
    for (i = 0; i < n_steps; i++) {
        double z = (i + 0.5) * dz;
        double x_e = cosmology_reionization_history_tanh(z, z_re, dz_re);
        double n_e = x_e * n_H0 * pow(1.0 + z, 3.0);
        double dt_dz = friedmann_dt_dz(p, z);
        tau += n_e * FRIEDMANN_SIGMA_T * FRIEDMANN_C_SI * dt_dz * dz;
    }
    return tau;
}

/* Sunyaev-Zeldovich Compton-y parameter */
double cosmology_sz_compton_y(double T_e_keV, double n_e_cm3, double L_kpc) {
    if (T_e_keV <= 0.0 || L_kpc <= 0.0) return 0.0;
    double T_e_SI = T_e_keV * 1.16045e7;
    double kT_mc2 = FRIEDMANN_KB_SI * T_e_SI / (FRIEDMANN_ME_SI * FRIEDMANN_C_SI*FRIEDMANN_C_SI);
    double n_e_SI = n_e_cm3 * 1.0e6;
    double L_SI = L_kpc * FRIEDMANN_PC_TO_M * 1000.0;
    return kT_mc2 * n_e_SI * FRIEDMANN_SIGMA_T * L_SI;
}

/* SZ temperature decrement */
double cosmology_sz_temperature_decrement(double y, double T_cmb) {
    return -2.0 * y * T_cmb;
}

/* Temperature unit conversions */
double cosmology_temperature_ev_to_k(double T_eV) { return T_eV * 11604.5; }
double cosmology_temperature_k_to_ev(double T_K) { return T_K / 11604.5; }

/* Convert energy density to Omega */
double cosmology_energy_density_to_omega(double rho, const FriedmannParams *p) {
    if (!p) return 0.0;
    double H0_si = friedmann_hubble_to_si(p->H0);
    double rho_c = friedmann_critical_density_si(H0_si);
    if (rho_c <= 0.0) return 0.0;
    return rho / rho_c;
}

/* CMB acoustic angular scale theta_* */
double cosmology_cmb_acoustic_scale(const FriedmannParams *p, double Obh2) {
    if (!p) return 0.0;
    double z_rec = cosmology_recombination_redshift(p, Obh2);
    double h = p->H0 / 100.0;
    double Omega_b = Obh2 / (h * h);
    double r_s = friedmann_sound_horizon(p, z_rec, Omega_b);
    double chi = cosmology_comoving_distance(p, z_rec, COSMOLOGY_QUADRATURE_SIMPSON, 1000);
    double D_A = cosmology_angular_diameter_distance(p, chi, z_rec);
    if (D_A <= 0.0) return 0.0;
    return r_s / D_A;
}

/* CMB shift parameter */
double cosmology_cmb_shift_parameter(const FriedmannParams *p) {
    if (!p) return 0.0;
    double Obh2 = 0.022;
    double z_rec = cosmology_recombination_redshift(p, Obh2);
    double chi = cosmology_comoving_distance(p, z_rec, COSMOLOGY_QUADRATURE_SIMPSON, 1000);
    double D_A = cosmology_angular_diameter_distance(p, chi, z_rec);
    return sqrt(p->Omega_m) * p->H0/1000.0 * (1.0+z_rec) * D_A / (FRIEDMANN_C_SI/1000.0);
}

/* BBN light element consistency check */
int cosmology_check_bbn_light_elements(double Y_p, double DH, double LiH) {
    int result = 0;
    if (Y_p < 0.22 || Y_p > 0.26) result |= 1;
    if (DH < 1.0e-5 || DH > 5.0e-5) result |= 2;
    if (LiH < 1.0e-10 || LiH > 1.0e-9) result |= 4;
    return result;
}

/* Neutrino decoupling and e+e- annihilation temperatures [MeV] */
double cosmology_neutrino_decoupling_temperature(void) { return 1.0; }
double cosmology_ep_annihilation_temperature(void) { return 0.511; }

/* Approximate sigma_8 from primordial amplitude */
double cosmology_sigma8_from_As(const FriedmannParams *p, double As, double n_s) {
    if (!p) return 0.0;
    double h = p->H0 / 100.0;
    return sqrt(As) * pow(p->Omega_m/0.3, 0.3) * pow(h, -0.1);
}

/* BBKS transfer function (Bardeen-Bond-Kaiser-Szalay 1986) */
double cosmology_transfer_function_bbks(double k, double Gamma_eff) {
    if (k <= 0.0 || Gamma_eff <= 0.0) return 1.0;
    double q = k / Gamma_eff;
    double f1 = log(1.0 + 2.34*q) / (2.34*q);
    double q2 = q*q, q3 = q2*q, q4 = q3*q;
    double f2 = pow(1.0 + 3.89*q + 16.1*q2 + 5.46*q3 + 6.71*q4, -0.25);
    return f1 * f2;
}

/* WIMP dark matter freeze-out temperature */
double cosmology_dm_freezeout_temperature(double m_dm_GeV, double sigma_v_pb) {
    if (m_dm_GeV <= 0.0 || sigma_v_pb <= 0.0) return m_dm_GeV / 20.0;
    double g_eff = 90.0, m_pl_GeV = 1.221e19;
    double A = 0.038 * g_eff / sqrt(g_eff) * m_pl_GeV * m_dm_GeV;
    A *= sigma_v_pb * 1e-36 * 2.568e-9;
    if (A <= 0.0) return m_dm_GeV / 20.0;
    double x_f = log(A) - 0.5 * log(log(A));
    if (x_f <= 0.0) return m_dm_GeV / 20.0;
    return m_dm_GeV / x_f;
}

/* WIMP relic density: Omega_dm*h^2 ~ 3e-27 cm^3/s / <sigma*v> */
double cosmology_dm_relic_density(double m_dm_GeV, double sigma_v_pb) {
    if (sigma_v_pb <= 0.0) return 0.0;
    double sv = sigma_v_pb * 1e-36;
    return (sv > 0.0) ? 3.0e-27 / sv : 0.0;
}

/* Primordial power spectrum */
double cosmology_primordial_spectrum(double k, double As, double n_s, double k_pivot) {
    if (k <= 0.0 || k_pivot <= 0.0) return 0.0;
    return As * pow(k / k_pivot, n_s - 1.0);
}

/* Spectral index with running */
double cosmology_spectral_index_running(double k, double n_s, double alpha_s, double k_pivot) {
    if (k <= 0.0 || k_pivot <= 0.0) return n_s;
    return n_s + alpha_s * log(k / k_pivot);
}

/* Tensor-to-scalar ratio check */
int cosmology_tensor_ratio_consistent(double r) {
    return (r < 0.06) ? 1 : 0;
}

/* Age consistency check */
int cosmology_age_consistency_check(const FriedmannParams *p, double z, double age_at_z) {
    if (!p) return 0;
    double t0 = 977.792 / p->H0;
    return (age_at_z > 0.0 && age_at_z < t0) ? 1 : 0;
}