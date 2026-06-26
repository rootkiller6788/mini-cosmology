/**
 * @file cmb_core.c
 * @brief CMB core implementations: Planck spectrum, SZ effect, dipole
 *
 * Each function implements an independent knowledge point:
 * - Planck law (L4): foundational law of blackbody radiation
 * - Stefan-Boltzmann (L4): total energy density u=aT^4
 * - Wien displacement (L4): peak of blackbody
 * - SZ effect (L1/L2): Compton distortion, g(x) function
 * - kSZ effect (L2): kinetic Sunyaev-Zel'dovich
 * - Photon statistics (L1): n_gamma, entropy, baryon ratio
 *
 * Refs: Fixsen 2009; Dodelson & Schmidt Ch.9; Sunyaev & Zeldovich (1972)
 */
#include "cmb_core.h"
#include <math.h>
#include <stdlib.h>
#include <stdio.h>

/* Pi constant (redundant for those without math.h M_PI) */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * Core Temperature
 * ============================================================================ */

/**
 * Initialize CMB temperature structure with standard values.
 * Knowledge: The CMB is isotropic to 1 part in 10^5 after dipole subtraction.
 * The dipole (3.362 mK) is >100x larger than primary anisotropies (~70 uK).
 */
void cmb_temperature_init(CMBTemperature *temp) {
    if (!temp) return;
    temp->T0        = CMB_T0;
    temp->dipole_amp = CMB_DIPOLE_AMP;
    temp->dipole_l   = CMB_DIPOLE_L;
    temp->dipole_b   = CMB_DIPOLE_B;
    temp->rms        = 70.0;    /* ~70 uK RMS primary anisotropies on 10-deg */
    temp->sigma      = 120.0;   /* ~120 uK per pixel at Nside=2048 incl noise */
}

/* ============================================================================
 * Planck Law (L4: Fundamental Law)
 * ============================================================================ */

/**
 * Spectral radiance: I_nu = (2 h nu^3 / c^2) / (exp(h nu / (k_B T)) - 1)
 *
 * This is Planck's law (1901), which resolved the UV catastrophe of
 * the Rayleigh-Jeans law and launched quantum mechanics.
 *
 * For CMB (T=2.7255 K): peak I_nu ? 3.85e-18 W/(m2 sr Hz) at nu ? 160 GHz
 *
 * Theorem source: Planck, M. (1901) Ann. Physik, 4, 553.
 * Complexity: O(1)
 */
double cmb_spectral_radiance(double nu, double T) {
    if (nu <= 0.0 || T <= 0.0) return 0.0;
    double x = CMB_H_PLANCK * nu / (CMB_K_B * T);
    /* Guard against overflow for very small nu */
    if (x < 1e-10) return 0.0;
    double ex = exp(x);
    double prefactor = 2.0 * CMB_H_PLANCK * nu * nu * nu / (CMB_C_LIGHT * CMB_C_LIGHT);
    if (ex <= 1.0) return 0.0;
    return prefactor / (ex - 1.0);
}

/**
 * Brightness temperature: Inverts Planck law.
 * T_b = (h nu / k_B) / ln(1 + 2 h nu^3 / (c^2 I_nu))
 *
 * Knowledge: The CMB is a blackbody to <1 part in 10^4 (COBE/FIRAS).
 * T_b is used to express measured intensity as an equivalent temperature.
 */
double cmb_brightness_temperature(double nu, double I_nu) {
    if (nu <= 0.0 || I_nu <= 0.0) return 0.0;
    double pref = 2.0 * CMB_H_PLANCK * nu * nu * nu / (CMB_C_LIGHT * CMB_C_LIGHT);
    double arg = 1.0 + pref / I_nu;
    if (arg <= 1.0) return 0.0;
    return (CMB_H_PLANCK * nu) / (CMB_K_B * log(arg));
}

/**
 * Spectral energy density: u_nu = (4 pi / c) I_nu
 *                           = (8 pi h nu^3 / c^3) / (exp(h nu/k_B T) - 1)
 *
 * Knowledge: Relationship between specific intensity and energy density.
 * For isotropic radiation, u_nu = (4pi/c) * I_nu.
 */
double cmb_energy_density_per_freq(double nu, double T) {
    double I_nu = cmb_spectral_radiance(nu, T);
    return (4.0 * M_PI / CMB_C_LIGHT) * I_nu;
}

/* ============================================================================
 * Stefan-Boltzmann Law (L4: Total Energy Density)
 * ============================================================================ */

/**
 * Total energy density: u = a T^4  [J/m^3]
 * where a = 8 pi^5 k_B^4 / (15 h^3 c^3) = 4 sigma / c
 *
 * Stefan-Boltzmann derived empirically 1879; Boltzmann derived from
 * thermodynamics 1884; Planck derived a from first principles 1901.
 *
 * For T=2.7255 K: u ? 4.17e-14 J/m^3 = 0.260 eV/cm^3
 *
 * Theorem source: Stefan-Boltzmann law, derived from Planck law.
 */
double cmb_total_energy_density(double T) {
    return CMB_A_RAD * T * T * T * T;
}

/**
 * Photon number density: n_gamma = 2 zeta(3) / pi^2 * (k_B T / (hbar c))^3
 * zeta(3) ? 1.2020569 (Aperys constant)
 *
 * For T=2.7255 K: n_gamma ? 4.107e8 m^{-3} = 410.7 cm^{-3}
 *
 * Knowledge: CMB photon-to-baryon ratio ? 1.7e9, the largest
 * particle asymmetry in the observable universe.
 */
double cmb_photon_number_density(double T) {
    double zeta3 = 1.202056903159594;   /* Apery's constant */
    double kT_over_hbarc = CMB_K_B * T / CMB_HBAR_C;
    return (2.0 * zeta3 / (M_PI * M_PI)) * kT_over_hbarc * kT_over_hbarc * kT_over_hbarc;
}

/**
 * Entropy density: s_gamma = (4/3) a T^3 = (4 pi^2 / 45) k_B (k_B T/(hbar c))^3
 *
 * CMB entropy dominates the universe: s_CMB / s_baryon ? 1e9.
 * The total entropy of the observable universe is S ~ 10^88 k_B,
 * mostly from supermassive black holes (S_BH ~ 10^90 k_B), but
 * CMB dominates the baryon entropy budget.
 */
double cmb_entropy_density(double T) {
    return (4.0 / 3.0) * CMB_A_RAD * T * T * T;
}

/* ============================================================================
 * Sunyaev-Zel'dovich Effect (L1/L2)
 * ============================================================================ */

/**
 * Thermal SZ y-parameter: y = integral (k_B T_e / (m_e c^2)) n_e sigma_T dl
 *
 * ~10^{-4} for rich galaxy clusters. The tSZ effect distorts the CMB
 * spectrum by Compton-upscattering photons against hot cluster electrons.
 * This is a spectral distortion (unique g(x) shape) that is redshift-independent,
 * making SZ a powerful cluster survey method.
 *
 * Theorem source: Sunyaev & Zeldovich (1972), Comments Astrophys. Space Phys. 4, 173.
 */
double cmb_sz_y_parameter(double T_e, double n_e, double l_path) {
    double kTe_over_mec2 = CMB_K_B * T_e / (CMB_M_E * CMB_C_LIGHT * CMB_C_LIGHT);
    return kTe_over_mec2 * n_e * CMB_SIGMA_T * l_path;
}

/**
 * SZ spectral function g(x): x * coth(x/2) - 4, where x = h nu/(k_B T_CMB)
 *
 * Properties of g(x):
 *   g(x) < 0 for x < 3.83 (nu < 217 GHz) ? intensity decrement (Rayleigh-Jeans)
 *   g(x) > 0 for x > 3.83 (nu > 217 GHz) ? intensity increment (Wien tail)
 *   g(0) = -2 (Rayleigh-Jeans limit)
 *   g(x) ~ x - 4 for large x
 *
 * The zero-crossing at nu ? 217 GHz is a unique signature of the thermal SZ effect.
 */
double cmb_sz_spectral_function(double nu, double T_cmb) {
    double x = CMB_H_PLANCK * nu / (CMB_K_B * T_cmb);
    if (x < 1e-10) return -2.0;  /* limit x->0: x*coth(x/2)-4 -> -2 */
    double xh = x / 2.0;
    if (xh > 100.0) return x - 4.0; /* large x limit: coth(x) ~ 1 */
    return x / tanh(xh) - 4.0;
}

/**
 * Kinetic SZ effect: Delta T / T = -tau_T * (v_pec / c)
 *
 * The kSZ effect is a first-order Doppler shift. Unlike tSZ (which is
 * spectral distortion), kSZ looks like a CMB temperature fluctuation.
 * It measures the radial peculiar velocity of clusters, enabling
 * measurement of large-scale velocity fields independent of distance.
 *
 * For tau_T=0.01 and v=1000 km/s: DT/T ~ 3.3e-5 (33 uK).
 */
double cmb_ksz_amplitude(double tau_T, double v_pec_radial) {
    double beta = v_pec_radial / CMB_C_LIGHT;
    return -tau_T * beta;
}

/* ============================================================================
 * Blackbody Spectrum Initialization (L1)
 * ============================================================================ */

/**
 * Allocate and fill blackbody spectrum over frequency range.
 * Uses log-spaced frequency grid for efficient sampling across decades.
 *
 * Peak I_nu is at x=2.821 (nu ~ 160 GHz for T=2.7255 K).
 * Peak u_nu is at x=3.921 (nu ~ 213 GHz for T=2.7255 K).
 */
int cmb_blackbody_spectrum_init(BlackbodySpectrum *spec,
                                 double nu_low, double nu_high,
                                 size_t n, double T) {
    if (!spec || !n || nu_low <= 0.0 || nu_high <= nu_low) return -1;
    spec->nu_low  = nu_low;
    spec->nu_high = nu_high;
    spec->n_points = n;
    spec->T_cmb   = T;
    spec->nu      = (double *)malloc(n * sizeof(double));
    spec->intensity    = (double *)malloc(n * sizeof(double));
    spec->brightness_T = (double *)malloc(n * sizeof(double));
    if (!spec->nu || !spec->intensity || !spec->brightness_T) {
        cmb_blackbody_spectrum_free(spec);
        return -1;
    }
    double log_nu_low  = log10(nu_low);
    double log_nu_high = log10(nu_high);
    for (size_t i = 0; i < n; i++) {
        double frac = (double)i / (double)(n - 1);
        spec->nu[i] = pow(10.0, log_nu_low + frac * (log_nu_high - log_nu_low));
        spec->intensity[i] = cmb_spectral_radiance(spec->nu[i], T);
        spec->brightness_T[i] = cmb_brightness_temperature(spec->nu[i], spec->intensity[i]);
    }
    return 0;
}

void cmb_blackbody_spectrum_free(BlackbodySpectrum *spec) {
    if (!spec) return;
    free(spec->nu); free(spec->intensity); free(spec->brightness_T);
    spec->nu = spec->intensity = spec->brightness_T = NULL;
    spec->n_points = 0;
}

/* ============================================================================
 * Wien Displacement Law (L4)
 * ============================================================================ */

/**
 * Wien peak wavelength: lambda_max * T = b, b = h c / (4.965 k_B) ? 2.898e-3 m*K
 *
 * Derived from solving d/d_lambda (I_lambda) = 0.
 * This is different from nu_max because I_nu and I_lambda peak at
 * different places (Jacobian factor dnu = -c/lambda^2 dlambda).
 *
 * For CMB: lambda_max ? 1.06 mm (microwave, not visible light!)
 */
double cmb_wien_peak_wavelength(double T) {
    if (T <= 0.0) return 0.0;
    /* Wien displacement constant: b = h*c/(4.96511423*k_B) */
    double b = 2.897771955e-3;  /* m*K */
    return b / T;
}

/**
 * Wien peak frequency: nu_max / T ? 5.879e10 Hz/K
 *
 * nu_max ? c/lambda_max. For T=2.7255K: nu_max ? 160 GHz.
 * The difference arises because I_nu dnu = -I_lambda c/lambda^2 dlambda,
 * so the peak of I_nu vs I_lambda differs.
 */
double cmb_wien_peak_frequency(double T) {
    if (T <= 0.0) return 0.0;
    /* x_peak = 2.821439 for I_nu peak in Planck law */
    return 2.821439 * CMB_K_B * T / CMB_H_PLANCK;
}

/* ============================================================================
 * CMB Dipole (L1/L2)
 * ============================================================================ */

/**
 * First-order dipole amplitude: Delta T / T = v / c
 *
 * The CMB dipole is the largest anisotropy at DT/T ? 1.23e-3, corresponding
 * to solar system velocity of ? 370 km/s relative to the CMB rest frame.
 *
 * The complete aberration and modulation effects include:
 * - Temperature: T(theta) = T0 * (1 + beta*cos(theta) + beta^2*(cos^2(theta)-1/2) + ...)
 * - The O(beta^2) quadrupole is ~3 uK (much smaller than primordial quadrupole)
 */
double cmb_dipole_temperature_ratio(double v) {
    return v / CMB_C_LIGHT;
}

/**
 * Initialize dipole structure with observed values (Planck 2018).
 * The dipole direction (l=264,b=48) points roughly toward the Hydra-Centaurus
 * supercluster. The CMB dipole is interpreted as our peculiar velocity,
 * with only a small contribution (<10%) possibly intrinsic.
 */
void cmb_dipole_init(CMBDipole *dipole) {
    if (!dipole) return;
    dipole->v_amplitude = CMB_V_PECULIAR;
    dipole->beta        = CMB_V_PECULIAR / CMB_C_LIGHT;
    dipole->delta_T_T   = dipole->beta;
    dipole->l_dir       = CMB_DIPOLE_L;
    dipole->b_dir       = CMB_DIPOLE_B;
    dipole->quadrupole  = dipole->beta * dipole->beta / 2.0;
}

/* ============================================================================
 * Spectral Energy Distribution Summary (L1)
 * ============================================================================ */

/**
 * Compute full SED summary for given temperature.
 *
 * The CMB energy density is remarkably low: ~0.26 eV/cm^3, equivalent to
 * the energy of a single visible photon in a sugar-cube-sized volume.
 * Yet it contains ~410 photons/cm^3, outnumbering baryons by 1.7e9:1.
 */
void cmb_sed_summary(CMBSED *sed, double T) {
    if (!sed || T <= 0.0) return;
    sed->peak_nu_I    = cmb_wien_peak_frequency(T);
    sed->peak_nu_u    = 3.92069 * CMB_K_B * T / CMB_H_PLANCK;
    sed->peak_lambda  = cmb_wien_peak_wavelength(T);
    sed->total_energy = cmb_total_energy_density(T);
    sed->photon_density = cmb_photon_number_density(T);
    sed->mean_energy  = sed->total_energy / sed->photon_density / CMB_EV_TO_J;
    sed->entropy_density = cmb_entropy_density(T);
}

/* ============================================================================
 * Temperature Evolution & Limits (L1, L3)
 * ============================================================================ */

/**
 * CMB temperature scales as T(z) = T0 * (1+z) due to adiabatic expansion.
 * At recombination (z~1090): T ~ 3000 K, just below hydrogen ionization.
 * At z=0: T0 = 2.7255 K. At z=1: T ~ 5.45 K.
 */
double cmb_temperature_at_redshift(double z) {
    return CMB_T0 * (1.0 + z);
}

/**
 * Rayleigh-Jeans limit: I_nu ? 2 nu^2 k_B T / c^2  (valid for h*nu << k_B*T)
 *
 * This classical limit is valid at low frequencies (radio). The RJ law
 * predicts infinite total energy (UV catastrophe), resolved by Planck.
 * For CMB: RJ is accurate to <1% for nu < 30 GHz.
 */
double cmb_rayleigh_jeans_limit(double nu, double T) {
    return 2.0 * nu * nu * CMB_K_B * T / (CMB_C_LIGHT * CMB_C_LIGHT);
}

/**
 * Wien tail: I_nu ? 2 h nu^3 / c^2 * exp(-h nu/(k_B T))  (h*nu >> k_B*T)
 *
 * Valid at high frequencies. The Wien approximation was the standard
 * before Planck (it matches the exact Planck law at high nu).
 * Good to <1% for h*nu/(k_B*T) > 5.
 */
double cmb_wien_tail_limit(double nu, double T) {
    double x = CMB_H_PLANCK * nu / (CMB_K_B * T);
    return 2.0 * CMB_H_PLANCK * nu * nu * nu / (CMB_C_LIGHT * CMB_C_LIGHT) * exp(-x);
}

/**
 * dI_nu/dT: derivative of Planck spectrum w.r.t. temperature.
 * Used to convert intensity fluctuations to temperature fluctuations.
 *
 * dI_nu/dT = (2 h^2 nu^4 / (k_B c^2 T^2)) * exp(x) / (exp(x)-1)^2
 *
 * The conversion factor dT_b/dI_nu = 1/(dI_nu/dT) at the reference temperature.
 * This is critical for component separation in CMB map making.
 */
double cmb_dI_dT(double nu, double T) {
    if (nu <= 0.0 || T <= 0.0) return 0.0;
    double x = CMB_H_PLANCK * nu / (CMB_K_B * T);
    if (x < 1e-10) return 0.0;
    double ex = exp(x);
    double denom = (ex - 1.0);
    if (denom < 1e-30) return 0.0;
    double df = 2.0 * CMB_H_PLANCK * CMB_H_PLANCK * nu * nu * nu * nu
                / (CMB_K_B * CMB_C_LIGHT * CMB_C_LIGHT * T * T);
    return df * ex / (denom * denom);
}

/**
 * Photon-to-baryon ratio: eta ~ n_gamma / n_baryon
 * Approximate from physical densities: eta ~ 2.74e-8 * Omega_b*h^2
 *
 * The baryon-to-photon ratio eta ~ 6e-10 is a fundamental cosmological
 * parameter, set by baryogenesis in the early universe. It determines
 * Big Bang nucleosynthesis yields and CMB acoustic peak ratios.
 */
double cmb_photon_baryon_ratio(double Omega_b_h2) {
    if (Omega_b_h2 <= 0.0) return 0.0;
    double n_gamma = CMB_N_GAMMA_CM3 * 1e6;  /* convert cm^{-3} to m^{-3} */
    double rho_crit = 3.0 * 1e4 * 1e4 / (8.0 * M_PI * CMB_G_NEWTON);
    double n_b = Omega_b_h2 * rho_crit / CMB_M_P;
    return n_gamma / n_b;
}

/**
 * Dimensionless frequency: x = h nu / (k_B T)
 *
 * The Planck spectrum depends only on x (and prefactors).
 * This means: a blackbody spectrum at temperature T behaves identically
 * to a redshifted blackbody at T/(1+z). The CMB preserves its blackbody
 * shape under cosmological expansion because both frequency and temperature
 * redshift identically: nu' = nu/(1+z), T' = T/(1+z), so x' = x.
 */
double cmb_dimensionless_frequency(double nu, double T) {
    if (T <= 0.0) return HUGE_VAL;
    return CMB_H_PLANCK * nu / (CMB_K_B * T);
}
