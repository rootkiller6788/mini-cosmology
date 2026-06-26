/**
 * @file bbn_thermodynamics.h
 * @brief Thermodynamic functions for the early universe during BBN
 *
 * Computes thermodynamic quantities: energy density, pressure, entropy,
 * number densities, and the time-temperature relation in the radiation-
 * dominated epoch.
 *
 * The key thermodynamic relationships:
 *   - Energy density: rho = (pi^2/30) g_* T^4
 *   - Pressure: p = rho/3 (radiation equation of state)
 *   - Entropy density: s = (2 pi^2/45) g_*S T^3
 *   - Time-temperature: t = (2H)^{-1} in radiation era
 *
 * Reference:
 *   Kolb, E.W. & Turner, M.S. (1990) "The Early Universe", Ch. 3-4
 *   Weinberg, S. (2008) "Cosmology", Ch. 2-3
 *   Dodelson & Schmidt (2020) "Modern Cosmology", Ch. 3
 *
 * Course Mapping:
 *   MIT 8.942 — Thermodynamics of the early universe
 *   Cambridge Part III — Thermal history of the universe
 *   Stanford PHYSICS 361 — Cosmological thermodynamics
 */

#ifndef BBN_THERMODYNAMICS_H
#define BBN_THERMODYNAMICS_H

#include "bbn_constants.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ========================================================================
 * L1 L4: Thermodynamic state in the early universe
 * ======================================================================== */

/** Thermodynamic state at a given temperature */
typedef struct {
    double T_MeV;       /**< Temperature [MeV]                           */
    double T_K;         /**< Temperature [K]                             */
    double t_s;         /**< Cosmic time [s]                             */
    double H_sinv;      /**< Hubble rate [s^-1]                          */
    double a;           /**< Scale factor (normalized to a(T_CMB0)=1)    */
    double z;           /**< Redshift                                    */
    double rho_GeV_cm3; /**< Total energy density [GeV/cm^3]             */
    double p_GeV_cm3;   /**< Pressure [GeV/cm^3]                        */
    double s_cm3;       /**< Entropy density [k_B / cm^3]               */
    double n_gamma_cm3; /**< Photon number density [cm^-3]              */
    double n_b_cm3;     /**< Baryon number density [cm^-3]              */
    double g_star;      /**< g_*: energy density degrees of freedom      */
    double g_starS;     /**< g_*S: entropy density degrees of freedom    */
} bbn_thermo_state_t;

/* ========================================================================
 * L1: Temperature conversion utilities
 * ======================================================================== */

/**
 * Convert temperature from MeV to Kelvin.
 * T[K] = T[MeV] * 1e6 eV/MeV / k_B[eV/K]
 *      = T[MeV] * 1.160451812e10
 *
 * @param T_MeV  Temperature in MeV
 * @return       Temperature in Kelvin
 *
 * Complexity: O(1)
 */
double bbn_MeV_to_Kelvin(double T_MeV);

/**
 * Convert temperature from Kelvin to MeV.
 * @param T_K    Temperature in Kelvin
 * @return       Temperature in MeV
 *
 * Complexity: O(1)
 */
double bbn_Kelvin_to_MeV(double T_K);

/**
 * Convert temperature to 10^9 K units (T9).
 * T9 = T[K] / 1e9
 * This is the standard unit for nuclear reaction rate parametrizations.
 *
 * @param T_MeV  Temperature in MeV
 * @return       Temperature in T9 units
 *
 * Complexity: O(1)
 */
double bbn_MeV_to_T9(double T_MeV);

/* ========================================================================
 * L2 L4: Time-temperature relation in radiation era
 * ======================================================================== */

/**
 * Compute cosmic time from temperature in the radiation-dominated era.
 *
 * Using the Friedmann equation for a radiation-dominated universe:
 *   H = sqrt(8 pi G / 3 * rho_rad)
 *   rho_rad = (pi^2/30) g_* T^4
 *
 * Integration gives (for constant g_*):
 *   t = (2H)^{-1} = sqrt(45/(16 pi^3 G g_*)) * 1/T^2
 *
 * With g_* = 3.363 (after e+e- annihilation), the numerical constant
 * evaluates to approximately 0.74 s MeV^2, giving:
 *   t(s) ~ 0.74 / T(MeV)^2
 *
 * For g_* = 10.75 (before e+e- annihilation):
 *   t(s) ~ 0.74 * sqrt(3.363/10.75) / T(MeV)^2 ~ 0.40 / T(MeV)^2
 *
 * Averaged over the BBN epoch, a factor of ~1.32 s MeV^2 is used,
 * consistent with the canonical value from Dodelson & Schmidt.
 *
 * @param T_MeV    Temperature [MeV]
 * @param g_star   Effective relativistic degrees of freedom
 * @return         Cosmic time [s]
 *
 * Theorem: In a radiation-dominated universe with w = 1/3, a(t) ∝ t^{1/2}.
 * This yields rho ∝ a^{-4} ∝ t^{-2} and T ∝ t^{-1/2}.
 *
 * Complexity: O(1)
 */
double bbn_cosmic_time_radiation(double T_MeV, double g_star);

/**
 * Compute temperature from cosmic time in the radiation-dominated era.
 *
 * Inverse of bbn_cosmic_time_radiation:
 *   T(t) = sqrt(cc / t)  where cc = sqrt(45/(16 pi^3 G g_*))
 *
 * @param t_s      Cosmic time [s]
 * @param g_star   Effective relativistic degrees of freedom
 * @return         Temperature [MeV]
 *
 * Complexity: O(1)
 */
double bbn_temperature_from_time(double t_s, double g_star);

/**
 * Compute the time derivative dT/dt in the radiation era.
 *
 * dT/dt = -T / (2t) = -H T
 * This is used for converting Boltzmann equations from dt to dT.
 *
 * @param T_MeV    Temperature [MeV]
 * @param H        Hubble rate [s^{-1}]
 * @return         dT/dt [MeV/s] (negative!)
 *
 * Complexity: O(1)
 */
double bbn_dT_dt_radiation(double T_MeV, double H);

/* ========================================================================
 * L2 L4: Energy density and equation of state
 * ======================================================================== */

/**
 * Compute the radiation energy density at given temperature.
 *
 * rho_rad = (pi^2/30) g_*(T) T^4  [in natural units hbar=c=k_B=1]
 *
 * In mixed units with output in GeV/cm^3:
 *   rho_rad[GeV/cm^3] = (pi^2/30) g_* (kT)^4 / (hbar c)^3
 *
 * @param T_MeV    Temperature [MeV]
 * @param g_star   Effective relativistic degrees of freedom
 * @return         Radiation energy density [GeV/cm^3]
 *
 * Complexity: O(1)
 */
double bbn_radiation_energy_density(double T_MeV, double g_star);

/**
 * Compute the photon number density at temperature T.
 *
 * For a blackbody photon gas:
 *   n_gamma = (2 zeta(3) / pi^2) (kT/hbar c)^3
 *           ~ 0.2436 T^3 (in natural units)
 *           ~ 20.28 T(MeV)^3 [cm^-3] (in mixed units)
 *
 * @param T_MeV    Photon temperature [MeV]
 * @return         Photon number density [cm^-3]
 *
 * Complexity: O(1)
 */
double bbn_photon_number_density(double T_MeV);

/**
 * Compute the neutrino number density for one species at temperature T_nu.
 *
 * For massless neutrinos at temperature T_nu:
 *   n_nu = (3 zeta(3) / 4 pi^2) (kT_nu/hbar c)^3
 *        = (3/4) * n_gamma(T_nu)  [per species]
 *
 * After e+e- annihilation, T_nu = (4/11)^(1/3) T_gamma.
 *
 * @param T_nu_MeV  Neutrino temperature [MeV]
 * @return          Number density per neutrino species [cm^-3]
 *
 * Complexity: O(1)
 */
double bbn_neutrino_number_density(double T_nu_MeV);

/**
 * Compute the electron-positron equilibrium number density at T.
 *
 * For T >> m_e, with chemical potential mu=0:
 *   n_e+ = n_e- ~ (3 zeta(3) / 2 pi^2) T^3  (relativistic limit)
 *
 * For T << m_e:
 *   n_e+ ~ n_e- ~ (m_e T / (2 pi))^(3/2) exp(-m_e/T)  (Boltzmann suppressed)
 *
 * This function uses a numerical fit that interpolates smoothly between
 * the relativistic and non-relativistic regimes.
 *
 * @param T_MeV    Temperature [MeV]
 * @return         Number density of e+ (or e-), each [cm^-3]
 *
 * Complexity: O(1) — analytic + interpolation
 */
double bbn_ep_pair_density(double T_MeV);

/**
 * Compute the entropy density of the radiation-dominated universe.
 *
 * s = (2 pi^2/45) g_*S T^3
 *
 * Entropy conservation s a^3 = const is a key constraint:
 *   g_*S T^3 a^3 = const  =>  T propto a^{-1} g_*S^{-1/3}
 *
 * This is why the neutrino temperature today is lower than the CMB:
 *   T_nu0 = (4/11)^(1/3) T_gamma0 ~ 1.945 K
 * because after e+e- annihilation, the entropy was transferred to photons.
 *
 * @param T_MeV    Temperature [MeV]
 * @param g_starS  Entropy degrees of freedom
 * @return         Entropy density [k_B cm^-3]
 *
 * Complexity: O(1)
 */
double bbn_entropy_density(double T_MeV, double g_starS);

/* ========================================================================
 * L2: Baryon density evolution
 * ======================================================================== */

/**
 * Compute the baryon number density at given temperature.
 *
 * n_b(T) = eta * n_gamma(T)
 *        = eta * (2 zeta(3)/pi^2) T^3
 *
 * Since baryon number is conserved after baryogenesis:
 *   n_b a^3 = const  =>  n_b(T) = n_b0 (T/T_CMB0)^3
 *
 * @param T_MeV    Photon temperature [MeV]
 * @param eta      Baryon-to-photon ratio (dimensionless)
 * @return         Baryon number density [cm^-3]
 *
 * Complexity: O(1)
 */
double bbn_baryon_number_density(double T_MeV, double eta);

/**
 * Compute the baryon mass density at given temperature.
 *
 * rho_b = m_u * n_b(T)  (approximately, ignoring composition effects)
 * where m_u ~ 1.660539e-24 g is the atomic mass unit.
 *
 * @param T_MeV    Photon temperature [MeV]
 * @param eta      Baryon-to-photon ratio
 * @return         Baryon mass density [g/cm^3]
 *
 * Complexity: O(1)
 */
double bbn_baryon_mass_density(double T_MeV, double eta);

/* ========================================================================
 * L2 L4: e+e- annihilation phase transition
 * ======================================================================== */

/**
 * Compute the photon temperature after e+e- annihilation relative to
 * the neutrino temperature, accounting for entropy transfer.
 *
 * Before annihilation: T_gamma = T_nu
 * After annihilation: T_gamma / T_nu = (11/4)^(1/3) ~ 1.401
 *
 * This function computes the smooth transition using an analytic fit
 * to the exact entropy conservation integral.
 *
 * @param T_gamma_MeV  Photon temperature [MeV]
 * @return             T_gamma / T_nu ratio
 *
 * Reference: Dodelson & Schmidt Eq. 3.72-3.78
 * Complexity: O(1)
 */
double bbn_photon_neutrino_temp_ratio(double T_gamma_MeV);

/**
 * Compute the effective g_* during the e+e- annihilation transition.
 *
 * Uses a smooth switching function to interpolate between g_* = 10.75
 * (T >> m_e) and g_* = 3.363 (T << m_e).
 *
 * @param T_MeV    Temperature [MeV]
 * @return         g_*(T) with smooth annihilation transition
 *
 * Reference: Kolb & Turner (1990), §3.3
 * Complexity: O(1)
 */
double bbn_gstar_with_annihilation(double T_MeV);

/* ========================================================================
 * L2: Evolution utilities for the scale factor
 * ======================================================================== */

/**
 * Compute the redshift at temperature T.
 *
 * z = T / T_CMB0 - 1
 * where T_CMB0 = 2.7255 K is the present-day CMB temperature.
 *
 * @param T_MeV    Temperature [MeV]
 * @return         Redshift z
 *
 * Complexity: O(1)
 */
double bbn_redshift(double T_MeV);

/**
 * Compute the scale factor at temperature T (normalized to a(T_CMB0) = 1).
 *
 * a(T) = T_CMB0 / T  (for T >> T_CMB0)
 *
 * More precisely, from entropy conservation:
 *   a(T) = (g_*S(T0)/g_*S(T))^(1/3) * T_CMB0 / T
 * with g_*S(T0) = 3.909.
 *
 * @param T_MeV    Temperature [MeV]
 * @return         Scale factor a(T)
 *
 * Complexity: O(1)
 */
double bbn_scale_factor(double T_MeV);

/**
 * Compute the horizon size (Hubble radius) at temperature T.
 *
 * d_H(T) = c / H(T)  [comoving Hubble radius]
 *
 * At BBN (T ~ 0.1 MeV, t ~ 174 s), d_H ~ 1.5e-4 Mpc (comoving),
 * corresponding to ~10^22 cm (physical).
 *
 * @param T_MeV    Temperature [MeV]
 * @return         Physical Hubble radius [cm]
 *
 * Complexity: O(1)
 */
double bbn_hubble_radius(double T_MeV);

#ifdef __cplusplus
}
#endif

#endif /* BBN_THERMODYNAMICS_H */
