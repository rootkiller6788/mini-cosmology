/**
 * @file bbn_neutrino.h
 * @brief Neutrino physics in Big Bang Nucleosynthesis
 *
 * Neutrinos play three crucial roles in BBN:
 *   1. They set the expansion rate H(T) through their energy density, which
 *      determines the freeze-out temperature of weak interactions.
 *   2. Electron neutrinos participate directly in n <-> p weak conversions.
 *   3. The effective number of neutrino species N_eff is both a prediction
 *      of the Standard Model (N_eff = 3.044) and a probe of new physics.
 *
 * The standard value N_eff = 3.044 (not exactly 3) arises because:
 *   - Electron neutrinos are slightly heated by e+e- annihilation
 *   - Neutrino oscillations keep flavors nearly equilibrated
 *   - Finite-temperature QED corrections affect the plasma
 *
 * Reference:
 *   Mangano, G. et al. (2005) Nucl. Phys. B 729, 221
 *   de Salas, P.F. & Pastor, S. (2016) JCAP 07, 051
 *   Grohs, E. et al. (2016) Phys. Rev. D 93, 083522
 *   Froustey, J. & Pitrou, C. (2020) Phys. Rev. D 101, 043524
 *
 * Course Mapping:
 *   MIT 8.942 — Neutrino cosmology
 *   Caltech Ph 230 — Neutrino physics in the early universe
 *   Oxford C6 — N_eff as cosmological parameter
 */

#ifndef BBN_NEUTRINO_H
#define BBN_NEUTRINO_H

#include "bbn_constants.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ========================================================================
 * L1: Neutrino species and properties
 * ======================================================================== */

/** Neutrino flavor enumeration */
typedef enum {
    BBN_NU_E  = 0,   /**< Electron neutrino nu_e                 */
    BBN_NU_MU = 1,   /**< Muon neutrino nu_mu                    */
    BBN_NU_TAU = 2,  /**< Tau neutrino nu_tau                    */
    BBN_NU_FLAVORS = 3
} bbn_neutrino_flavor_t;

/** Neutrino temperature state during BBN */
typedef struct {
    double T_nu_MeV;                 /**< Neutrino temperature [MeV]             */
    double T_gamma_MeV;              /**< Photon temperature [MeV]               */
    double T_nu_over_T_gamma;        /**< Temperature ratio ( = 1 before e+e- ann.) */
    double n_nu_cm3;                 /**< Neutrino number density per flavor [cm^-3] */
    double rho_nu_GeV_cm3;           /**< Neutrino energy density per flavor [GeV/cm^3] */
    double chemical_potential;       /**< Neutrino chemical potential (xi = mu/T) */
    bbn_neutrino_flavor_t flavor;    /**< Flavor identifier                      */
} bbn_neutrino_state_t;

/* ========================================================================
 * L2 L4: Neutrino decoupling physics
 * ======================================================================== */

/**
 * Determine the neutrino decoupling temperature.
 *
 * Neutrinos decouple when the weak interaction rate falls below
 * the Hubble expansion rate:
 *   Gamma_weak(T_dec) ~ H(T_dec)
 *
 * For neutrinos, the weak interaction rate scales as:
 *   Gamma_weak ~ G_F^2 T^5
 *
 * While the Hubble rate in radiation era is:
 *   H = sqrt(8 pi G / 3 * rho) ~ T^2 / M_Pl
 *
 * Setting Gamma_weak ~ H gives:
 *   T_dec ~ (1 / (G_F^2 M_Pl))^(1/3) ~ 2-3 MeV
 *
 * @param N_eff    Effective number of neutrino species
 * @return         Decoupling temperature [MeV]
 *
 * Reference: Kolb & Turner (1990) §5.2
 * Complexity: O(1) — analytic solution to equality condition
 */
double bbn_neutrino_decoupling_temperature(double N_eff);

/**
 * Compute the neutrino temperature after decoupling as a function
 * of the photon temperature, including the effects of e+e- annihilation.
 *
 * Before e+e- annihilation (T_gamma >> m_e): T_nu = T_gamma
 * After e+e- annihilation (T_gamma << m_e): 
 *   T_nu = (4/11)^(1/3) T_gamma ~ 0.714 T_gamma
 *
 * This function uses the exact entropy conservation integral:
 *   (T_nu/T_gamma)^3 = (g_*S(after) / g_*S(before)) * (11/4)
 *
 * @param T_gamma_MeV  Photon temperature [MeV]
 * @return             Neutrino temperature [MeV]
 *
 * Reference: Dodelson & Schmidt (2020) §3.3.3
 * Complexity: O(1) — analytic formula + smooth interpolation
 */
double bbn_neutrino_temperature(double T_gamma_MeV);

/**
 * Compute the neutrino-to-photon energy density ratio at given T.
 *
 * This ratio controls the total radiation density:
 *   rho_rad = rho_gamma * [1 + (7/8) * (4/11)^(4/3) * N_eff]
 *
 * where the factor (7/8) comes from Fermi vs Bose statistics.
 *
 * @param T_gamma_MeV  Photon temperature [MeV]
 * @param N_eff        Effective number of neutrino species
 * @return             rho_nu / rho_gamma
 *
 * Complexity: O(1)
 */
double bbn_neutrino_energy_fraction(double T_gamma_MeV, double N_eff);

/* ========================================================================
 * L2 L4: N_eff — Effective number of neutrino species
 *
 * N_eff parametrizes the total radiation density beyond photons:
 *   rho_rad = rho_gamma * [1 + (7/8)(4/11)^(4/3) N_eff]
 *
 * In the Standard Model:
 *   N_eff(SM) = 3.044  [de Salas & Pastor 2016]
 *   (3 from three neutrino species + 0.044 from partial heating and QED)
 *
 * Deviations from N_eff = 3.044 signal new physics:
 *   - Sterile neutrinos: Delta N_eff > 0
 *   - Dark radiation: Delta N_eff > 0
 *   - Low-reheating scenarios: N_eff < 3
 * ======================================================================== */

/**
 * Compute the Standard Model prediction for N_eff.
 *
 * N_eff(SM) = 3 * (1 + delta N_eff / 3)
 * where delta N_eff ~ 0.044 includes:
 *   - Incomplete neutrino decoupling (+0.034)
 *   - Finite-temperature QED corrections (+0.010)
 *   - Neutrino oscillations (flavor equilibration)
 *
 * @return   N_eff = 3.044
 *
 * Complexity: O(1)
 */
double bbn_Neff_standard_model(void);

/**
 * Convert N_eff to the equivalent number of fully thermalized
 * neutrino species.
 *
 * N_eff is defined such that:
 *   rho_nu = N_eff * (7/8) * (4/11)^(4/3) * rho_gamma
 *
 * @param N_eff   Effective number of neutrino species
 * @return        Radiation density contribution from neutrinos [rho_nu/rho_gamma]
 *
 * Complexity: O(1)
 */
double bbn_Neff_to_rho_fraction(double N_eff);

/**
 * Compute the effect of N_eff on the expansion rate during BBN.
 *
 * H(T) propto sqrt(g_*)
 * g_* = g_gamma + g_nu * N_eff
 *     = 2 + (7/8) * 2 * N_eff * (T_nu/T)^4
 *
 * A larger N_eff increases H(T), causing earlier weak freeze-out
 * and hence more neutrons, leading to higher ^4He abundance.
 * This is the primary BBN constraint on N_eff.
 *
 * @param T_MeV   Temperature [MeV]
 * @param N_eff   Effective number of neutrino species
 * @return        Correction factor to H relative to N_eff = 3
 *
 * Complexity: O(1)
 */
double bbn_Neff_hubble_factor(double T_MeV, double N_eff);

/* ========================================================================
 * L3 L4: Neutrino chemical potentials
 *
 * A neutrino chemical potential mu_nu (or degeneracy parameter xi = mu/T)
 * would affect:
 *   - The expansion rate (extra energy density from degenerate sea)
 *   - The n <-> p equilibrium ratio (if xi_e != 0)
 *   - Light element abundances
 *
 * BBN constrains xi_e to be very small: |xi_e| <~ 0.01.
 * ======================================================================== */

/**
 * Compute the correction to the n/p ratio from a non-zero electron
 * neutrino chemical potential xi_e = mu_{nu_e} / T.
 *
 * In equilibrium:
 *   n/p = exp(-Delta_m/T - xi_e)
 *
 * A positive xi_e (excess of nu_e over nubar_e) shifts equilibrium
 * toward protons, reducing ^4He.
 *
 * @param np_equilibrium  n/p ratio with xi_e = 0
 * @param xi_e            Electron neutrino degeneracy parameter
 * @return                Modified n/p ratio
 *
 * Complexity: O(1)
 */
double bbn_neutrino_chemical_potential_correction(double np_equilibrium, 
                                                   double xi_e);

/**
 * Compute the excess energy density from a degenerate neutrino sea.
 *
 * For |xi| << 1:
 *   delta rho_nu / rho_nu(0) ~ (15/(7 pi^2)) xi^2 + (15/(28 pi^4)) xi^4
 *
 * @param xi      Neutrino degeneracy parameter mu/T
 * @return        rho_nu(xi) / rho_nu(0) — energy density ratio
 *
 * Complexity: O(1) — analytic expansion
 *
 * Reference: Kang, H-S. & Steigman, G. (1992) Nucl. Phys. B 372, 494
 */
double bbn_degenerate_neutrino_energy_factor(double xi);

/* ========================================================================
 * L2 L4: Neutrino-electron scattering and thermalization
 * ======================================================================== */

/**
 * Compute the neutrino-electron scattering rate at temperature T.
 *
 * For nu_e + e+- -> nu_e + e+- (both charged-current and neutral-current):
 *   Gamma_{nu-e} ~ (7 pi/24) G_F^2 T^5  (relativistic, T >> m_e)
 *
 * For T <~ m_e, the rate is suppressed by the Boltzmann factor e^{-m_e/T}
 * as positrons disappear from the plasma.
 *
 * @param T_MeV    Temperature [MeV]
 * @param flavor   Neutrino flavor (affects whether CC contributes)
 * @return         Scattering rate [s^-1]
 *
 * Complexity: O(1)
 */
double bbn_neutrino_electron_scattering_rate(double T_MeV, 
                                              bbn_neutrino_flavor_t flavor);

/**
 * Compute the neutrino-neutrino scattering rate.
 *
 * For nu + nu -> nu + nu (neutral current):
 *   Gamma_{nu-nu} ~ G_F^2 T^5
 *
 * These processes keep neutrinos of different flavors in thermal
 * equilibrium with each other even after they decouple from e+-.
 *
 * @param T_nu_MeV  Neutrino temperature [MeV]
 * @return          Scattering rate [s^-1]
 *
 * Complexity: O(1)
 */
double bbn_neutrino_neutrino_scattering_rate(double T_nu_MeV);

/**
 * Determine whether neutrinos are coupled to the electromagnetic plasma
 * at given temperature.
 *
 * Neutrinos are coupled if:
 *   Gamma_{nu-e}(T) > H(T)
 *
 * @param T_MeV    Temperature [MeV]
 * @param flavor   Neutrino flavor
 * @return         1 if coupled, 0 if decoupled
 *
 * Complexity: O(1)
 */
int bbn_neutrino_is_coupled(double T_MeV, bbn_neutrino_flavor_t flavor);

/* ========================================================================
 * L2 L4: Cosmological neutrino mass constraints
 *
 * If neutrinos have mass, they contribute to the non-relativistic
 * matter density today:
 *   Omega_nu h^2 = sum_i m_{nu,i} / (93.14 eV)
 *
 * BBN provides an indirect constraint because massive neutrinos
 * would have been relativistic during BBN and contributed to N_eff.
 * ======================================================================== */

/**
 * Compute the neutrino mass sum constraint from BBN + CMB.
 *
 * sum_i m_{nu,i} < 0.12 eV (Planck 2018 + BAO, 95% CL) for normal hierarchy
 * This is the tightest cosmological bound on absolute neutrino mass.
 *
 * @return   Upper bound on sum m_nu [eV]
 *
 * Complexity: O(1)
 */
double bbn_neutrino_mass_bound_eV(void);

/**
 * Determine if a neutrino with given mass is relativistic at temperature T.
 *
 * A particle is relativistic if its average kinetic energy >> rest mass:
 *   <E> ~ 3.15 T > m_nu
 *
 * Neutrinos with m_nu < 0.01 eV are relativistic throughout BBN (T > 0.01 MeV).
 * Neutrinos with m_nu > 1 MeV would be non-relativistic during BBN and
 * contribute differently to N_eff — this is experimentally excluded.
 *
 * @param m_nu_eV  Neutrino mass [eV]
 * @param T_MeV    Temperature [MeV]
 * @return         1 if relativistic, 0 if non-relativistic
 *
 * Complexity: O(1)
 */
int bbn_neutrino_is_relativistic(double m_nu_eV, double T_MeV);

/**
 * Estimate the cosmological bound on sterile neutrino mixing from BBN.
 *
 * Sterile neutrinos that mix with active flavors would:
 *   1. Increase N_eff (if thermalized)
 *   2. Modify n <-> p rates (if electron-flavor mixing)
 *   3. Potentially decay and disrupt BBN
 *
 * @return   Upper bound on sin^2(2 theta) for Delta m^2 ~ 1 eV^2
 *
 * Complexity: O(1)
 */
double bbn_sterile_neutrino_mixing_bound(void);

#ifdef __cplusplus
}
#endif

#endif /* BBN_NEUTRINO_H */
