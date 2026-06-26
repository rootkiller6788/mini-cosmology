/**
 * @file bbn_abundances.h
 * @brief Light-element abundance calculation engine for BBN
 *
 * Computes primordial abundances of D, ^3He, ^4He, ^6Li, ^7Li
 * from the final n/p ratio and nuclear reaction network integration.
 *
 * The canonical BBN abundance waterfall:
 *   1. n/p freeze-out determines available neutrons
 *   2. Deuterium bottleneck: D forms but is photodisintegrated until T ~ 0.07 MeV
 *   3. Once D survives, rapid burning to ^4He: nearly all n end up in ^4He
 *   4. Residual D, ^3He, ^7Li abundances are sensitive "baryometers"
 *
 * Reference: 
 *   Bernstein, J., Brown, L.S., Feinberg, G. (1989) Rev. Mod. Phys. 61, 25
 *   Mukhanov, V. (2005) "Physical Foundations of Cosmology", Ch. 4
 *   Fields, B.D., Olive, K.A., Yeh, T-H., Young, C. (2020) JCAP 03, 010
 *
 * Course Mapping:
 *   MIT 8.942 — Light element abundances as cosmological probes
 *   Cambridge Part III — Primordial nucleosynthesis yields
 *   Oxford C6 — BBN predictions and observations
 */

#ifndef BBN_ABUNDANCES_H
#define BBN_ABUNDANCES_H

#include "bbn_constants.h"
#include "bbn_reactions.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ========================================================================
 * L2 L4: Abundance evolution — Boltzmann equations for nuclear network
 *
 * For each species i, the abundance evolution is governed by:
 *
 *   dY_i/dt = sum_{j,k} [Y_j Y_k N_A <sigma v>_jk->iX]
 *           - sum_{j} [Y_i Y_j N_A <sigma v>_ij->kl] * (Kronecker delta corrections)
 *
 * where Y_i = n_i / n_b is the number fraction relative to baryons.
 * The expansion of the universe enters through the Hubble rate H(T).
 *
 * Converting from time to temperature using:
 *   d/dt = -H(T) T d/dT   (in radiation era)
 * with H(T) = sqrt(8 pi G / 3 * rho_rad(T))
 * and rho_rad = (pi^2/30) g_* T^4
 * ======================================================================== */

/** Abundance state vector at one temperature point */
typedef struct {
    double T_MeV;                              /**< Temperature [MeV]              */
    double t_s;                                /**< Cosmic time [s]                */
    double Y[BBN_SPECIES_COUNT];               /**< Number fractions Y_i = n_i/n_b */
    double dY_dT[BBN_SPECIES_COUNT];           /**< Temperature derivatives        */
    double H;                                  /**< Hubble rate [s^-1]             */
    double rho_b;                              /**< Baryon density [g cm^-3]       */
    double n_b;                                /**< Baryon number density [cm^-3]  */
    double n_gamma;                            /**< Photon number density [cm^-3]  */
} bbn_abundance_state_t;

/**
 * Initialize the abundance state at high temperature (T >> 0.1 MeV).
 *
 * At T >> 0.1 MeV, only free neutrons and protons exist. All other
 * abundances are set to zero (or their NSE equilibrium values for testing).
 *
 * Initial n/p ratio is the equilibrium value:
 *   (n/p)_eq = exp(-Delta_m / T)
 *
 * @param state     [out] Initialized state structure
 * @param T_init_MeV Initial temperature [MeV] (typically ~100 MeV)
 * @param eta10     Baryon-to-photon ratio x 10^10
 *
 * Complexity: O(1)
 */
void bbn_abundance_init(bbn_abundance_state_t* state, double T_init_MeV, 
                         double eta10);

/**
 * Compute the Hubble expansion rate during the radiation era.
 *
 * H(T) = sqrt(8 pi G / 3 * rho_rad(T))
 * with rho_rad = (pi^2/30) g_*(T) T^4
 *
 * For T < m_e, g_* drops from 10.75 to 3.363 after e+e- annihilation.
 * This function includes the smooth crossover using an analytic fit.
 *
 * @param T_MeV   Temperature [MeV]
 * @return        Hubble rate H [s^-1]
 *
 * Derivation:
 *   H^2 = 8 pi G / (3 c^2) rho_rad
 *   rho_rad = rho_gamma + rho_nu + rho_e+- ...
 *   In natural units (hbar=c=k_B=1):
 *     H = sqrt(4 pi^3 G g_* / 45) T^2
 *     = 1.66 sqrt(g_*) T^2 / M_Pl
 *
 * Complexity: O(1) — analytic formula
 */
double bbn_hubble_rate_radiation(double T_MeV);

/**
 * Compute effective relativistic degrees of freedom g_*(T).
 *
 * Includes: photons (g=2), e+e- pairs (g=4 each, with Fermi factor 7/8),
 * and N_eff neutrino species (g=2 each, 7/8 factor).
 *
 * Uses a smooth interpolation for the e+e- annihilation transition
 * near T ~ m_e = 0.511 MeV.
 *
 * @param T_MeV   Temperature [MeV]
 * @param N_eff   Effective number of neutrino species
 * @return        g_*(T)
 *
 * Complexity: O(1) — analytic + smooth step function
 */
double bbn_gstar_effective(double T_MeV, double N_eff);

/**
 * Advance the BBN abundance state by one temperature step dT.
 *
 * Uses a semi-implicit Euler method for the stiff nuclear network ODEs.
 * The reaction rates are evaluated at the current temperature and the
 * abundance changes are computed from the stoichiometric matrix.
 *
 * @param state    [in/out] Current abundance state, updated in place
 * @param dT_MeV   Temperature step (negative for cooling)
 * @param reaction_network Array of reaction descriptors
 * @param n_reactions Number of reactions in the network
 * @return         0 on success, -1 if step too large or instability detected
 *
 * Complexity: O(N_species * N_reactions) per step
 */
int bbn_abundance_step(bbn_abundance_state_t* state, double dT_MeV,
                        const bbn_reaction_t* reaction_network, int n_reactions);

/**
 * Integrate the full BBN abundance evolution from T_start to T_end.
 *
 * This is the main BBN calculation engine. It integrates the nuclear
 * reaction network through the temperature range T_start -> T_end,
 * tracking all 9 species.
 *
 * The integration uses adaptive step size control: smaller steps near
 * the deuterium bottleneck (T ~ 0.07 MeV) where abundances change rapidly.
 *
 * @param result   [out] Final BBN yield results
 * @param eta10    Baryon-to-photon ratio x 10^10
 * @param N_eff    Effective number of neutrino species
 * @param tau_n_s  Neutron mean lifetime [s]
 * @param T_start  Initial temperature [MeV]
 * @param T_end    Final temperature [MeV]
 * @param n_steps  Number of integration steps (suggested: 500-2000)
 * @return         0 on success, -1 on integration failure
 *
 * Complexity: O(n_steps * N_species * N_reactions) 
 */
int bbn_abundance_integrate(bbn_yields_t* result, double eta10, double N_eff,
                             double tau_n_s, double T_start, double T_end,
                             int n_steps);

/**
 * Compute the primordial ^4He mass fraction Y_p from the n/p ratio.
 *
 * In the simplest approximation, all neutrons that survive to BBN
 * are incorporated into ^4He (the most tightly bound light nucleus).
 * Then:
 *   Y_p = 4 n_He4 / n_b = 4 * (n_n/2) / (n_n + n_p) 
 *       = 2 (n/p) / (1 + n/p)
 *
 * A more accurate formula accounts for small amounts of D, ^3He, and
 * tritium that do not end up in ^4He, and for ^4He destruction by
 * ^4He + D reactions.
 *
 * @param np_ratio  n/p ratio at BBN onset
 * @param D_over_H  [optional] D/H ratio, for correction; can be NULL
 * @param He3_over_H [optional] ^3He/H ratio, for correction; can be NULL
 * @return          Y_p mass fraction
 *
 * Complexity: O(1)
 */
double bbn_helium_mass_fraction(double np_ratio, double* D_over_H, 
                                 double* He3_over_H);

/**
 * Compute the primordial deuterium abundance D/H.
 *
 * The deuterium abundance is a steeply falling function of eta,
 * making D/H the best "baryometer" — it measures the cosmic baryon density.
 *
 * Analytic fitting formula (from BBN code calibration):
 *   D/H = 2.6e-5 * (6.1e-10 / eta)^1.6
 *
 * The physics: deuterium is the "bottleneck" to heavier element formation.
 * Higher baryon density -> faster D burning -> less residual D.
 *
 * At very low eta, D/H is high because reactions are slow.
 * At very high eta, D/H is low because D is rapidly processed to ^4He.
 *
 * @param eta10    Baryon-to-photon ratio x 10^10
 * @param N_eff    Effective number of neutrino species
 * @return         D/H number ratio
 *
 * Complexity: O(1) — analytic formula
 */
double bbn_deuterium_abundance(double eta10, double N_eff);

/**
 * Compute the primordial ^3He abundance ^3He/H.
 *
 * ^3He has a non-monotonic dependence on eta: it first rises then falls.
 * This is because at low eta, ^3He production from d+d is inefficient,
 * while at high eta, ^3He is rapidly burned via ^3He + d -> ^4He + p.
 *
 * @param eta10    Baryon-to-photon ratio x 10^10
 * @param N_eff    Effective number of neutrino species
 * @return         ^3He/H number ratio
 *
 * Complexity: O(1)
 */
double bbn_helium3_abundance(double eta10, double N_eff);

/**
 * Compute the primordial ^7Li abundance ^7Li/H.
 *
 * The ^7Li abundance has a distinctive "dip and rise" shape vs eta.
 * At low eta (eta10 < 3), ^7Li is produced mainly by ^3H(alpha,gamma)^7Li.
 * At high eta, ^7Li is produced mainly by ^3He(alpha,gamma)^7Be followed
 * by electron capture ^7Be(e^-,nu_e)^7Li (after BBN ends).
 *
 * The "lithium problem": SBBN predicts ^7Li/H ~ 4.9e-10 at Planck eta,
 * but observations show ^7Li/H ~ 1.6e-10 — a factor of ~3 discrepancy.
 *
 * @param eta10    Baryon-to-photon ratio x 10^10
 * @param N_eff    Effective number of neutrino species
 * @return         ^7Li/H number ratio
 *
 * Complexity: O(1) — analytic fitting formula
 */
double bbn_lithium7_abundance(double eta10, double N_eff);

/**
 * Compute the primordial ^6Li abundance ^6Li/H.
 *
 * ^6Li production in SBBN is extremely small (~10^-14 relative to H),
 * because the main production channel ^2H(alpha,gamma)^6Li has a very
 * small cross section. This makes ^6Li an important probe of non-standard
 * physics (e.g., cosmic ray production, decaying particles).
 *
 * @param eta10    Baryon-to-photon ratio x 10^10
 * @return         ^6Li/H number ratio
 *
 * Complexity: O(1)
 */
double bbn_lithium6_abundance(double eta10);

/**
 * Compute all light element abundances at once using analytic fitting
 * formulae calibrated to numerical BBN codes.
 *
 * This is the "fast BBN" function — runs in O(1) time using 
 * validated fitting formulae rather than full network integration.
 * Accuracy: ~1% for Y_p, ~3% for D/H, ~10% for ^7Li/H.
 *
 * @param result   [out] Filled bbn_yields_t structure
 * @param eta10    Baryon-to-photon ratio x 10^10
 * @param N_eff    Effective number of neutrino species
 * @param tau_n_s  Neutron mean lifetime [s]
 *
 * Complexity: O(1) — analytic formulae only
 */
void bbn_compute_abundances_analytic(bbn_yields_t* result, double eta10,
                                      double N_eff, double tau_n_s);

/**
 * Compute BBN yields with full parameter uncertainty propagation.
 *
 * Varies eta, N_eff, and tau_n within their uncertainty ranges and
 * returns the resulting abundance ranges.
 *
 * @param central    [out] Central value yields
 * @param low_1sig   [out] Lower 1-sigma bound yields
 * @param high_1sig  [out] Upper 1-sigma bound yields
 * @param eta10       Central eta10 value
 * @param deta10      eta10 uncertainty
 * @param N_eff       Central N_eff value
 * @param dN_eff      N_eff uncertainty
 *
 * Complexity: O(N_eval) where N_eval ~ 100 for Monte Carlo
 */
void bbn_abundance_uncertainty(bbn_yields_t* central, bbn_yields_t* low_1sig,
                                bbn_yields_t* high_1sig, double eta10, 
                                double deta10, double N_eff, double dN_eff);

/**
 * Compare predicted BBN abundances with observational values.
 *
 * Computes chi-squared between theory and observations for Y_p, D/H, ^7Li/H.
 * The lithium problem is quantified by the Li/H contribution to chi^2.
 *
 * @param theory    Predicted BBN yields
 * @param chi2_out  [out] Total chi^2
 * @param dof_out   [out] Degrees of freedom (typically 3)
 * @return          PTE (probability to exceed) or -1 if invalid
 *
 * Complexity: O(1)
 */
double bbn_compare_with_observations(const bbn_yields_t* theory,
                                      double* chi2_out, int* dof_out);

/* ========================================================================
 * L4 L5: Freeze-out and deuterium bottleneck functions
 * (Implemented in bbn_freezeout.c, declared here for network access)
 * ======================================================================== */

/** Compute equilibrium neutron fraction at temperature T */
double bbn_equilibrium_neutron_fraction(double T_MeV);

/** Compute weak interaction relaxation timescale */
double bbn_weak_relaxation_timescale(double T_MeV, double N_eff);

/** Integrate neutron fraction evolution through freeze-out */
double bbn_integrate_neutron_fraction(double T_start, double T_end,
                                       double N_eff, int n_steps);

/** Compute photon tail fraction above threshold energy */
double bbn_photon_tail_fraction(double T_MeV, double E_th_MeV);

/** Compute deuterium bottleneck temperature */
double bbn_deuterium_bottleneck_temperature(double eta10);

/** Compute neutron survival fraction from freeze-out to BBN onset */
double bbn_neutron_survival_fraction(double eta10, double N_eff);

/** Compute deuterium bottleneck duration */
double bbn_deuterium_bottleneck_duration(double eta10);

/** Compute sensitivities of n/p ratio to key parameters */
void bbn_freezeout_sensitivities(double eta10, double N_eff,
                                  double sensitivities[3]);

/** Print detailed freeze-out summary to stdout */
void bbn_freezeout_summary(double eta10, double N_eff);

#ifdef __cplusplus
}
#endif

#endif /* BBN_ABUNDANCES_H */
