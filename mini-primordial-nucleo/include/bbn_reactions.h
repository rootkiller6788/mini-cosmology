/**
 * @file bbn_reactions.h
 * @brief Nuclear reaction network data structures and rate functions for BBN
 *
 * This header defines the complete nuclear reaction network used in
 * Big Bang Nucleosynthesis calculations. It covers:
 *   - Reaction connectivity (graph structure of the nuclear network)
 *   - Thermonuclear reaction rate parametrizations (NACRE, standard compilations)
 *   - Reverse rate computation via detailed balance
 *   - Photodisintegration rates
 *   - Weak interaction rates (n <-> p conversion)
 *
 * Reference: 
 *   Wagoner, R.V., Fowler, W.A., Hoyle, F. (1967) ApJ 148, 3
 *   Smith, M.S., Kawano, L.H., Malaney, R.A. (1993) ApJS 85, 219
 *   Angulo, C. et al. (1999) "NACRE", Nucl. Phys. A 656, 3
 *   Cyburt, R.H. et al. (2010) ApJS 189, 240
 *   Descouvemont, P. et al. (2004) "NACRE II", ADNDT 88, 203
 *
 * Course Mapping:
 *   MIT 8.942 — Nuclear reaction networks in BBN
 *   Caltech Ph 230 — Nuclear astrophysics
 *   Princeton PHY 535 — Early universe nucleosynthesis
 */

#ifndef BBN_REACTIONS_H
#define BBN_REACTIONS_H

#include "bbn_constants.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ========================================================================
 * L2 L3: Nuclear reaction representation
 *
 * A two-body nuclear reaction: a + b -> c + d  (or a + b -> c + gamma)
 * The reaction rate per unit volume is:
 *   R_ab->cd = n_a n_b <sigma v>_ab->cd   [cm^-3 s^-1]
 * where <sigma v> is the Maxwellian-averaged reaction rate.
 * ======================================================================== */

/** Reaction channel type */
typedef enum {
    RXN_TYPE_CAPTURE,      /**< Radiative capture: a + b -> c + gamma         */
    RXN_TYPE_CHARGE_EXCH,  /**< Charge exchange: e.g. ^3He + n -> p + t       */
    RXN_TYPE_FUSION,       /**< Fusion: a + b -> c + d (all massive)          */
    RXN_TYPE_WEAK,         /**< Weak interaction: beta-decay, electron capture */
    RXN_TYPE_PHOTODIS,     /**< Photodisintegration: gamma + c -> a + b        */
    RXN_TYPE_DECAY         /**< Spontaneous decay: c -> a + b + ...           */
} bbn_rxn_type_t;

/** Reaction participant specification */
typedef struct {
    bbn_species_t species;    /**< Nuclear species identifier */
    int           multiplicity; /**< Stoichiometric coefficient (usually 1)   */
} bbn_rxn_participant_t;

/**
 * Complete nuclear reaction descriptor [L2: core data structure]
 *
 * Each reaction stores:
 *  - Stoichiometry: reactants and products
 *  - Q-value: energy released (positive = exothermic)
 *  - Coulomb barrier proxy: Z1*Z2 of the reactants
 *  - Rate parametrization: functional form + coefficients
 */
typedef struct {
    bbn_reaction_id_t id;         /**< Reaction identifier                     */
    const char*       name;       /**< Human-readable reaction string         */
    bbn_rxn_type_t    type;       /**< Reaction type                           */

    /* Stoichiometry */
    bbn_rxn_participant_t reactants[3];  /**< Input species (pad unused with BBN_SPECIES_COUNT) */
    bbn_rxn_participant_t products[3];   /**< Output species                   */
    int n_reactants;                     /**< Number of reactant particles     */
    int n_products;                      /**< Number of product particles      */

    /* Energetics */
    double Q_value_MeV;           /**< Reaction Q-value [MeV]                  */
    double threshold_MeV;         /**< Threshold energy (0 if exothermic)      */
    double Z1Z2;                  /**< Product of reactant charges (Coulomb barrier proxy) */

    /* Rate parametrization (NACRE-style polynomial expansion) */
    /**
     * Thermonuclear reaction rate <sigma v> is parametrized as:
     *
     *   N_A <sigma v> = exp( a_0 + a_1/T9^(1/3) + a_2/T9^(2/3) + a_3/T9
     *                        + a_4*T9^(1/3) + a_5*T9^(2/3) + a_6*T9
     *                        + a_7*ln(T9) )
     *
     * where T9 = T / (10^9 K), valid over a specified T9 range.
     * N_A = Avogadro's number, so N_A<sigma v> has units [cm^3 s^-1 mol^-1].
     *
     * This is the standard 7-parameter REACLIB / NACRE parametrization form.
     */
    double rate_coeffs[8];        /**< a_0 through a_7 for rate parametrization */
    double T9_min;                 /**< Minimum T9 for validity of this fit     */
    double T9_max;                 /**< Maximum T9 for validity of this fit     */

    /** Reverse reaction ID (for detailed balance), -1 if no reverse */
    int reverse_id;
} bbn_reaction_t;

/* ========================================================================
 * L4 L5: Reaction rate functions
 * ======================================================================== */

/**
 * Compute the Maxwellian-averaged thermonuclear reaction rate N_A <sigma v>
 * using the NACRE/REACLIB parametrization.
 *
 * @param rxn     Reaction descriptor with rate coefficients
 * @param T9      Temperature in units of 10^9 K
 * @return        N_A <sigma v> in [cm^3 s^-1 mol^-1], or 0.0 if T9 out of range
 *
 * Theorem: Thermonuclear reaction rates are convolutions of the cross section
 * sigma(E) with the Maxwell-Boltzmann distribution:
 *   <sigma v> = sqrt(8/(pi mu)) (kT)^(-3/2) integral_0^inf sigma(E) E exp(-E/kT) dE
 *
 * Complexity: O(1) — exponential + polynomial evaluation
 */
double bbn_reaction_rate_nacre(const bbn_reaction_t* rxn, double T9);

/**
 * Compute the reverse reaction rate using the principle of detailed balance.
 *
 * For a reaction a + b <-> c + d, detailed balance gives:
 *   N_A <sigma v>_reverse = (N_A <sigma v>_forward) * 
 *     (g_a g_b / g_c g_d) * (m_a m_b / m_c m_d)^(3/2) * exp(-Q/kT)
 *
 * where g_i are statistical weights (2J_i+1) and m_i are masses.
 *
 * @param forward_rate  N_A <sigma v> for the forward reaction [cm^3 s^-1 mol^-1]
 * @param Q_MeV         Reaction Q-value [MeV] (positive = exothermic for forward)
 * @param T9            Temperature in units of 10^9 K
 * @param mu_factor     Statistical weight factor (g_a g_b)/(g_c g_d)
 * @param mass_factor   Mass ratio (m_a m_b / m_c m_d)^(3/2)
 * @return              N_A <sigma v> for the reverse reaction [cm^3 s^-1 mol^-1]
 *
 * Complexity: O(1)
 */
double bbn_detailed_balance_rate(double forward_rate, double Q_MeV, 
                                  double T9, double mu_factor, double mass_factor);

/**
 * Compute the photodisintegration rate for reaction gamma + C -> A + B.
 *
 * From detailed balance, relating photo-rate to capture rate:
 *   lambda_gamma(T) = (G_A G_B / G_C) * (mu kT / (2 pi hbar^2))^(3/2)
 *                     * exp(-Q/kT) * N_A <sigma v>_forward
 *
 * @param capture_rate   N_A <sigma v> for A + B -> C + gamma [cm^3 s^-1 mol^-1]
 * @param Q_MeV          Binding energy (positive = bound) [MeV]
 * @param T9             Temperature [10^9 K]
 * @param spin_factor    Statistical weight ratio g_A g_B / g_C
 * @param reduced_mass   Reduced mass of A+B system [amu]
 * @return               Photodisintegration rate [s^-1]
 *
 * Complexity: O(1)
 */
double bbn_photodisintegration_rate(double capture_rate, double Q_MeV,
                                     double T9, double spin_factor, 
                                     double reduced_mass);

/* ========================================================================
 * L4: Weak interaction rates for n <-> p conversion
 *
 * The weak rates control the neutron-to-proton ratio which is the
 * single most important input to BBN ^4He abundance.
 *
 * Three processes maintain n <-> p equilibrium above T_freeze:
 *   (a) n -> p + e^- + nubar_e       (neutron beta-decay)
 *   (b) n + nu_e -> p + e^-          (inverse beta decay, neutrinos from sea)
 *   (c) n + e^+ -> p + nubar_e       (positron capture)
 *   (d) p + e^- -> n + nu_e          (electron capture)
 *   (e) p + nubar_e -> n + e^+       (inverse positron emission)
 *
 * The total n -> p conversion rate is:
 *   Gamma_np = Gamma_npe_nubar + Gamma_n_nu_pe + Gamma_n_eplus_p_nubar
 * with detailed balance:
 *   Gamma_pn = Gamma_np * exp(-Delta_m / T)
 * ======================================================================== */

/**
 * Compute the total n -> p weak conversion rate at given temperature.
 *
 * Includes:
 *   - Beta decay (corrected for thermal effects and phase space)
 *   - Neutrino capture on neutrons (n + nu_e -> p + e^-)
 *   - Positron capture on neutrons (n + e^+ -> p + nubar_e)
 *
 * @param T_MeV   Temperature [MeV]
 * @param N_eff   Effective number of neutrino species (affects nu density)
 * @return        Total Gamma_np [s^-1]
 *
 * Derivation: The weak rate integral over electron/positron Fermi-Dirac
 * distributions, including Coulomb corrections for low-energy e+-.
 * At T >> m_e, all processes have similar rates ~ G_F^2 T^5.
 * At T << m_e, neutron beta-decay dominates with tau_n = 878.4 s.
 *
 * Complexity: O(1) — analytic approximation with phase space integrals
 */
double bbn_weak_np_rate(double T_MeV, double N_eff);

/**
 * Compute the total p -> n weak conversion rate at given temperature.
 *
 * Obtained from detailed balance:
 *   Gamma_pn = Gamma_np * exp(-Delta_m / T)
 *
 * @param T_MeV   Temperature [MeV]
 * @param N_eff   Effective number of neutrino species
 * @return        Total Gamma_pn [s^-1]
 *
 * Complexity: O(1)
 */
double bbn_weak_pn_rate(double T_MeV, double N_eff);

/**
 * Compute the neutron-to-proton ratio at weak interaction freeze-out.
 *
 * The freeze-out condition is Gamma_np(T_f) = H(T_f), i.e., the weak rate
 * equals the Hubble expansion rate. Below T_f, neutrons and protons are no
 * longer in chemical equilibrium.
 *
 * The freeze-out n/p ratio is approximately:
 *   (n/p)_f = exp(-Delta_m / T_f)
 *
 * After freeze-out, neutrons continue to decay with mean lifetime tau_n,
 * reducing the effective n/p ratio by the time deuterium synthesis begins:
 *   (n/p)_BBN = (n/p)_f * exp(-t_BBN / tau_n)
 *
 * @param eta10   Baryon-to-photon ratio x 10^10 (weak dependence)
 * @param N_eff   Effective number of neutrino species
 * @param tau_n_s Neutron mean lifetime [s]
 * @param T_f_out [out] Computed freeze-out temperature [MeV]
 * @return        n/p ratio at freeze-out
 *
 * Complexity: O(log(1/epsilon)) — root-finding in T
 */
double bbn_np_freezeout_ratio(double eta10, double N_eff, double tau_n_s, 
                               double* T_f_out);

/**
 * Compute the final n/p ratio at BBN end, accounting for free neutron decay
 * between freeze-out and deuterium synthesis.
 *
 * @param np_freeze  n/p ratio at weak freeze-out
 * @param t_freeze_s Time of freeze-out [s]
 * @param t_bbn_s    Time when deuterium synthesis begins [s]
 * @param tau_n_s    Neutron mean lifetime [s]
 * @return           n/p ratio at BBN onset
 *
 * Complexity: O(1) — exponential decay formula
 */
double bbn_np_decay_correction(double np_freeze, double t_freeze_s,
                                double t_bbn_s, double tau_n_s);

/* ========================================================================
 * L2 L3: Reaction network topology — graph representation
 * ======================================================================== */

/** The standard BBN reaction network (15 reactions, 9 species) */
extern const bbn_reaction_t BBN_REACTION_NETWORK[RXN_COUNT];

/** The extended precision BBN reaction network */
extern const bbn_reaction_t BBN_FULL_REACTION_NETWORK[RXN_FULL_FULL_COUNT];

/**
 * Reaction rate matrix R[i*RXN_COUNT+j]: if reaction j produces species i > 0,
 * if it consumes species i < 0, 0 if not involved.
 *
 * This defines the stoichiometric matrix of the nuclear reaction network.
 */
extern const int BBN_STOICH_MATRIX[BBN_SPECIES_COUNT][RXN_COUNT];

/**
 * Get the Q-value for a specific reaction.
 * @param rxn_id  Reaction identifier
 * @return        Q-value [MeV], 0.0 if reaction not found
 *
 * Complexity: O(1)
 */
double bbn_reaction_qvalue(bbn_reaction_id_t rxn_id);

/**
 * Get human-readable reaction string.
 * @param rxn_id  Reaction identifier
 * @return        String like "p + n -> d + gamma" or NULL if not found
 *
 * Complexity: O(1)
 */
const char* bbn_reaction_name(bbn_reaction_id_t rxn_id);

/**
 * Check if a reaction is active (exothermic or thermally accessible)
 * at a given temperature.
 *
 * @param rxn      Reaction descriptor
 * @param T9       Temperature [10^9 K]
 * @return         1 if active, 0 otherwise
 *
 * Complexity: O(1)
 */
int bbn_reaction_is_active(const bbn_reaction_t* rxn, double T9);

#ifdef __cplusplus
}
#endif

#endif /* BBN_REACTIONS_H */
