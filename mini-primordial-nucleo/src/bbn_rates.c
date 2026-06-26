/**
 * @file bbn_rates.c
 * @brief Detailed nuclear reaction rate derivations and nuclear physics
 *
 * This module provides the fundamental nuclear physics underlying BBN
 * reaction rates: Gamow peak theory, S-factors, barrier penetration,
 * resonant and non-resonant cross sections, and Maxwellian averaging.
 *
 * The key physical concepts:
 *   1. Coulomb barrier penetration: charged-particle reactions are
 *      suppressed by the Gamow factor exp(-2 pi eta_G).
 *   2. The Gamow peak: convolution of Maxwell-Boltzmann distribution
 *      (exp(-E/kT)) with barrier penetration (exp(-sqrt(E_G/E))) gives
 *      a narrow energy window where most reactions occur.
 *   3. Astrophysical S-factor: slowly-varying part of cross section
 *      after removing the Gamow penetration factor.
 *
 * Course Mapping:
 *   MIT 8.942 — Nuclear reaction rates in the early universe
 *   Caltech Ph 230 — Nuclear astrophysics fundamentals
 *   Cambridge Part III — Thermonuclear reactions
 *
 * Reference:
 *   Iliadis, C. (2007) "Nuclear Physics of Stars", Ch. 3
 *   Rolfs & Rodney (1988) "Cauldrons in the Cosmos"
 *   Clayton, D.D. (1968) "Principles of Stellar Evolution and Nucleosynthesis"
 */

#include "bbn_constants.h"
#include "bbn_reactions.h"
#include <math.h>

/* ===================================================================
 * L3 L4: Coulomb barrier penetration — Gamow factor
 *
 * For two nuclei with charges Z1, Z2 and reduced mass mu at center-of-mass
 * energy E, the s-wave barrier penetration probability is:
 *
 *   P(E) ~ exp(-2 pi eta_G) = exp(-sqrt(E_G / E))
 *
 * where the Gamow energy is:
 *   E_G = 2 mu c^2 (pi alpha Z1 Z2)^2
 *       ~ 0.978 Z1^2 Z2^2 mu_amu MeV
 *
 * where mu_amu is the reduced mass in atomic mass units.
 *
 * This WKB approximation is accurate to ~10% for E << E_coulomb.
 * =================================================================== */

/**
 * Compute the Gamow energy E_G for a pair of nuclei.
 *
 * E_G = 2 mu c^2 (pi alpha Z1 Z2)^2
 *
 * where mu = m1*m2/(m1+m2) is the reduced mass.
 *
 * @param Z1        Charge of first nucleus
 * @param Z2        Charge of second nucleus
 * @param mass1_amu Mass of first nucleus [amu]
 * @param mass2_amu Mass of second nucleus [amu]
 * @return          Gamow energy [MeV]
 *
 * Complexity: O(1)
 */
double bbn_gamow_energy(int Z1, int Z2, double mass1_amu, double mass2_amu) {
    if (Z1 <= 0 || Z2 <= 0) return 0.0;
    if (mass1_amu <= 0.0 || mass2_amu <= 0.0) return 0.0;

    /* Reduced mass in amu */
    double mu_amu = (mass1_amu * mass2_amu) / (mass1_amu + mass2_amu);
    /* mu c^2 in MeV */
    double mu_MeV = mu_amu * 931.494102;

    /* Fine-structure constant */
    double alpha = BBN_ALPHA_EM;

    /* E_G = 2 mu c^2 (pi alpha Z1 Z2)^2 */
    double E_G = 2.0 * mu_MeV * M_PI * M_PI * alpha * alpha * Z1 * Z1 * Z2 * Z2;

    return E_G;
}

/**
 * Compute the s-wave Gamow penetration factor at energy E.
 *
 * P(E) = exp(-sqrt(E_G / E))
 *
 * For p + p reaction at solar core (T6=15, E~1 keV): P ~ 10^{-8}
 * For p + n reaction: E_G = 0 (no Coulomb barrier!), P = 1.
 *
 * @param E_MeV    Center-of-mass energy [MeV]
 * @param E_G_MeV  Gamow energy [MeV]
 * @return         Penetration factor [0, 1]
 *
 * Complexity: O(1)
 */
double bbn_gamow_penetration(double E_MeV, double E_G_MeV) {
    if (E_MeV <= 0.0) return 0.0;
    if (E_G_MeV <= 0.0) return 1.0;  /* No Coulomb barrier */

    double arg = sqrt(E_G_MeV / E_MeV);
    if (arg > 50.0) return 0.0;
    return exp(-arg);
}

/**
 * Compute the energy of the Gamow peak — the most effective energy
 * for thermonuclear reactions at temperature T.
 *
 * The reaction rate integrand is:
 *   exp(-E/kT) * exp(-sqrt(E_G/E)) = exp( -E/kT - sqrt(E_G/E) )
 *
 * The saddle point (Gamow peak) is at:
 *   E_0 = (E_G (kT)^2 / 4)^{1/3}
 *       = 0.1220 (Z1^2 Z2^2 mu_amu)^{1/3} T9^{2/3} MeV
 *
 * This is typically much higher than kT:
 *   For d + d at T = 0.1 MeV (T9 = 1.16):
 *     E_G = 0.978 * 1 * 1 * (2.014*2.014)/(2.014+2.014) ~ 0.976 MeV
 *     kT = 0.00862 MeV
 *     E_0 = (0.976 * 0.00862^2 / 4)^{1/3}
 *          = (0.0000181)^{1/3} = 0.026 MeV >> kT
 *
 * @param T9        Temperature [10^9 K]
 * @param Z1, Z2    Nuclear charges
 * @param mu_amu    Reduced mass [amu]
 * @return          Gamow peak energy [MeV]
 *
 * Complexity: O(1)
 */
double bbn_gamow_peak_energy(double T9, int Z1, int Z2, double mu_amu) {
    if (T9 <= 0.0 || Z1 <= 0 || Z2 <= 0 || mu_amu <= 0.0) return 0.0;

    double E_G = bbn_gamow_energy(Z1, Z2, mu_amu, mu_amu);
    /* Actually we need the reduced mass for the real pair, but the function
     * signature gets mu_amu directly. E_G uses the same mu_amu.
     * Recompute E_G properly:
     */
    double mu_MeV = mu_amu * 931.494102;
    double alpha = BBN_ALPHA_EM;
    E_G = 2.0 * mu_MeV * M_PI * M_PI * alpha * alpha * Z1 * Z1 * Z2 * Z2;

    /* kT at T9: kT = T9 * 0.086173 MeV */
    double kT_MeV = T9 * 0.086173;

    /* E_0 = (E_G * (kT)^2 / 4)^{1/3} */
    double E_0 = pow(E_G * kT_MeV * kT_MeV / 4.0, 1.0/3.0);

    return E_0;
}

/**
 * Compute the width of the Gamow peak.
 *
 * The peak is approximately Gaussian with width:
 *   Delta = (4 / sqrt(3)) * (E_0 kT)^{1/2}
 *        ~ 2.309 * sqrt(E_0 * kT)
 *
 * This width determines which nuclear resonances can contribute
 * to the reaction rate at a given temperature.
 *
 * @param E_0_MeV   Gamow peak energy [MeV]
 * @param T9        Temperature [10^9 K]
 * @return          Gamow peak width (FWHM-ish) [MeV]
 *
 * Complexity: O(1)
 */
double bbn_gamow_peak_width(double E_0_MeV, double T9) {
    if (E_0_MeV <= 0.0 || T9 <= 0.0) return 0.0;

    double kT_MeV = T9 * 0.086173;
    return 2.309 * sqrt(E_0_MeV * kT_MeV);
}

/* ===================================================================
 * L4: Astrophysical S-factor
 *
 * The cross section for charged-particle reactions is:
 *   sigma(E) = (1/E) * exp(-2 pi eta_G) * S(E)
 *
 * where S(E) is the astrophysical S-factor, which contains the
 * purely nuclear physics (resonances, direct capture, etc.)
 * and varies slowly with energy.
 *
 * Extrapolation of S(E) from measured energies down to Gamow peak
 * energies is a major source of uncertainty in BBN rates.
 * =================================================================== */

/**
 * Compute the non-resonant S-factor using a Taylor expansion.
 *
 * S(E) ~ S(0) + S'(0) E + (1/2) S''(0) E^2
 *
 * For many BBN reactions, S(E) is approximately constant or
 * weakly energy-dependent near the Gamow peak.
 *
 * @param E_MeV     Center-of-mass energy [MeV]
 * @param S0        S-factor at E=0 [MeV barn]
 * @param S_prime   dS/dE at E=0 [barn]
 * @param S_dprime  d^2S/dE^2 at E=0 [barn/MeV]
 * @return          S(E) [MeV barn]
 *
 * Complexity: O(1)
 */
double bbn_s_factor_taylor(double E_MeV, double S0, double S_prime,
                            double S_dprime) {
    return S0 + S_prime * E_MeV + 0.5 * S_dprime * E_MeV * E_MeV;
}

/**
 * Compute the cross section from the S-factor at a given energy.
 *
 * sigma(E) = S(E) / E * exp(-sqrt(E_G/E))
 *
 * The 1/E factor comes from the de Broglie wavelength squared
 * (geometric cross section = pi * lambda^2 propto 1/E).
 *
 * @param E_MeV     Center-of-mass energy [MeV]
 * @param S_MeV_b   S-factor [MeV barn]
 * @param E_G_MeV   Gamow energy [MeV]
 * @return          Cross section [barn] (1 barn = 1e-24 cm^2)
 *
 * Complexity: O(1)
 */
double bbn_cross_section_from_sfactor(double E_MeV, double S_MeV_b,
                                       double E_G_MeV) {
    if (E_MeV <= 0.0) return 0.0;
    double penetration = bbn_gamow_penetration(E_MeV, E_G_MeV);
    return S_MeV_b / E_MeV * penetration;
}

/**
 * Compute the Maxwellian-averaged reaction rate from S-factor.
 *
 * <sigma v> = sqrt(8/(pi mu)) * (kT)^{-3/2}
 *             * integral_0^inf S(E) * exp(-E/kT - sqrt(E_G/E)) dE
 *
 * Using the saddle-point approximation (Gamow peak method):
 *   <sigma v> ~ 1.300e-15 * (Z1 Z2 / mu_amu)^{1/3}
 *               * S_eff(E_0) * tau^2 * exp(-tau)  [cm^3 s^{-1}]
 *
 * where tau = 3 E_0 / (kT) = 4.2487 (Z1^2 Z2^2 mu_amu / T9)^{1/3}
 *
 * @param T9         Temperature [10^9 K]
 * @param Z1, Z2     Nuclear charges
 * @param mu_amu     Reduced mass [amu]
 * @param S_eff_MeVb Effective S-factor at Gamow peak [MeV barn]
 * @return           <sigma v> [cm^3 s^{-1}]
 *
 * Complexity: O(1)
 */
double bbn_maxwellian_averaged_rate_sfactor(double T9, int Z1, int Z2,
                                              double mu_amu, double S_eff_MeVb) {
    if (T9 <= 0.0 || Z1 <= 0 || Z2 <= 0 || mu_amu <= 0.0) return 0.0;

    /* tau = 4.2487 * (Z1^2 Z2^2 mu_amu / T9)^{1/3} */
    double tau = 4.2487 * pow((Z1 * Z1 * Z2 * Z2 * mu_amu) / T9, 1.0/3.0);

    if (tau > 100.0) return 0.0;

    /* Prefactor: 1.300e-15 * (Z1 Z2 / mu_amu)^{1/3}  [cm^3 s^{-1} MeV^{-1} barn^{-1}] */
    double prefactor = 1.300e-15 * pow((Z1 * Z2) / mu_amu, 1.0/3.0);

    /* <sigma v> = prefactor * S_eff * tau^2 * exp(-tau) */
    double rate = prefactor * S_eff_MeVb * tau * tau * exp(-tau);

    /* Multiply by N_A to get N_A<sigma v> in cm^3 s^{-1} mol^{-1} */
    return rate;
}

/* ===================================================================
 * L4 L5: Nuclear reaction rate temperature sensitivity
 *
 * For charged-particle reactions, the rate has a steep temperature
 * dependence characterized by the exponent:
 *
 *   nu = d ln <sigma v> / d ln T
 *
 * For non-resonant reactions:
 *   nu = (tau - 2) / 3
 *
 * This is important for understanding how BBN abundances depend on
 * temperature (and hence on eta and N_eff).
 * =================================================================== */

/**
 * Compute the temperature sensitivity exponent for a non-resonant
 * charged-particle reaction.
 *
 * nu = d ln <sigma v> / d ln T = (tau - 2) / 3
 *
 * For d + d at T9 = 1 (tau = 4.2487 * (1*1*1.007/1)^{1/3} ~ 4.25):
 *   nu ~ (4.25 - 2) / 3 ~ 0.75
 *
 * For ^3He + ^4He -> ^7Be at T9 = 1 (Z1Z2=4, mu ~ 1.71):
 *   tau = 4.2487 * (16 * 1.71 / 1)^{1/3} ~ 12.7
 *   nu ~ (12.7 - 2) / 3 ~ 3.6
 *
 * Larger nu means steeper temperature dependence.
 *
 * @param T9        Temperature [10^9 K]
 * @param Z1, Z2    Nuclear charges
 * @param mu_amu    Reduced mass [amu]
 * @return          Temperature exponent nu
 *
 * Complexity: O(1)
 */
double bbn_rate_temperature_exponent(double T9, int Z1, int Z2,
                                      double mu_amu) {
    if (T9 <= 0.0 || Z1 <= 0 || Z2 <= 0 || mu_amu <= 0.0) return 0.0;

    double tau = 4.2487 * pow((Z1 * Z1 * Z2 * Z2 * mu_amu) / T9, 1.0/3.0);
    return (tau - 2.0) / 3.0;
}

/**
 * Compute the effective burning temperature range for a reaction.
 *
 * The reaction is active when the Gamow peak is within the
 * thermal distribution: E_0 should be accessible, i.e.,
 * the penetration factor is not vanishingly small.
 *
 * Practically: tau < 100 gives some rate, tau < 50 is easily observable.
 *
 * @param Z1, Z2    Nuclear charges
 * @param mu_amu    Reduced mass [amu]
 * @param T9_min    [out] Minimum T9 for significant rate
 * @param T9_max    [out] Maximum T9 (typically limited by photodisintegration)
 *
 * Complexity: O(1)
 */
void bbn_burning_window(int Z1, int Z2, double mu_amu,
                         double* T9_min, double* T9_max) {
    /* tau = 4.2487 * (Z1^2 Z2^2 mu_amu / T9)^{1/3}
     * Set tau_max = 100 for "barely burning"
     * => T9_min = Z1^2 Z2^2 mu_amu * (4.2487/100)^3
     *           = Z1^2 Z2^2 mu_amu * 7.67e-5
     */
    double coeff = 4.2487;
    if (T9_min) {
        *T9_min = (Z1 * Z1 * Z2 * Z2 * mu_amu) * pow(coeff / 100.0, 3.0);
    }
    /* Upper bound: when kT exceeds Q-value, photodisintegration dominates */
    if (T9_max) {
        *T9_max = 10.0; /* Rough upper bound in T9 units for BBN */
    }
}

/* ===================================================================
 * L4: Resonant reaction contributions
 *
 * A nuclear resonance at energy E_r (in the center-of-mass frame)
 * contributes an additional term to the cross section via the
 * Breit-Wigner formula:
 *
 *   sigma(E) = pi * lambda^2 * omega * Gamma_a Gamma_b / ((E - E_r)^2 + (Gamma/2)^2)
 *
 * where omega = (2J_r + 1) / ((2J_a + 1)(2J_b + 1)) is the statistical
 * spin factor, Gamma_a and Gamma_b are the entrance and exit channel
 * partial widths, and Gamma is the total width.
 *
 * The resonance contribution to the reaction rate is:
 *   N_A <sigma v>_res = 1.5394e11 * (omega gamma) / (mu_amu T9)^{3/2}
 *                       * exp(-11.605 E_r / T9)  [cm^3 s^{-1} mol^{-1}]
 *
 * where omega gamma = omega * Gamma_a Gamma_b / Gamma is the
 * resonance strength in MeV.
 * =================================================================== */

/**
 * Compute the resonant contribution to the reaction rate.
 *
 * @param T9               Temperature [10^9 K]
 * @param mu_amu           Reduced mass [amu]
 * @param E_r_MeV          Resonance energy in CM frame [MeV]
 * @param omega_gamma_MeV  Resonance strength omega*gamma [MeV]
 * @return                 N_A <sigma v>_resonant [cm^3 s^{-1} mol^{-1}]
 *
 * Complexity: O(1)
 */
double bbn_resonant_rate(double T9, double mu_amu, double E_r_MeV,
                          double omega_gamma_MeV) {
    if (T9 <= 0.0 || mu_amu <= 0.0 || E_r_MeV < 0.0) return 0.0;

    /* Prefactor from Iliadis Eq. 3.119 */
    double prefactor = 1.5394e11 * omega_gamma_MeV / pow(mu_amu * T9, 1.5);

    /* Boltzmann factor: E_r in MeV, kT = T9 * 0.086173 MeV */
    double exponent = -11.605 * E_r_MeV / T9; /* 11.605 = 1 MeV / (k_B * 10^9 K) */
    if (exponent < -700.0) return 0.0;

    return prefactor * exp(exponent);
}

/**
 * Check if a resonance at energy E_r contributes significantly
 * to the reaction rate at temperature T9.
 *
 * A resonance contributes if it falls within the Gamow peak:
 *   |E_r - E_0| < Delta/2
 *
 * @param E_r_MeV   Resonance energy [MeV]
 * @param E_0_MeV   Gamow peak energy [MeV]
 * @param delta_MeV Gamow peak width [MeV]
 * @return          1 if resonance is within the Gamow window, 0 otherwise
 *
 * Complexity: O(1)
 */
int bbn_resonance_in_gamow_window(double E_r_MeV, double E_0_MeV,
                                    double delta_MeV) {
    return (fabs(E_r_MeV - E_0_MeV) < 3.0 * delta_MeV) ? 1 : 0;
}

/* ===================================================================
 * L4: Electron screening corrections
 *
 * In the BBN plasma, the Coulomb potential between reacting nuclei
 * is screened by the background electron gas. The screening enhances
 * reaction rates by effectively lowering the Coulomb barrier.
 *
 * The screening factor f_screen multiplies the bare reaction rate:
 *   <sigma v>_screened = f_screen * <sigma v>_bare
 *
 * In the weak screening limit (Debye-Huckel):
 *   f_screen = exp( Z1 Z2 e^2 / (lambda_D kT) )
 *            = exp( 0.188 Z1 Z2 sqrt(rho T_6^{-3}) )
 *
 * where lambda_D is the Debye screening length.
 *
 * For BBN conditions (T ~ 0.1 MeV, n_b ~ 10^{20} cm^{-3}):
 *   f_screen - 1 ~ 10^{-4} to 10^{-6}
 * i.e., screening is negligible during BBN.
 * =================================================================== */

/**
 * Compute the electron screening enhancement factor.
 *
 * @param T9        Temperature [10^9 K]
 * @param Z1, Z2    Nuclear charges
 * @param n_b_cm3   Baryon number density [cm^{-3}]
 * @return          Screening factor f_screen >= 1.0
 *
 * Complexity: O(1)
 */
double bbn_electron_screening_factor(double T9, int Z1, int Z2,
                                      double n_b_cm3) {
    if (Z1 <= 0 || Z2 <= 0) return 1.0;
    if (T9 <= 0.0 || n_b_cm3 <= 0.0) return 1.0;

    /* Debye-Huckel weak screening:
     * f = exp(0.188 Z1 Z2 sqrt(rho * xi / T_6^3))
     *
     * where rho is density in g/cm^3, T_6 = T/10^6 K,
     * and xi = sum_i (X_i Z_i^2/A_i) ~ 1 for fully ionized H+He plasma.
     *
     * rho ~ m_u * n_b ~ 1.67e-24 * n_b_cm3 [g/cm^3]
     * T_6 = T9 * 1000  (since T9 = T/10^9 K, T_6 = T/10^6 K = 1000*T9)
     *
     * For BBN: T9 ~ 0.01-1, n_b ~ 1e18-1e24 cm^{-3}
     * The screening factor is typically < 1.0001.
     */
    double rho = 1.67e-24 * n_b_cm3;
    double T_6 = T9 * 1000.0;
    double xi = 1.0; /* Fully ionized H+He */

    double arg = 0.188 * Z1 * Z2 * sqrt(rho * xi / (T_6 * T_6 * T_6));
    if (arg > 10.0) arg = 10.0; /* Avoid overflow in exp */
    return exp(arg);
}

/* ===================================================================
 * L5: Rate comparison and reaction flow analysis
 * =================================================================== */

/**
 * Compare the rates of two competing reactions at a given temperature.
 *
 * This is useful for understanding BBN reaction flow:
 * - At T > 0.07 MeV: d(p,gamma)^3He >> d(d,n)^3He -> deuterium bottleneck
 * - At T ~ 0.07 MeV: d(d,n)^3He becomes competitive -> D burns rapidly
 * - At low T: ^3He(d,p)^4He dominates over ^3He(alpha,gamma)^7Be
 *
 * @param rxn1, rxn2  Reaction descriptors
 * @param T9          Temperature [10^9 K]
 * @return            rate1 / rate2, or -1 on error
 *
 * Complexity: O(1)
 */
double bbn_compare_reaction_rates(const bbn_reaction_t* rxn1,
                                   const bbn_reaction_t* rxn2,
                                   double T9) {
    if (!rxn1 || !rxn2 || T9 <= 0.0) return -1.0;

    double rate1 = bbn_reaction_rate_nacre(rxn1, T9);
    double rate2 = bbn_reaction_rate_nacre(rxn2, T9);

    if (rate2 <= 0.0) return -1.0;
    return rate1 / rate2;
}

/**
 * Identify the dominant destruction channel for a species at a given T.
 *
 * Scans through the reaction network to find which reaction has the
 * largest rate times reactant density product for consuming the species.
 *
 * @param species            Target species
 * @param network            Reaction network to search
 * @param n_reactions        Number of reactions
 * @param Y                  Abundance array (number fractions)
 * @param T9                 Temperature [10^9 K]
 * @param dominant_rxn_id    [out] ID of dominant reaction, or -1
 * @param dominant_rate      [out] Dominant destruction rate [s^{-1}]
 *
 * Complexity: O(N_reactions)
 */
void bbn_dominant_destruction_channel(bbn_species_t species,
                                       const bbn_reaction_t* network,
                                       int n_reactions,
                                       const double Y[BBN_SPECIES_COUNT],
                                       double T9,
                                       int* dominant_rxn_id,
                                       double* dominant_rate) {
    if (dominant_rxn_id) *dominant_rxn_id = -1;
    if (dominant_rate) *dominant_rate = 0.0;

    if (!network || n_reactions <= 0 || !Y) return;

    double max_rate = 0.0;
    int max_id = -1;

    for (int r = 0; r < n_reactions; r++) {
        const bbn_reaction_t* rxn = &network[r];

        /* Check if species is a reactant */
        int consumes = 0;
        for (int j = 0; j < rxn->n_reactants; j++) {
            if (rxn->reactants[j].species == species) {
                consumes = 1;
                break;
            }
        }
        if (!consumes) continue;

        double rate = bbn_reaction_rate_nacre(rxn, T9);
        if (rate <= 0.0) continue;

        if (rate > max_rate) {
            max_rate = rate;
            max_id = r;
        }
    }

    if (dominant_rxn_id) *dominant_rxn_id = max_id;
    if (dominant_rate) *dominant_rate = max_rate;
}

/* ===================================================================
 * L5: Q-value calculation from mass tables
 * =================================================================== */

/**
 * Compute the reaction Q-value from the mass excess table.
 *
 * Q = sum(mass_excess_reactants) - sum(mass_excess_products)
 *
 * Positive Q = exothermic; negative Q = endothermic.
 *
 * @param rxn_id  Reaction identifier
 * @return        Q-value [MeV], or 0.0 if invalid
 *
 * Complexity: O(1)
 */
double bbn_compute_qvalue(bbn_reaction_id_t rxn_id) {
    if (rxn_id < 0 || rxn_id >= RXN_COUNT) return 0.0;

    const bbn_reaction_t* rxn = &BBN_REACTION_NETWORK[rxn_id];

    double mass_reactants = 0.0;
    double mass_products = 0.0;

    for (int j = 0; j < rxn->n_reactants; j++) {
        bbn_species_t s = rxn->reactants[j].species;
        if (s < BBN_SPECIES_COUNT) {
            mass_reactants += BBN_MASS_EXCESS_MEV[s] * rxn->reactants[j].multiplicity;
        }
    }

    for (int j = 0; j < rxn->n_products; j++) {
        bbn_species_t s = rxn->products[j].species;
        if (s < BBN_SPECIES_COUNT) {
            mass_products += BBN_MASS_EXCESS_MEV[s] * rxn->products[j].multiplicity;
        }
    }

    return mass_reactants - mass_products;
}

