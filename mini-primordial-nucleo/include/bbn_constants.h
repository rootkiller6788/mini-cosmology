/**
 * @file bbn_constants.h
 * @brief Physical constants and fiducial parameters for Big Bang Nucleosynthesis
 *
 * Reference: Dodelson & Schmidt (2020) "Modern Cosmology", Chapters 3-4
 *            Steigman, G. (2007) "Primordial Nucleosynthesis in the Precision
 *            Cosmology Era", Ann. Rev. Nucl. Part. Sci. 57, 463-491
 *            Cyburt, R.H. et al. (2016) "Big Bang Nucleosynthesis: 2015".
 *            Rev. Mod. Phys. 88, 015004
 *
 * Course Mapping:
 *   MIT 8.942 Cosmology — BBN parameters and relic abundances
 *   Cambridge Part III — Early Universe physics
 *   Stanford PHYSICS 361 — Cosmological parameters
 *   Berkeley PHYS 231 — General Relativity/Cosmology
 *   Caltech Ph 205 — General Relativity & Cosmology
 *   Princeton PHY 535 — General Relativity & Cosmology
 *   Oxford C6 — Cosmology
 *   ETH 402-0891 — General Relativity & Cosmology
 */

#ifndef BBN_CONSTANTS_H
#define BBN_CONSTANTS_H

/* Mathematical constants (not in strict C11) */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifndef M_E
#define M_E  2.71828182845904523536
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* ========================================================================
 * L1 L2: Fundamental physical constants (CODATA 2022, PDG 2024)
 * ======================================================================== */

/** Planck mass M_Pl = sqrt(hbar*c/G) in GeV [PDG 2024] */
#define BBN_M_PLANCK_GEV      1.220890e19

/** Reduced Planck mass M_Pl,red = M_Pl / sqrt(8*pi) in GeV */
#define BBN_M_PLANCK_RED_GEV  2.435323e18

/** Newton gravitational constant G [m^3 kg^-1 s^-2, CODATA 2022] */
#define BBN_G_SI              6.67430e-11

/** Speed of light c [m/s] */
#define BBN_C_SI              2.99792458e8

/** Boltzmann constant k_B [J/K] */
#define BBN_KB_SI             1.380649e-23

/** Stefan-Boltzmann constant sigma [W m^-2 K^-4] */
#define BBN_SIGMA_SI          5.670374419e-8

/** Neutron mass m_n [MeV/c^2, PDG 2024] */
#define BBN_NEUTRON_MASS_MEV  939.565420

/** Proton mass m_p [MeV/c^2, PDG 2024] */
#define BBN_PROTON_MASS_MEV   938.272088

/** Electron mass m_e [MeV/c^2, PDG 2024] */
#define BBN_ELECTRON_MASS_MEV 0.510998950

/** Neutron-proton mass difference Delta_m = m_n - m_p [MeV] */
#define BBN_DELTA_M_MEV       1.293332

/** Neutron mean lifetime tau_n [s, PDG 2024] — fundamental to BBN n/p ratio */
#define BBN_NEUTRON_LIFETIME_S 878.4

/** Fermi coupling constant G_F [GeV^-2, from muon lifetime] */
#define BBN_GF_GEVM2          1.1663787e-5

/** Weak mixing angle sin^2 theta_W (on-shell scheme) at low energy */
#define BBN_SIN2_THETAW       0.23867

/** Fine-structure constant alpha = e^2/(4*pi*epsilon0*hbar*c) */
#define BBN_ALPHA_EM          0.0072973525693

/** Deuteron binding energy [MeV] — the deuterium bottleneck */
#define BBN_DEUTERON_BE_MEV   2.224566

/** Helium-4 binding energy per nucleon [MeV] */
#define BBN_HE4_BE_PERNUCL_MEV 7.073915

/** Nuclear magneton in MeV/T */
#define BBN_MU_N_MEV_PER_T    3.152451259e-14

/* ========================================================================
 * L1: Cosmological parameters
 * ======================================================================== */

/** CMB photon temperature today T_gamma0 [K, Fixsen et al. 2009] */
#define BBN_T_CMB0_K          2.7255

/** CMB photon temperature today in energy units [meV] */
#define BBN_T_CMB0_MEV        2.3489e-10

/** Hubble constant H_0 [km/s/Mpc, Planck 2018 TT+TE+EE+lowE] */
#define BBN_H0_KM_S_MPC       67.4

/** Dimensionless Hubble constant h = H_0 / 100 */
#define BBN_LITTLE_H          0.674

/** Physical baryon density omega_b = Omega_b h^2 [Planck 2018] */
#define BBN_OMEGA_B_H2        0.02233

/** Baryon-to-photon ratio eta x 10^10 (Planck 2018 CMB) */
#define BBN_ETA10_CMB         6.104

/** Baryon-to-photon ratio eta = n_b / n_gamma (dimensionless) */
#define BBN_ETA               6.104e-10

/** Effective number of relativistic species at BBN (standard model, 
 *  including partial neutrino heating: N_eff = 3.044 [de Salas & Pastor 2016]) */
#define BBN_N_EFF_SM          3.044

/** Effective number of neutrino species (integer-neutrino baseline) */
#define BBN_NNU_3             3.0

/** Radiation density parameter: rho_rad propto T^4, g_star counts degrees of freedom
 *  g_* = sum_bosons g_b + 7/8 * sum_fermions g_f */
#define BBN_GSTAR_EQUIL       10.75

/** g_* after e+e- annihilation (gamma + 3*nu with T_nu/T = (4/11)^(1/3)) */
#define BBN_GSTAR_ANNIHIL     3.363

/** g_*S for entropy density after e+e- annihilation */
#define BBN_GSTARS_AFTER      3.909

/** Effective degrees of freedom g_* at T ~ 1 MeV (e+- still relativistic) */
#define BBN_GSTAR_1MEV        10.75

/** Critical density today rho_c = 3 H_0^2 / (8*pi*G) [GeV cm^-3] */
#define BBN_CRITICAL_DENSITY_GEVCM3 1.05375e-5

/** Baryon density n_b0 today [cm^-3] from eta and CMB T0 */
#define BBN_NB0_CM3           2.515e-7

/* ========================================================================
 * L1 L4: BBN characteristic temperatures and timescales
 * ======================================================================== */

/** Neutrino decoupling temperature T_nud [MeV] (weak interaction freeze-out) */
#define BBN_T_NU_DECOUPLE_MEV 2.3

/** BBN start temperature — deuterium bottleneck opens [MeV] ~ 0.1 MeV
 *  Above this T, photodisintegration prevents significant D abundance */
#define BBN_T_START_MEV       0.1

/** BBN end temperature — most reactions freeze out [MeV] ~ 0.01 MeV
 *  Below this T, Coulomb barriers suppress further reactions */
#define BBN_T_END_MEV         0.01

/** Neutron freeze-out temperature T_f [MeV]
 *  Weak rates become slower than Hubble expansion rate */
#define BBN_T_FREEZE_MEV      0.7

/** Electron-positron annihilation temperature [MeV] (T ~ m_e) */
#define BBN_T_EP_ANNIHIL_MEV  0.511

/** QCD phase transition temperature [MeV] (rough upper bound for BBN) */
#define BBN_T_QCD_MEV         150.0

/**
 * BBN characteristic time t(T) in radiation era
 * t(s) ~ 1.32 x (1 MeV / T)^2  [Dodelson & Schmidt Eq. 3.93]
 * Derivation: t = (2H)^{-1} with 
 *   H = sqrt(8*pi*G/3 x pi^2 g_* T^4 / (30 hbar^3 c^5))
 * For g_* ~ 10.75, prefactor ~ 1.32 s MeV^2.
 */
#define BBN_TIME_PREFACTOR_S  1.32

/** Cosmic time at neutrino decoupling [s] */
#define BBN_T_NUD_TIME_S      0.25

/** Cosmic time at BBN start [s] */
#define BBN_T_START_TIME_S    174.0

/** Cosmic time at BBN end [s] */
#define BBN_T_END_TIME_S      17400.0

/** Time window of BBN: ~3 minutes to ~3 hours [Dodelson & Schmidt] */
#define BBN_DURATION_S        17226.0

/* ========================================================================
 * L1 L2: Nuclear species for BBN reaction network
 * ======================================================================== */

/** Enumeration of nuclear species tracked in the BBN network */
typedef enum {
    BBN_SPECIES_N   = 0,   /**< neutron n                     */
    BBN_SPECIES_P   = 1,   /**< proton p (^1H)                */
    BBN_SPECIES_D   = 2,   /**< deuteron d (^2H)              */
    BBN_SPECIES_T   = 3,   /**< triton t (^3H)                */
    BBN_SPECIES_HE3 = 4,   /**< helium-3 ^3He                 */
    BBN_SPECIES_HE4 = 5,   /**< helium-4 ^4He                 */
    BBN_SPECIES_LI6 = 6,   /**< lithium-6 ^6Li                */
    BBN_SPECIES_LI7 = 7,   /**< lithium-7 ^7Li                */
    BBN_SPECIES_BE7 = 8,   /**< beryllium-7 ^7Be              */
    BBN_SPECIES_COUNT = 9  /**< number of tracked species      */
} bbn_species_t;

/** Nuclear species metadata: Z, A, atomic mass [amu]
 *  [L1: Complete structural definition of each nuclide] */
typedef struct {
    bbn_species_t id;        /**< Species enum identifier          */
    const char*   symbol;    /**< Chemical symbol (e.g. "^4He")    */
    int           Z;         /**< Proton number (atomic number)    */
    int           A;         /**< Mass number (Z + N)              */
    double        mass_amu;  /**< Atomic mass in unified amu       */
    double        mass_MeV;  /**< Atomic mass excess in MeV/c^2    */
} bbn_nuclide_t;

/** Pre-computed nuclide data table [L1: complete isotopic definitions] */
extern const bbn_nuclide_t BBN_NUCLIDES[BBN_SPECIES_COUNT];

/** Pre-computed mass excess in MeV for each species (for reaction Q-values) */
extern const double BBN_MASS_EXCESS_MEV[BBN_SPECIES_COUNT];

/* ========================================================================
 * L4: Standard BBN (SBBN) fiducial yield predictions
 * ======================================================================== */

/** Primordial ^4He mass fraction Y_p (SBBN theory at Planck eta, N_eff=3.044)
 *  Y_p = 4 x n(^4He) / n_b = 2(n/p) / (1 + n/p) after freeze-out */
#define BBN_YP_SBBN             0.24672

/** Primordial D/H abundance ratio x 10^5 (SBBN theory at Planck eta) */
#define BBN_DH_SBBN_1E5         2.45

/** Primordial ^3He/H abundance ratio x 10^5 (SBBN theory) */
#define BBN_HE3H_SBBN_1E5       1.04

/** Primordial ^7Li/H abundance ratio x 10^10 (SBBN theory at Planck eta) */
#define BBN_LI7H_SBBN_1E10      4.89

/** Primordial ^6Li/H abundance ratio x 10^14 (SBBN theory) */
#define BBN_LI6H_SBBN_1E14      1.1

/** Observed D/H (quasar absorption systems, Cooke et al. 2018) x 10^5 */
#define BBN_DH_OBSERVED_1E5     2.527

/** Observed ^4He mass fraction Y_p (Aver et al. 2021) */
#define BBN_YP_OBSERVED         0.2449

/** Observed ^7Li/H x 10^10 (Spite plateau, Sbordone et al. 2010) */
#define BBN_LI7H_OBSERVED_1E10  1.58

/** Observational uncertainty for Y_p (+-1sigma) */
#define BBN_YP_OBS_ERROR        0.0040

/** Observational uncertainty for D/H (+-1sigma) x 10^5 */
#define BBN_DH_OBS_ERROR_1E5    0.030

/* ========================================================================
 * L4 L5: BBN nuclear reaction network — key reaction identifiers
 * ======================================================================== */

typedef enum {
    RXN_PN_GAMMA_D   = 0,   /**< p + n -> d + gamma (radiative capture)      */
    RXN_D_P_GAMMA_HE3 = 1,  /**< d + p -> ^3He + gamma                       */
    RXN_D_D_N_HE3    = 2,   /**< d + d -> n + ^3He                           */
    RXN_D_D_P_T      = 3,   /**< d + d -> p + t                              */
    RXN_T_D_N_HE4    = 4,   /**< t + d -> n + ^4He                           */
    RXN_HE3_N_P_T    = 5,   /**< ^3He + n -> p + t                          */
    RXN_HE3_D_P_HE4  = 6,   /**< ^3He + d -> p + ^4He                       */
    RXN_T_ALPHA_GAMMA_LI7 = 7,   /**< t + ^4He -> ^7Li + gamma (mass-7 production) */
    RXN_HE3_ALPHA_GAMMA_BE7 = 8, /**< ^3He + ^4He -> ^7Be + gamma (mass-7 prod.) */
    RXN_LI7_P_ALPHA_ALPHA = 9,   /**< ^7Li + p -> ^4He + ^4He (^7Li destruction)   */
    RXN_BE7_N_P_LI7     = 10,    /**< ^7Be + n -> p + ^7Li (cosmic-ray analog)      */
    RXN_N_P_E_NU        = 11,    /**< n -> p + e^- + nubar_e (beta-decay)           */
    RXN_P_E_N_NU        = 12,    /**< p + e^- -> n + nu_e (electron capture)        */
    RXN_N_NU_P_E        = 13,    /**< n + nu_e -> p + e^- (inverse beta)            */
    RXN_P_NU_E_N        = 14,    /**< p + nubar_e -> n + e^+ (inverse beta, LE)     */
    RXN_COUNT           = 15
} bbn_reaction_id_t;

/**
 * Expanded full reaction network set (for precision BBN)
 * These reactions become important at the < 0.1% abundance level
 */
typedef enum {
    RXN_FULL_D_P_GAMMA_HE3 = 0,
    RXN_FULL_D_D_N_HE3     = 1,
    RXN_FULL_D_D_P_T       = 2,
    RXN_FULL_D_D_GAMMA_HE4 = 3,   /**< d + d -> ^4He + gamma (suppressed)     */
    RXN_FULL_T_D_N_HE4     = 4,
    RXN_FULL_T_ALPHA_GAMMA_LI7 = 5,
    RXN_FULL_HE3_N_P_T     = 6,
    RXN_FULL_HE3_D_P_HE4   = 7,
    RXN_FULL_HE3_ALPHA_GAMMA_BE7 = 8,
    RXN_FULL_LI7_P_ALPHA_ALPHA   = 9,
    RXN_FULL_BE7_N_P_LI7    = 10,
    RXN_FULL_BE7_P_GAMMA_B8 = 11, /**< ^7Be + p -> ^8B + gamma (pp-chain)     */
    RXN_FULL_BE7_D_P_ALPHA_ALPHA = 12, /**< ^7Be + d -> p + 2^4He             */
    RXN_FULL_LI7_D_N_ALPHA_ALPHA = 13, /**< ^7Li + d -> n + 2^4He             */
    RXN_FULL_FULL_COUNT    = 14
} bbn_full_reaction_id_t;

/* ========================================================================
 * L2 L3: Key BBN epochs — temperature windows and their physics
 * ======================================================================== */

/** BBN epoch structure [L2: Core conceptual framework] */
typedef struct {
    double T_high;   /**< Upper temperature bound [MeV]   */
    double T_low;    /**< Lower temperature bound [MeV]   */
    double t_start;  /**< Cosmic time at T_high [s]       */
    double t_end;    /**< Cosmic time at T_low [s]        */
    const char* name;        /**< Epoch name                        */
    const char* description; /**< Physics description                */
} bbn_epoch_t;

/** Standard BBN epochs — the canonical timeline */
extern const bbn_epoch_t BBN_EPOCHS[7];

/* ========================================================================
 * L4: Element abundance type definitions
 * ======================================================================== */

/** Light-element primordial abundance result [L1: complete data type] */
typedef struct {
    bbn_species_t species;       /**< Nuclear species           */
    double        abundance_num; /**< Abundance by number relative to H */
    double        abundance_mass;/**< Mass fraction Y = A x n_X / n_b  */
    double        log_abundance; /**< log10(abundance_num) for plotting */
    double        sigma_low;     /**< Lower 1-sigma uncertainty bound      */
    double        sigma_high;    /**< Upper 1-sigma uncertainty bound      */
} bbn_abundance_t;

/** Complete BBN yield results for all light elements [L1: aggregate struct] */
typedef struct {
    double eta10;                  /**< eta x 10^10 (baryon-to-photon ratio)  */
    double N_eff;                  /**< Effective neutrino species used       */
    double tau_n_s;                /**< Neutron lifetime used [s]             */
    double Y_p;                    /**< ^4He mass fraction                    */
    double D_over_H;               /**< D/H number ratio                      */
    double He3_over_H;             /**< ^3He/H number ratio                   */
    double Li7_over_H;             /**< ^7Li/H number ratio                   */
    double Li6_over_H;             /**< ^6Li/H number ratio                   */
    double Be7_over_H;             /**< ^7Be/H number ratio (at BBN end)      */
    double n_p_ratio_freeze;       /**< n/p ratio at weak freeze-out          */
    double n_p_ratio_final;        /**< n/p ratio at BBN end                  */
    double deuterium_bottleneck_T; /**< Temp when D abundance peaks [MeV]     */
    bbn_abundance_t abundances[BBN_SPECIES_COUNT]; /**< Per-species detail    */
} bbn_yields_t;

#ifdef __cplusplus
}
#endif

#endif /* BBN_CONSTANTS_H */
