/**
 * @file bbn_neutrino_physics.c
 * @brief Neutrino physics in Big Bang Nucleosynthesis
 *
 * Implements: neutrino decoupling temperature, N_eff parametrization,
 * neutrino temperature evolution, chemical potential effects,
 * scattering rates, and sterile neutrino constraints.
 *
 * Neutrinos play three crucial roles in BBN:
 *   1. Set expansion rate H(T) through energy density -> freeze-out T
 *   2. Electron neutrinos participate in n <-> p conversion rates
 *   3. N_eff probes physics beyond the Standard Model
 *
 * Course Mapping:
 *   MIT 8.942 — Neutrino cosmology
 *   Caltech Ph 230 — Neutrino physics in the early universe
 *   Oxford C6 — N_eff as a cosmological parameter
 *
 * Reference:
 *   Mangano et al. (2005) Nucl. Phys. B 729, 221
 *   de Salas & Pastor (2016) JCAP 07, 051
 *   Grohs et al. (2016) Phys. Rev. D 93, 083522
 */

#include "bbn_neutrino.h"
#include "bbn_thermodynamics.h"
#include "bbn_abundances.h"
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ===================================================================
 * L2 L4: Neutrino decoupling temperature
 * =================================================================== */

double bbn_neutrino_decoupling_temperature(double N_eff) {
    /*
     * Neutrinos decouple when their weak interaction rate falls below
     * the Hubble expansion rate.
     *
     * Weak interaction rate for nu_e + X -> nu_e + X:
     *   Gamma_weak ~ (7 pi / 24) G_F^2 T^5   (for T >> m_e)
     *
     * Hubble rate in radiation era:
     *   H = sqrt(8 pi G / 3 * (pi^2/30) g_* T^4)
     *     = 1.66 sqrt(g_*) T^2 / M_Pl
     *
     * Setting Gamma_weak(T_dec) = H(T_dec):
     *   T_dec^3 = 1.66 sqrt(g_*) / (M_Pl * (7 pi/24) G_F^2)
     *
     * With G_F = 1.1663787e-5 GeV^{-2}, M_Pl = 1.22089e19 GeV:
     *   T_dec ~ 2-3 MeV
     *
     * More precisely (from Enqvist et al. 1992, Nucl. Phys. B 373, 498):
     *   T_dec(nu_e) ~ 2.3 MeV
     *   T_dec(nu_mu,tau) ~ 3.5 MeV (only NC, smaller cross section)
     *
     * We compute the nu_e decoupling temperature, which is most relevant
     * for BBN since nu_e participate in n <-> p conversion.
     */

    double G_F = BBN_GF_GEVM2;       /* GeV^{-2} */
    double M_Pl = BBN_M_PLANCK_GEV;   /* GeV */

    /* g_* at decoupling: photons (2) + e+e- (3.5) + neutrinos (N_eff*1.75) */
    double g_star = 2.0 + 3.5 + 1.75 * N_eff;
    if (g_star < 1.0) g_star = 1.0;

    /* Prefactor: T_dec^3 = 40 sqrt(g_*) / (7 pi^3 M_Pl G_F^2) */
    double prefactor = 40.0 * sqrt(g_star) / (7.0 * M_PI * M_PI * M_PI * M_Pl * G_F * G_F);
    double T_dec_GeV = pow(prefactor, 1.0/3.0);
    double T_dec_MeV = T_dec_GeV * 1000.0;

    return T_dec_MeV;
}

/* ===================================================================
 * L2: Neutrino temperature after decoupling
 * =================================================================== */

double bbn_neutrino_temperature(double T_gamma_MeV) {
    /*
     * Before e+e- annihilation: T_nu = T_gamma
     * After e+e- annihilation: T_nu = (4/11)^(1/3) T_gamma ~ 0.714 T_gamma
     *
     * The transition occurs when e+e- annihilate and their entropy
     * is transferred to photons but not to neutrinos (already decoupled).
     *
     * From entropy conservation:
     *   (g_*S a^3 T_gamma^3)_before = (g_*S a^3 T_gamma^3)_after
     *   and a^3 T_nu^3 = const (neutrinos free-stream)
     *
     * Before annihilation: g_*S = 2 + 7/8 * (4+6) = 43/4 = 10.75
     *   (photons + e+e- pairs + 3 neutrino species)
     * After annihilation: g_*S = 2 (photons only, neutrinos decoupled)
     *   But neutrinos still have their own entropy at T_nu.
     *
     * The ratio T_gamma/T_nu after annihilation:
     *   (T_gamma/T_nu)^3 = (11/4)
     *
     * Derivation: Entropy in e+e- + photons before = 2 + 7/8*4 = 11/2 (per DOF)
     * After: entropy only in photons = 2 (per DOF)
     * So T_gamma^3 after = (11/4) T_gamma^3 before
     * And since T_nu scales with expansion (no heating):
     * T_gamma/T_nu = (11/4)^(1/3) from that point on.
     */

    return bbn_photon_neutrino_temp_ratio(T_gamma_MeV);
}

/* ===================================================================
 * L2 L4: N_eff — Effective number of neutrino species
 * =================================================================== */

double bbn_Neff_standard_model(void) {
    /*
     * Standard Model prediction for N_eff:
     *
     * In the simplest picture (instantaneous decoupling, no QED):
     *   N_eff = 3 exactly (one for each neutrino flavor)
     *
     * With three corrections:
     *   1. Incomplete neutrino decoupling: neutrinos share some of the
     *      e+e- entropy because they are not fully decoupled at annihilation.
     *      This adds Delta N_eff ~ +0.034.
     *   2. Finite-temperature QED corrections to the plasma equation of state:
     *      modifies the plasma pressure and energy density.
     *      Adds Delta N_eff ~ +0.010.
     *   3. Neutrino oscillations: keep the three flavors nearly equilibrated,
     *      slightly modifying the energy sharing.
     *
     * Total: N_eff(SM) = 3.044 [de Salas & Pastor 2016]
     *
     * Reference: Mangano et al. (2005), de Salas & Pastor (2016)
     */
    return 3.044;
}

double bbn_Neff_to_rho_fraction(double N_eff) {
    /*
     * Neutrino energy density relative to photon energy density:
     *
     *   rho_nu / rho_gamma = N_eff * (7/8) * (4/11)^(4/3)
     *
     * The factor:
     *   - (7/8) from Fermi-Dirac vs Bose-Einstein statistics
     *   - (4/11)^(4/3) from T_nu/T_gamma after e+e- annihilation
     *
     * For N_eff = 3.044:
     *   rho_nu / rho_gamma = 3.044 * 7/8 * (4/11)^(4/3)
     *                       = 3.044 * 0.875 * 0.308
     *                       = 0.821
     *
     * This means that at late times (after annihilation),
     * neutrinos contribute ~45% of the total radiation density.
     */

    double t_ratio4 = pow(4.0/11.0, 4.0/3.0);
    return N_eff * (7.0/8.0) * t_ratio4;
}

double bbn_Neff_hubble_factor(double T_MeV, double N_eff) {
    /*
     * Effect of N_eff on the Hubble expansion rate during BBN.
     *
     * H(T) propto sqrt(g_*(T, N_eff))
     *
     * The correction factor relative to N_eff = 3.044:
     *   f_H(N_eff) = sqrt(g_*(N_eff) / g_*(3.044))
     *
     * At T >> m_e (before e+e- annihilation, relevant for n/p freeze-out):
     *   g_* = 2 + 3.5 + 1.75 * N_eff  (since T_nu = T_gamma)
     *   = 5.5 + 1.75 * N_eff
     *
     * At T = 0.7 MeV (near freeze-out), electrons are still relativistic,
     * so the full g_* applies.
     *
     * A larger N_eff increases H(T), causing earlier weak freeze-out
     * and hence more neutrons -> higher ^4He abundance.
     * This is the primary BBN constraint on N_eff.
     */

    double g_ref = bbn_gstar_effective(T_MeV, 3.044);
    double g_N = bbn_gstar_effective(T_MeV, N_eff);

    if (g_ref <= 0.0) return 1.0;
    return sqrt(g_N / g_ref);
}

/* ===================================================================
 * L3 L4: Neutrino chemical potential effects
 * =================================================================== */

double bbn_neutrino_chemical_potential_correction(double np_equilibrium,
                                                   double xi_e) {
    /*
     * Non-zero electron neutrino chemical potential xi_e = mu_{nu_e}/T
     * modifies the n/p chemical equilibrium:
     *
     *   n + nu_e <-> p + e-
     *
     * Chemical equilibrium gives:
     *   mu_n + mu_nu = mu_p + mu_e
     *
     * With mu_e ~ 0 (charge neutrality), mu = -xi T:
     *   (n/p) = exp( -(m_n-m_p)/T - xi_e + mu_e/T )
     *        ~ exp( -Delta_m/T - xi_e )
     *
     * A positive xi_e (excess nu_e over nubar_e) shifts equilibrium
     * toward protons, reducing ^4He abundance.
     *
     * BBN constrains: |xi_e| <~ 0.01 at 95% CL.
     */

    if (fabs(xi_e) > 10.0) {
        /* Large degeneracy — return modified value */
        return np_equilibrium * exp(-xi_e);
    }

    /* For small xi, use linear approximation */
    return np_equilibrium * (1.0 - xi_e);
}

double bbn_degenerate_neutrino_energy_factor(double xi) {
    /*
     * Energy density of a degenerate neutrino gas relative to
     * the non-degenerate case.
     *
     * For a Fermi-Dirac distribution with chemical potential mu = xi*T:
     *   rho(xi) / rho(0) = (7/120 pi^4)^{-1}
     *     * integral_0^inf dx x^3 [1/(exp(x-xi)+1) + 1/(exp(x+xi)+1)]
     *
     * For |xi| << 1 (series expansion):
     *   rho(xi)/rho(0) = 1 + (30/(7 pi^2)) xi^2 + (15/(7 pi^4)) xi^4 + ...
     *                  ~ 1 + 0.434 xi^2 + 0.022 xi^4
     *
     * For larger |xi|, the full integral gives:
     *   rho(xi)/rho(0) = 1 + 0.434 xi^2 + 0.022 xi^4 + 0.0006 xi^6 + ...
     *
     * Reference: Kang & Steigman (1992) Nucl. Phys. B 372, 494
     *            Lesgourgues & Pastor (2006) Phys. Rept. 429, 307
     */

    double xi2 = xi * xi;
    double xi4 = xi2 * xi2;

    /* Series expansion valid for |xi| < pi */
    if (fabs(xi) < 2.0) {
        return 1.0 + 0.434295 * xi2 + 0.022385 * xi4;
    }

    /* For larger degeneracy, use the exact integral approximation */
    /* rho/rho(0) ~ 0.5 + 0.125 * (xi/pi)^4 + ... for large xi */
    double ratio = fabs(xi) / M_PI;
    return 0.5 + 0.125 * ratio * ratio * ratio * ratio;
}

/* ===================================================================
 * L2 L4: Neutrino scattering and thermalization
 * =================================================================== */

double bbn_neutrino_electron_scattering_rate(double T_MeV,
                                              bbn_neutrino_flavor_t flavor) {
    /*
     * nu_e + e+- -> nu_e + e+- scattering rate.
     *
     * For electron neutrinos, both charged-current (W exchange) and
     * neutral-current (Z exchange) contribute.
     *
     * For mu and tau neutrinos, only NC contributes.
     *
     * The total cross section at low energy (E_nu << m_W):
     *   sigma(nu_e e -> nu_e e) ~ 17.2e-44 cm^2 * E_nu(MeV)  (CC + NC)
     *   sigma(nu_mu e -> nu_mu e) ~ 2.4e-44 cm^2 * E_nu(MeV) (NC only)
     *
     * The scattering rate: Gamma = n_e <sigma v> ~ n_e * sigma * c
     *
     * At T >> m_e: n_e ~ 0.18 T^3, E_nu ~ 3.15 T
     *   => Gamma ~ G_F^2 T^5
     */

    if (T_MeV <= 0.0) return 0.0;

    double G_F = BBN_GF_GEVM2;
    (void)BBN_ELECTRON_MASS_MEV; /* m_e used for scaling reference */

    /* Cross section prefactor in natural units (GeV^{-2}) */
    /* sigma = G_F^2 s / pi, with s ~ 2 E_nu E_e ~ 6 T^2 */
    double cross_section_prefactor;

    if (flavor == BBN_NU_E) {
        /* CC + NC: g_L = sin^2 theta_W + 0.5, g_R = sin^2 theta_W */
        cross_section_prefactor = 1.8;
    } else {
        /* NC only: g_L = sin^2 theta_W - 0.5, g_R = sin^2 theta_W */
        cross_section_prefactor = 0.34;
    }

    /* T in GeV for dimensional consistency */
    double T_GeV = T_MeV * 1e-3;

    /* Number density of e+- pairs */
    double n_e = bbn_ep_pair_density(T_MeV);

    /* Rate = n_e * sigma * c
     * sigma ~ prefactor * G_F^2 * T^2 (in GeV^{-2})
     * n_e ~ T^3 (in cm^{-3})
     * sigma in cm^2: multiply by (hbar c)^2 = (0.197327 GeV fm)^2
     *              = 3.894e-26 GeV^2 cm^2
     *
     * Actually: sigma[natural] = prefactor * G_F^2 * T_GeV^2 (GeV^{-2})
     *   sigma[cm^2] = sigma[natural] * (hbar c)^2
     *                = sigma[natural] * 3.894e-26 cm^2
     *
     * n_e[cm^{-3}] * sigma[cm^2] * c[cm/s] = rate[1/s]
     *   = n_e * prefactor * G_F^2 * T_GeV^2 * 3.894e-26 * 2.998e10
     */

    double sigma_cm2 = cross_section_prefactor * G_F * G_F * T_GeV * T_GeV * 3.894e-26;

    /* Rate [s^{-1}] */
    double Gamma = n_e * sigma_cm2 * BBN_C_SI * 100.0;  /* c in cm/s */

    return Gamma;
}

double bbn_neutrino_neutrino_scattering_rate(double T_nu_MeV) {
    /*
     * nu + nu -> nu + nu (neutral current only).
     *
     * This process keeps different neutrino flavors in thermal
     * equilibrium with each other even after decoupling from e+-.
     *
     * The rate scales as: Gamma ~ G_F^2 T_nu^5
     *
     * For T_nu ~ 1 MeV: Gamma_{nu-nu} ~ 0.1 s^{-1},
     * much smaller than H ~ 1 s^{-1} but not completely negligible.
     */

    if (T_nu_MeV <= 0.0) return 0.0;

    double G_F = BBN_GF_GEVM2;
    double T_GeV = T_nu_MeV * 1e-3;
    double n_nu = bbn_neutrino_number_density(T_nu_MeV);

    /* Cross section for nu-nu scattering (NC):
     * sigma ~ G_F^2 s / (4 pi), with s ~ 2 E1 E2 ~ 2*(3.15 T)^2 */
    double sigma_cm2 = 0.5 * G_F * G_F * T_GeV * T_GeV * 3.894e-26;
    double c_cms = BBN_C_SI * 100.0;

    return n_nu * sigma_cm2 * c_cms;
}

int bbn_neutrino_is_coupled(double T_MeV, bbn_neutrino_flavor_t flavor) {
    /*
     * Neutrinos are coupled if their scattering rate exceeds
     * the Hubble expansion rate:
     *   Gamma_{nu-e}(T) > H(T)
     */

    double Gamma = bbn_neutrino_electron_scattering_rate(T_MeV, flavor);
    double H = bbn_hubble_rate_radiation(T_MeV);

    return (Gamma > H) ? 1 : 0;
}

/* ===================================================================
 * L2 L4: Neutrino mass constraints from cosmology
 * =================================================================== */

double bbn_neutrino_mass_bound_eV(void) {
    /*
     * Cosmological upper bound on sum of neutrino masses.
     *
     * Planck 2018 (TT+TE+EE+lowE+lensing+BAO):
     *   sum m_nu < 0.12 eV (95% CL)
     *
     * With neutrino oscillation data (delta m^2 values):
     *   Normal hierarchy: m1 < m2 < m3
     *     sum m_nu(min) ~ 0.059 eV (if lightest = 0)
     *   Inverted hierarchy: m3 < m1 < m2
     *     sum m_nu(min) ~ 0.099 eV (if lightest = 0)
     *
     * BBN contributes indirectly: massive neutrinos affect N_eff
     * and expansion rate. If m_nu >~ 0.5 MeV, neutrinos would be
     * non-relativistic during BBN and have very different effects.
     */

    return 0.12; /* eV, 95% CL upper bound from Planck+BAO */
}

int bbn_neutrino_is_relativistic(double m_nu_eV, double T_MeV) {
    /*
     * A neutrino is relativistic if its average kinetic energy
     * greatly exceeds its rest mass:
     *   <E> = 3.15 T >> m_nu
     *
     * During BBN (T > 0.01 MeV = 10 keV = 10^7 eV):
     *   - Neutrinos with m_nu < 1 MeV are relativistic
     *   - All known active neutrinos (m < 1 eV) are ultra-relativistic
     *
     * After BBN, neutrinos become non-relativistic when:
     *   T_nu(z) ~ m_nu / 3.15
     *   => z_nr ~ 59000 * (m_nu / 1 eV)
     */

    if (m_nu_eV <= 0.0) return 1;

    /* Average thermal energy: <E> = 3.15 T for FD distribution */
    double E_avg_eV = 3.15 * T_MeV * 1e6;

    /* Relativistic if E_avg > 10 * m */
    return (E_avg_eV > 10.0 * m_nu_eV) ? 1 : 0;
}

double bbn_sterile_neutrino_mixing_bound(void) {
    /*
     * Constraints on sterile neutrino mixing from BBN.
     *
     * A sterile neutrino nu_s that mixes with active neutrinos
     * would be populated by oscillations:
     *   nu_active <-> nu_sterile
     *
     * If thermalized, each sterile neutrino contributes Delta N_eff = 1.
     * BBN constrains N_eff to within ~0.3 of 3.044, so anything that
     * would fully thermalize a sterile neutrino is excluded.
     *
     * The mixing angle bound depends on Delta m^2:
     *   For Delta m^2 ~ 1 eV^2: sin^2(2 theta) <~ 10^{-3}
     *   For Delta m^2 ~ 100 eV^2: sin^2(2 theta) <~ 10^{-1}
     *
     * We return a representative bound for Delta m^2 ~ 1 eV^2.
     *
     * Reference: Dolgov et al. (2000) Nucl. Phys. B 580, 331
     */

    return 1e-3; /* Upper bound on sin^2(2 theta) for Delta m^2 ~ 1 eV^2 */
}

