/**
 * @file lss_core.h
 * @brief Large-Scale Structure: Core Types, Cosmological Parameters, and Fundamental Functions
 *
 * Reference: Dodelson & Schmidt (2020) "Modern Cosmology", Ch. 2-4, 8
 *            Peacock (1999) "Cosmological Physics", Ch. 15-17
 *            Mo, van den Bosch & White (2010) "Galaxy Formation and Evolution", Ch. 4-6
 *
 * This module implements the core theoretical framework for cosmological
 * large-scale structure formation: linear perturbation theory, power
 * spectra, transfer functions, growth factors, and mass variance.
 *
 * Knowledge coverage:
 *   L1: CDM parameters, power spectrum, transfer function, growth factor D(a)
 *   L2: Linear perturbation theory, hierarchical structure formation
 *   L3: Fourier modes, Gaussian random fields, top-hat filtering
 *   L4: Linear growth equation, Friedmann background evolution
 */

#ifndef LSS_CORE_H
#define LSS_CORE_H

#include <stddef.h>
#include <stdint.h>

/* =========================================================================
 * L1: Core Definitions — Cosmological Parameters
 * =========================================================================
 *
 * A flat ΛCDM cosmology is fully specified by:
 *   Ω_m  — total matter density (CDM + baryons)
 *   Ω_b  — baryon density
 *   h    — dimensionless Hubble constant H₀ = 100h km/s/Mpc
 *   n_s  — scalar spectral index
 *   σ_8  — RMS mass fluctuation in 8 h⁻¹ Mpc spheres
 *   T_cmb — CMB temperature today
 *   N_eff — effective number of neutrino species
 *
 * Derived (assuming flatness Ω_Λ = 1 - Ω_m - Ω_r):
 *   Ω_Λ  — dark energy density
 *   Ω_r  — radiation density (photons + neutrinos)
 *   ρ_crit — critical density
 */

typedef struct {
    double Omega_m;     /**< Total matter density (baryons + CDM)         */
    double Omega_b;     /**< Baryon density                               */
    double Omega_L;     /**< Cosmological constant density                */
    double Omega_r;     /**< Radiation density (computed from T_cmb)      */
    double h;           /**< Dimensionless Hubble parameter               */
    double n_s;         /**< Scalar spectral index (Planck 2018: ~0.965)  */
    double sigma_8;     /**< RMS fluctuation in 8 h⁻¹ Mpc spheres         */
    double T_cmb;       /**< CMB temperature [K] (default 2.7255)         */
    double N_eff;       /**< Effective number of neutrino species (3.046) */
    double w;           /**< Dark energy equation of state (ΛCDM: w = -1) */
} CosmologicalParameters;

/** Planck 2018 best-fit ΛCDM parameters (TT,TE,EE+lowE+lensing).
 *  Ref: Planck Collaboration VI (2020), A&A 641, A6.
 */
CosmologicalParameters lss_params_planck2018(void);

/** WMAP 9-year best-fit parameters (Hinshaw+ 2013). */
CosmologicalParameters lss_params_wmap9(void);

/** Create a custom cosmology. Ω_r is computed automatically. */
CosmologicalParameters lss_params_custom(
    double Omega_m, double Omega_b, double h,
    double n_s, double sigma_8,
    double T_cmb, double N_eff, double w);

/* =========================================================================
 * L1: Hubble Expansion Rate H(a)
 * =========================================================================
 *
 * Friedmann equation in a flat universe:
 *   H²(a) = H₀² [Ω_m a⁻³ + Ω_r a⁻⁴ + Ω_Λ a^{-3(1+w)}]
 *
 * Ref: Dodelson & Schmidt §2.2
 */

/** Dimensionless Hubble parameter E(a) = H(a)/H₀.  O(1). */
double lss_efunc(const CosmologicalParameters *cp, double a);

/** Physical Hubble rate H(a) = 100 h E(a) [km/s/Mpc]. */
double lss_hubble_a(const CosmologicalParameters *cp, double a);

/* =========================================================================
 * L2: Linear Growth Factor D(a)
 * =========================================================================
 *
 * D(a) satisfies (Heath 1977; Carroll+ 1992):
 *
 *   D(a) = (5Ω_m/2) E(a) ∫₀ᵃ da' / [a'³ E³(a')]
 *
 * normalized so D(1) = 1.
 *
 * Growth rate: f(a) = d ln D / d ln a
 * Approximation: f(a) ≈ Ω_m(a)^γ  with γ ≈ 0.55 for ΛCDM (Linder 2005).
 */

/** Linear growth factor D(a) normalized to D(1)=1, via numerical integral. */
double lss_growth_factor_D(const CosmologicalParameters *cp, double a);

/** Growth rate f(a) = d ln D / d ln a  using Ω_m(a)^γ approximation. */
double lss_growth_rate_f(const CosmologicalParameters *cp, double a);

/** Growth rate via finite-difference of numerical D(a). */
double lss_growth_rate_f_exact(const CosmologicalParameters *cp, double a);

/* =========================================================================
 * L3: Primordial (Inflationary) Power Spectrum
 * =========================================================================
 *
 * P_prim(k) = A_s (k / k_piv)^{n_s - 1}
 *
 * Dimensionless: Δ²_R(k) = k³ P(k) / (2π²)
 */

/** Primordial dimensionless power: Δ²_R(k) = A_s (k / k_piv)^{n_s - 1}. */
double lss_primordial_spectrum(const CosmologicalParameters *cp,
                               double k, double k_piv);

/** Estimate A_s from σ_8 (simplified, full normalization needs integration). */
double lss_primordial_amplitude_estimate(const CosmologicalParameters *cp);

/* =========================================================================
 * L3: Transfer Functions
 * =========================================================================
 *
 * T(k) encodes how primordial fluctuations are modified before recombination.
 *
 * BBKS (Bardeen+ 1986): T(q) with q = k/Γ, Γ = Ω_m h exp(-Ω_b - √(2h)Ω_b/Ω_m).
 *   T_BBKS(q) = ln(1+2.34q)/(2.34q) × [1+3.89q+(16.1q)²+(5.46q)³+(6.71q)⁴]^{-1/4}
 *
 * EH98 (Eisenstein & Hu 1998): includes BAO wiggles, accurate to ~1%.
 */

/** BBKS transfer function for CDM. */
double lss_transfer_BBKS(const CosmologicalParameters *cp, double k);

/** Eisenstein & Hu (1998) transfer function with BAO features. */
double lss_transfer_EH98(const CosmologicalParameters *cp, double k);

/** Shape parameter Γ for transfer functions (Sugiyama 1995). */
double lss_shape_parameter(const CosmologicalParameters *cp);

/** Equality wavenumber k_eq [h Mpc⁻¹] at matter-radiation equality. */
double lss_keq(const CosmologicalParameters *cp);

/* =========================================================================
 * L4: Matter Power Spectrum P(k)
 * =========================================================================
 *
 * P(k,z) = A_s (k/k_piv)^{n_s-1} T²(k) [D(z)/D(0)]²
 * Δ²(k) = k³ P(k) / (2π²)
 */

/** Linear matter power spectrum P(k) [Mpc³ h⁻³] at redshift z. */
double lss_power_spectrum(const CosmologicalParameters *cp,
                          double k, double z, double A_s);

/** Dimensionless power spectrum Δ²(k) = k³ P(k) / (2π²). */
double lss_delta2k(const CosmologicalParameters *cp,
                   double k, double z, double A_s);

/** Compute A_s by requiring σ(R=8) = σ_8 via root-find. */
double lss_normalize_as(const CosmologicalParameters *cp);

/* =========================================================================
 * L1: Power Spectrum Result Structure
 * Bundles the complete power spectrum evaluation at a given (k,z).
 * ========================================================================= */

typedef struct {
    double k;
    double z;
    double P_primordial;
    double T_k;
    double P_matter;
    double Delta2;
    double D_growth;
} PowerSpectrumResult;

PowerSpectrumResult lss_power_spectrum_full(const CosmologicalParameters *cp,
                                             double k, double z, double A_s);

#endif /* LSS_CORE_H */
