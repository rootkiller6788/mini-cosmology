/**
 * @file inflation_potentials.h
 * @brief Inflaton potential models (L1 Definitions + L6 Canonical Systems)
 *
 * Implements the canonical single-field slow-roll potentials studied
 * in inflationary cosmology.
 *
 * Each potential provides V(φ), V'(φ), V''(φ) functions, and optionally
 * V'''(φ) and V''''(φ) for higher-order slow-roll parameters.
 *
 * References:
 *   - Martin, Ringeval & Vennin, "Encyclopaedia Inflationaris" (2014)
 *   - Planck 2018 Inflation constraints (A&A 641, A10, 2020)
 *   - Liddle & Lyth (2000)
 */

#ifndef INFLATION_POTENTIALS_H
#define INFLATION_POTENTIALS_H

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L1: Potential Handle Type
 * ============================================================================ */

/**
 * @brief Enumeration of supported inflaton potential models.
 *
 * Each variant corresponds to a canonical inflation model studied in the
 * literature (L6 Canonical Systems).
 */
typedef enum {
    POT_QUADRATIC = 0,      /**< V = ½m²φ² (chaotic inflation, Linde 1983) */
    POT_QUARTIC,             /**< V = λφ⁴/4 */
    POT_STAROBINSKY,         /**< V = Λ⁴(1 - e^{-√(2/3)φ/M_pl})² (R² inflation) */
    POT_HILLTOP,             /**< V = Λ⁴(1 - φᵖ/μᵖ) (Hilltop/small-field) */
    POT_NATURAL,             /**< V = Λ⁴(1 + cos(φ/f)) (Natural inflation, Freese+ 1990) */
    POT_ALPHA_ATTRACTOR,     /**< V = Λ⁴ tanh²(φ/√(6α)M_pl) (α-attractor T-model) */
    POT_DBI,                 /**< Dirac-Born-Infeld inflation */
    POT_MONODROMY,           /**< V = μ³ φ + Λ⁴ cos(φ/f) (axion monodromy) */
    POT_KKLTI,               /**< Kähler moduli inflation type-I */
    POT_GAUSS_BONNET,        /**< Coupled to Gauss-Bonnet term */
    POT_BRANE_INFLATION,     /**< D3-D7 brane inflation */
    POT_HIGGS_INFLATION,     /**< Higgs non-minimally coupled to gravity */
    POT_WARM_INFLATION,      /**< Dissipative warm inflation effective potential */
    POT_CUSTOM               /**< User-provided potential callback */
} PotentialType;

/**
 * @brief Potential function family: V(φ), V'(φ), V''(φ) triple.
 *
 * Each member function computes the corresponding derivative at field value phi
 * in reduced Planck units (M_pl = 1). For physical units, the caller scales
 * phi by 1/M_pl before calling.
 */
typedef struct {
    PotentialType type;                 /**< Model identifier */
    double        params[6];            /**< Model parameters (m, λ, Λ, f, α, etc.) */
    double      (*V)(double phi, const double p[6]);       /**< V(φ) */
    double      (*dV)(double phi, const double p[6]);      /**< V'(φ) */
    double      (*d2V)(double phi, const double p[6]);     /**< V''(φ) */
    double      (*d3V)(double phi, const double p[6]);     /**< V'''(φ) (optional) */
    const char  *name;                  /**< Human-readable name */
    const char  *reference;            /**< Literature reference */
} InflatonPotential;

/* ============================================================================
 * L6: Quadratic Potential V = ½ m² φ²
 *
 * Reference: Linde, Phys. Lett. B 129, 177 (1983)
 * ============================================================================ */

double V_quadratic(double phi, const double p[6]);
double dV_quadratic(double phi, const double p[6]);
double d2V_quadratic(double phi, const double p[6]);
double d3V_quadratic(double phi, const double p[6]);
double d4V_quadratic(double phi, const double p[6]);

/* ============================================================================
 * L6: Quartic Potential V = λ φ⁴ / 4
 *
 * Reference: Linde, Phys. Lett. B 129, 177 (1983)
 * ============================================================================ */

double V_quartic(double phi, const double p[6]);
double dV_quartic(double phi, const double p[6]);
double d2V_quartic(double phi, const double p[6]);
double d3V_quartic(double phi, const double p[6]);
double d4V_quartic(double phi, const double p[6]);

/* ============================================================================
 * L6: Starobinsky R² Potential
 *
 * V = Λ⁴ (1 - e^{-√(2/3) φ/M_pl})²
 *
 * Reference: Starobinsky, Phys. Lett. B 91, 99 (1980)
 * This is the best-fitting model to Planck 2018 data.
 * ============================================================================ */

double V_starobinsky(double phi, const double p[6]);
double dV_starobinsky(double phi, const double p[6]);
double d2V_starobinsky(double phi, const double p[6]);
double d3V_starobinsky(double phi, const double p[6]);
double d4V_starobinsky(double phi, const double p[6]);

/* ============================================================================
 * L6: Hilltop (Small-Field) Potential
 *
 * V = Λ⁴ (1 - (φ/μ)^p)  for φ ≪ μ
 *
 * Reference: Boubekeur & Lyth, JCAP 0507, 010 (2005)
 * ============================================================================ */

double V_hilltop(double phi, const double p[6]);
double dV_hilltop(double phi, const double p[6]);
double d2V_hilltop(double phi, const double p[6]);
double d3V_hilltop(double phi, const double p[6]);

/* ============================================================================
 * L6: Natural Inflation Potential
 *
 * V = Λ⁴ (1 + cos(φ/f))
 *
 * Reference: Freese, Frieman & Olinto, PRL 65, 3233 (1990)
 * ============================================================================ */

double V_natural(double phi, const double p[6]);
double dV_natural(double phi, const double p[6]);
double d2V_natural(double phi, const double p[6]);
double d3V_natural(double phi, const double p[6]);

/* ============================================================================
 * L6: α-Attractor T-Model
 *
 * V = Λ⁴ tanh²(φ / √(6α) M_pl)
 *
 * Reference: Kallosh & Linde, JCAP 1307, 002 (2013)
 * Predicts n_s ≈ 1 - 2/N, r ≈ 12α/N² — universal attractor behavior.
 * ============================================================================ */

double V_alpha_attractor_T(double phi, const double p[6]);
double dV_alpha_attractor_T(double phi, const double p[6]);
double d2V_alpha_attractor_T(double phi, const double p[6]);
double d3V_alpha_attractor_T(double phi, const double p[6]);

/* ============================================================================
 * L8: DBI Inflation
 *
 * V(φ) with Lorentz factor γ = 1/√(1 - f(φ) φ̇²)
 * Sound speed c_s = 1/γ, giving non-Gaussianity f_NL ∝ 1/c_s².
 *
 * Reference: Silverstein & Tong, PRD 70, 103505 (2004)
 * ============================================================================ */

double V_dbi(double phi, const double p[6]);
double dV_dbi(double phi, const double p[6]);
double d2V_dbi(double phi, const double p[6]);

/* ============================================================================
 * L8: Axion Monodromy
 *
 * V = μ³ φ + Λ⁴ cos(φ/f)
 *
 * Combines a linear term with oscillatory modulation.
 * Reference: McAllister, Silverstein & Westphal, PRD 82, 046003 (2010)
 * ============================================================================ */

double V_monodromy(double phi, const double p[6]);
double dV_monodromy(double phi, const double p[6]);
double d2V_monodromy(double phi, const double p[6]);
double d3V_monodromy(double phi, const double p[6]);

/* ============================================================================
 * L6: Higgs Inflation
 *
 * V(φ) = λ/4 (h(φ)² - v²)² / Ω(φ)⁴
 *
 * with non-minimal coupling ξ h² R to gravity, and transformation
 * to Einstein frame.
 *
 * Reference: Bezrukov & Shaposhnikov, PLB 659, 703 (2008)
 * ============================================================================ */

double V_higgs_inflation(double phi, const double p[6]);
double dV_higgs_inflation(double phi, const double p[6]);
double d2V_higgs_inflation(double phi, const double p[6]);

/* ============================================================================
 * L9: Gauss-Bonnet Coupled Inflation
 *
 * V(φ) with a coupling ξ(φ) to the Gauss-Bonnet term R²_GB.
 * Reference: Guo & Schwarz, PRD 81, 123520 (2010)
 * ============================================================================ */

double V_gauss_bonnet(double phi, const double p[6]);
double dV_gauss_bonnet(double phi, const double p[6]);
double d2V_gauss_bonnet(double phi, const double p[6]);

/* ============================================================================
 * Factory / Utility Functions
 * ============================================================================ */

/**
 * @brief Create an InflatonPotential struct for a given model type.
 *
 * @param type      Potential model enum
 * @param params    Array of up to 6 parameters (meaning varies by model)
 * @param pot       [out] Initialized potential struct
 *
 * Usage:
 *   double p[6] = {1e-6, 0, 0, 0, 0, 0};  // m = 1e-6 M_pl for quadratic
 *   InflatonPotential pot;
 *   inflaton_potential_create(POT_QUADRATIC, p, &pot);
 */
void inflaton_potential_create(PotentialType type, const double params[6],
                               InflatonPotential *pot);

/**
 * @brief Compute V(φ), V'(φ), V''(φ) in one call.
 *
 * @param pot    Potential descriptor
 * @param phi    Field value
 * @param V      [out] Potential value
 * @param dV     [out] First derivative
 * @param d2V    [out] Second derivative
 */
void inflaton_potential_eval_all(const InflatonPotential *pot, double phi,
                                 double *V, double *dV, double *d2V);

/**
 * @brief Compute slow-roll ε and η at field φ for a given potential.
 *
 * @param pot       Potential descriptor
 * @param phi       Field value
 * @param M_pl      Reduced Planck mass
 * @param epsilon   [out] ε_V(φ)
 * @param eta       [out] η_V(φ)
 */
void inflaton_potential_slowroll(const InflatonPotential *pot, double phi,
                                 double M_pl, double *epsilon, double *eta);

/**
 * @brief Compute slow-roll ε, η, ξ² at φ.
 */
void inflaton_potential_slowroll_full(const InflatonPotential *pot, double phi,
                                      double M_pl,
                                      double *eps, double *eta, double *xi2);

#ifdef __cplusplus
}
#endif

#endif /* INFLATION_POTENTIALS_H */
