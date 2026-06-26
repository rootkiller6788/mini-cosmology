/**
 * @file inflation_potentials.c
 * @brief Inflaton potential models — V(φ), V'(φ), V''(φ) implementations.
 *
 * Implements the complete set of canonical single-field inflation potentials
 * studied in the theoretical and observational literature.
 *
 * Each potential is a self-contained physics module encoding:
 *   - The functional form and its motivation
 *   - First derivative (for slow-roll and dynamics)
 *   - Second derivative (for η and stability)
 *   - Higher derivatives as needed for ξ², ω³
 *
 * Knowledge coverage: L1 (Definitions), L6 (Canonical Systems),
 * L8 (Advanced: DBI, monodromy, GB), L9 (Research: Gauss-Bonnet coupling)
 */

#include "inflation_potentials.h"
#include "inflation.h"
#include <math.h>
#include <string.h>
#include <stdio.h>

/* ============================================================================
 * L6: Quadratic Potential (Chaotic Inflation)
 *
 * V(φ) = ½ m² φ²
 *
 * Simplest inflationary model. Predicts (n_s, r) = (1 - 2/N, 8/N) at
 * leading order. Ruled out by Planck+BICEP due to high r.
 *
 * params: p[0] = m (inflaton mass in M_pl), rest unused.
 *
 * Reference: Linde, Phys. Lett. B 129, 177 (1983)
 * ============================================================================ */

double V_quadratic(double phi, const double p[6])
{
    double m = p[0];
    return 0.5 * m * m * phi * phi;
}

double dV_quadratic(double phi, const double p[6])
{
    double m = p[0];
    return m * m * phi;
}

double d2V_quadratic(double phi, const double p[6])
{
    double m = p[0];
    (void)phi;
    return m * m;
}

double d3V_quadratic(double phi, const double p[6])
{
    (void)phi; (void)p;
    return 0.0; /* V''' = 0 for φ² */
}

double d4V_quadratic(double phi, const double p[6])
{
    (void)phi; (void)p;
    return 0.0; /* V'''' = 0 for φ² */
}

/* ============================================================================
 * L6: Quartic Potential
 *
 * V(φ) = λ φ⁴ / 4
 *
 * params: p[0] = λ (dimensionless self-coupling)
 *
 * Predicts (n_s, r) = (1 - 3/N, 16/N). Ruled out even more strongly than m²φ².
 *
 * Reference: Linde, Phys. Lett. B 129, 177 (1983)
 * ============================================================================ */

double V_quartic(double phi, const double p[6])
{
    double lam = p[0];
    return 0.25 * lam * phi * phi * phi * phi;
}

double dV_quartic(double phi, const double p[6])
{
    double lam = p[0];
    return lam * phi * phi * phi;
}

double d2V_quartic(double phi, const double p[6])
{
    double lam = p[0];
    return 3.0 * lam * phi * phi;
}

double d3V_quartic(double phi, const double p[6])
{
    double lam = p[0];
    return 6.0 * lam * phi;
}

double d4V_quartic(double phi, const double p[6])
{
    double lam = p[0];
    (void)phi;
    return 6.0 * lam;
}

/* ============================================================================
 * L6: Starobinsky R² Inflation
 *
 * V(φ) = Λ⁴ (1 - e^{-√(2/3) φ/M_pl})²
 *
 * In the Einstein frame of R + αR² gravity, φ is the canonically normalized
 * scalar (scalaron). This is the best-fitting model to Planck 2018 data.
 *
 * Predicts: n_s ≈ 1 - 2/N, r ≈ 12/N² (universal attractor with α=1)
 *
 * params: p[0] = Λ (inflation scale in M_pl), p[1] = M_pl_scale (use 1.0
 *         for Planck units, M_pl for GeV), rest unused.
 *
 * Reference: Starobinsky, Phys. Lett. B 91, 99 (1980)
 * ============================================================================ */

static double starobinsky_exp_arg(double phi, double M_pl_scale)
{
    return -sqrt(2.0 / 3.0) * phi / M_pl_scale;
}

double V_starobinsky(double phi, const double p[6])
{
    double Lambda = p[0];
    double M_scale = (p[1] > 0.0) ? p[1] : 1.0;
    double exp_term = exp(starobinsky_exp_arg(phi, M_scale));
    double one_minus_exp = 1.0 - exp_term;
    return Lambda * Lambda * Lambda * Lambda * one_minus_exp * one_minus_exp;
}

double dV_starobinsky(double phi, const double p[6])
{
    double Lambda = p[0];
    double M_scale = (p[1] > 0.0) ? p[1] : 1.0;
    double coeff = -sqrt(2.0 / 3.0) / M_scale;
    double exp_term = exp(starobinsky_exp_arg(phi, M_scale));
    double Lambda4 = Lambda * Lambda * Lambda * Lambda;
    /* d/dφ [Λ⁴(1 - e^{aφ})²] = 2Λ⁴(1 - e^{aφ}) * (-a e^{aφ})
     *                         = -2a Λ⁴ e^{aφ} (1 - e^{aφ}) */
    return -2.0 * coeff * Lambda4 * exp_term * (1.0 - exp_term);
}

double d2V_starobinsky(double phi, const double p[6])
{
    double Lambda = p[0];
    double M_scale = (p[1] > 0.0) ? p[1] : 1.0;
    double a = -sqrt(2.0 / 3.0) / M_scale;
    double exp_term = exp(starobinsky_exp_arg(phi, M_scale));
    double Lambda4 = Lambda * Lambda * Lambda * Lambda;
    /* d²/dφ² = 2a² Λ⁴ e^{aφ} (2e^{aφ} - 1) */
    double e_a = exp_term;
    return 2.0 * a * a * Lambda4 * e_a * (2.0 * e_a - 1.0);
}

double d3V_starobinsky(double phi, const double p[6])
{
    double Lambda = p[0];
    double M_scale = (p[1] > 0.0) ? p[1] : 1.0;
    double a = -sqrt(2.0 / 3.0) / M_scale;
    double exp_term = exp(starobinsky_exp_arg(phi, M_scale));
    double Lambda4 = Lambda * Lambda * Lambda * Lambda;
    double e_a = exp_term;
    return 2.0 * a * a * a * Lambda4 * e_a * (4.0 * e_a - 1.0);
}

double d4V_starobinsky(double phi, const double p[6])
{
    double Lambda = p[0];
    double M_scale = (p[1] > 0.0) ? p[1] : 1.0;
    double a = -sqrt(2.0 / 3.0) / M_scale;
    double exp_term = exp(starobinsky_exp_arg(phi, M_scale));
    double Lambda4 = Lambda * Lambda * Lambda * Lambda;
    double e_a = exp_term;
    return 2.0 * a * a * a * a * Lambda4 * e_a * (8.0 * e_a - 1.0);
}

/* ============================================================================
 * L6: Hilltop (Small-Field) Inflation
 *
 * V(φ) = Λ⁴ [1 - (φ/μ)^p]  (valid for φ ≪ μ)
 *
 * Inflation occurs near φ ≈ 0 where the potential is flat.
 * Predicts n_s < 1 naturally, with r suppressed (small-field models).
 *
 * params: p[0] = Λ, p[1] = μ, p[2] = p (power, typically p ≥ 2)
 *
 * Reference: Boubekeur & Lyth, JCAP 0507, 010 (2005)
 * ============================================================================ */

double V_hilltop(double phi, const double p[6])
{
    double Lambda = p[0];
    double mu     = (fabs(p[1]) > 1e-300) ? p[1] : 10.0;
    double power  = (p[2] > 1.0) ? p[2] : 2.0;
    double Lambda4 = Lambda * Lambda * Lambda * Lambda;
    double ratio = phi / mu;
    return Lambda4 * (1.0 - pow(fabs(ratio), power));
}

double dV_hilltop(double phi, const double p[6])
{
    double Lambda = p[0];
    double mu     = (fabs(p[1]) > 1e-300) ? p[1] : 10.0;
    double power  = (p[2] > 1.0) ? p[2] : 2.0;
    double Lambda4 = Lambda * Lambda * Lambda * Lambda;
    double ratio = phi / mu;
    double sign  = (phi >= 0.0) ? 1.0 : -1.0;
    return -Lambda4 * power * pow(fabs(ratio), power - 1.0) * sign / mu;
}

double d2V_hilltop(double phi, const double p[6])
{
    double Lambda = p[0];
    double mu     = (fabs(p[1]) > 1e-300) ? p[1] : 10.0;
    double power  = (p[2] > 1.0) ? p[2] : 2.0;
    double Lambda4 = Lambda * Lambda * Lambda * Lambda;
    double ratio = fabs(phi) / mu;
    return -Lambda4 * power * (power - 1.0) * pow(ratio, power - 2.0) / (mu * mu);
}

double d3V_hilltop(double phi, const double p[6])
{
    double Lambda = p[0];
    double mu     = (fabs(p[1]) > 1e-300) ? p[1] : 10.0;
    double power  = (p[2] > 1.0) ? p[2] : 2.0;
    double Lambda4 = Lambda * Lambda * Lambda * Lambda;
    double ratio = fabs(phi) / mu;
    double sign  = (phi >= 0.0) ? 1.0 : -1.0;
    return -Lambda4 * power * (power - 1.0) * (power - 2.0)
           * pow(ratio, power - 3.0) * sign / (mu * mu * mu);
}

/* ============================================================================
 * L6: Natural Inflation
 *
 * V(φ) = Λ⁴ [1 + cos(φ/f)]
 *
 * Motivated by axion-like particles with a shift symmetry φ → φ + 2πf
 * broken by instanton effects. Naturally produces a flat potential
 * when f ≫ M_pl, but this requires f > M_pl which is in tension with
 * quantum gravity constraints (Weak Gravity Conjecture).
 *
 * params: p[0] = Λ, p[1] = f (axion decay constant)
 *
 * Reference: Freese, Frieman & Olinto, PRL 65, 3233 (1990)
 * ============================================================================ */

double V_natural(double phi, const double p[6])
{
    double Lambda = p[0];
    double f      = (fabs(p[1]) > 1e-300) ? p[1] : 10.0;
    double Lambda4 = Lambda * Lambda * Lambda * Lambda;
    return Lambda4 * (1.0 + cos(phi / f));
}

double dV_natural(double phi, const double p[6])
{
    double Lambda = p[0];
    double f      = (fabs(p[1]) > 1e-300) ? p[1] : 10.0;
    double Lambda4 = Lambda * Lambda * Lambda * Lambda;
    return -Lambda4 * sin(phi / f) / f;
}

double d2V_natural(double phi, const double p[6])
{
    double Lambda = p[0];
    double f      = (fabs(p[1]) > 1e-300) ? p[1] : 10.0;
    double Lambda4 = Lambda * Lambda * Lambda * Lambda;
    return -Lambda4 * cos(phi / f) / (f * f);
}

double d3V_natural(double phi, const double p[6])
{
    double Lambda = p[0];
    double f      = (fabs(p[1]) > 1e-300) ? p[1] : 10.0;
    double Lambda4 = Lambda * Lambda * Lambda * Lambda;
    return Lambda4 * sin(phi / f) / (f * f * f);
}

/* ============================================================================
 * L6: α-Attractor T-Model
 *
 * V(φ) = Λ⁴ tanh²(φ / √(6α) M_pl)
 *
 * Universal prediction: n_s = 1 - 2/N, r = 12α/N².
 * For α = 1, this matches Starobinsky. For α → 0, r → 0 (arbitrarily small).
 *
 * params: p[0] = Λ, p[1] = α (positive), p[2] = M_pl (use 1.0 in Planck units)
 *
 * Reference: Kallosh & Linde, JCAP 1307, 002 (2013)
 * ============================================================================ */

double V_alpha_attractor_T(double phi, const double p[6])
{
    double Lambda  = p[0];
    double alpha   = (p[1] > 0.0) ? p[1] : 1.0;
    double M_scale = (p[2] > 0.0) ? p[2] : 1.0;
    double Lambda4 = Lambda * Lambda * Lambda * Lambda;
    double arg = phi / (sqrt(6.0 * alpha) * M_scale);
    double th = tanh(arg);
    return Lambda4 * th * th;
}

double dV_alpha_attractor_T(double phi, const double p[6])
{
    double Lambda  = p[0];
    double alpha   = (p[1] > 0.0) ? p[1] : 1.0;
    double M_scale = (p[2] > 0.0) ? p[2] : 1.0;
    double Lambda4 = Lambda * Lambda * Lambda * Lambda;
    double denom = sqrt(6.0 * alpha) * M_scale;
    double arg = phi / denom;
    double th = tanh(arg);
    double sech2 = 1.0 - th * th; /* sech² = 1 - tanh² */
    return 2.0 * Lambda4 * th * sech2 / denom;
}

double d2V_alpha_attractor_T(double phi, const double p[6])
{
    double Lambda  = p[0];
    double alpha   = (p[1] > 0.0) ? p[1] : 1.0;
    double M_scale = (p[2] > 0.0) ? p[2] : 1.0;
    double Lambda4 = Lambda * Lambda * Lambda * Lambda;
    double denom = sqrt(6.0 * alpha) * M_scale;
    double arg = phi / denom;
    double th = tanh(arg);
    double th2 = th * th;
    /* d²/dφ² tanh²(x) = 2 sech²(x) [sech²(x) - 2 tanh²(x)] / denom² */
    double sech2 = 1.0 - th2;
    return 2.0 * Lambda4 * sech2 * (sech2 - 2.0 * th2) / (denom * denom);
}

double d3V_alpha_attractor_T(double phi, const double p[6])
{
    double Lambda  = p[0];
    double alpha   = (p[1] > 0.0) ? p[1] : 1.0;
    double M_scale = (p[2] > 0.0) ? p[2] : 1.0;
    double Lambda4 = Lambda * Lambda * Lambda * Lambda;
    double denom = sqrt(6.0 * alpha) * M_scale;
    double arg = phi / denom;
    double th = tanh(arg);
    double th2 = th * th;
    double sech2 = 1.0 - th2;
    return 4.0 * Lambda4 * th * sech2 * (1.0 - 3.0 * sech2)
           / (denom * denom * denom);
}

/* ============================================================================
 * L8: DBI Inflation
 *
 * V(φ) = Λ⁴ / (1 + (φ/μ)⁴) + V_0  (phenomenological parameterization)
 *
 * In DBI inflation, the inflaton is a D-brane position modulus with a
 * speed limit c_s < 1. This produces large equilateral non-Gaussianity.
 *
 * params: p[0] = Λ, p[1] = μ, p[2] = V_0 (optional offset)
 *
 * Reference: Silverstein & Tong, PRD 70, 103505 (2004)
 * ============================================================================ */

double V_dbi(double phi, const double p[6])
{
    double Lambda = p[0];
    double mu     = (fabs(p[1]) > 1e-300) ? p[1] : 1.0;
    double V0     = p[2];
    double Lambda4 = Lambda * Lambda * Lambda * Lambda;
    double ratio = phi / mu;
    return Lambda4 / (1.0 + ratio * ratio * ratio * ratio) + V0;
}

double dV_dbi(double phi, const double p[6])
{
    double Lambda = p[0];
    double mu     = (fabs(p[1]) > 1e-300) ? p[1] : 1.0;
    double Lambda4 = Lambda * Lambda * Lambda * Lambda;
    double ratio = phi / mu;
    double denom = 1.0 + ratio * ratio * ratio * ratio;
    return -4.0 * Lambda4 * ratio * ratio * ratio / (mu * denom * denom);
}

double d2V_dbi(double phi, const double p[6])
{
    double Lambda = p[0];
    double mu     = (fabs(p[1]) > 1e-300) ? p[1] : 1.0;
    double Lambda4 = Lambda * Lambda * Lambda * Lambda;
    double ratio = phi / mu;
    double r2 = ratio * ratio;
    double r4 = r2 * r2;
    double denom = 1.0 + r4;
    double term1 = -12.0 * r2 / (mu * mu);
    double term2 = 8.0 * r4 * r4 / (mu * mu * denom);
    return Lambda4 * (term1 * denom - term2) / (denom * denom * denom);
}

/* ============================================================================
 * L8: Axion Monodromy Inflation
 *
 * V(φ) = μ³ φ + Λ⁴ cos(φ/f)
 *
 * The linear term drives inflation while the cosine introduces
 * oscillatory features in the power spectrum — a potential signature
 * detectable in CMB data.
 *
 * params: p[0] = μ (mass scale, M_pl), p[1] = Λ (modulation amp),
 *         p[2] = f (modulation period)
 *
 * Reference: McAllister, Silverstein & Westphal, PRD 82, 046003 (2010)
 * ============================================================================ */

double V_monodromy(double phi, const double p[6])
{
    double mu = p[0];
    double Lambda = p[1];
    double f      = (fabs(p[2]) > 1e-300) ? p[2] : 10.0;
    double Lambda4 = Lambda * Lambda * Lambda * Lambda;
    return mu * mu * mu * phi + Lambda4 * cos(phi / f);
}

double dV_monodromy(double phi, const double p[6])
{
    double mu = p[0];
    double Lambda = p[1];
    double f      = (fabs(p[2]) > 1e-300) ? p[2] : 10.0;
    double Lambda4 = Lambda * Lambda * Lambda * Lambda;
    return mu * mu * mu - Lambda4 * sin(phi / f) / f;
}

double d2V_monodromy(double phi, const double p[6])
{
    double Lambda = p[1];
    double f      = (fabs(p[2]) > 1e-300) ? p[2] : 10.0;
    double Lambda4 = Lambda * Lambda * Lambda * Lambda;
    return -Lambda4 * cos(phi / f) / (f * f);
}

double d3V_monodromy(double phi, const double p[6])
{
    double Lambda = p[1];
    double f      = (fabs(p[2]) > 1e-300) ? p[2] : 10.0;
    double Lambda4 = Lambda * Lambda * Lambda * Lambda;
    return Lambda4 * sin(phi / f) / (f * f * f);
}

/* ============================================================================
 * L6: Higgs Inflation
 *
 * V(φ) ≈ λ/4 φ⁴ / (1 + ξ φ²/M_pl²)²  (Einstein frame, large field)
 *
 * The Standard Model Higgs with non-minimal coupling ξ ∼ 10⁴ to Ricci scalar
 * can drive inflation. The CMB normalization fixes ξ ≈ 47000 √λ.
 *
 * params: p[0] = λ (Higgs quartic coupling), p[1] = ξ (non-minimal coupling)
 *
 * Reference: Bezrukov & Shaposhnikov, PLB 659, 703 (2008)
 * ============================================================================ */

double V_higgs_inflation(double phi, const double p[6])
{
    double lam = p[0];
    double xi  = (p[1] > 0.0) ? p[1] : 10000.0;
    /* In Einstein frame at large field: V ≈ λ M_pl⁴ / (4 ξ²) * (1 + e^{-2φ/√6})^{-2} */
    /* For simplicity, provide the full expression assuming canonical φ: */
    double denom = 1.0 + xi * phi * phi;
    return 0.25 * lam * phi * phi * phi * phi / (denom * denom);
}

double dV_higgs_inflation(double phi, const double p[6])
{
    double lam = p[0];
    double xi  = (p[1] > 0.0) ? p[1] : 10000.0;
    double phi2 = phi * phi;
    double denom = 1.0 + xi * phi2;
    double num = lam * phi * phi2 * (1.0 - xi * phi2);
    return num / (denom * denom * denom);
}

double d2V_higgs_inflation(double phi, const double p[6])
{
    double lam = p[0];
    double xi  = (p[1] > 0.0) ? p[1] : 10000.0;
    double phi2 = phi * phi;
    double denom = 1.0 + xi * phi2;
    /* Second derivative involves careful algebra */
    double term1 = 3.0 * lam * phi2 * (1.0 - xi * phi2);
    double term2 = 2.0 * lam * xi * phi2 * phi2 * (xi * phi2 - 3.0);
    return (term1 / denom - term2 / (denom * denom))
           / (denom * denom * denom);
}

/* ============================================================================
 * L9: Gauss-Bonnet Coupled Inflation
 *
 * V(φ) = V_0 exp(-λφ) with Gauss-Bonnet coupling ξ(φ) = ξ_0 exp(λφ)
 *
 * The Gauss-Bonnet term G = R² - 4R_μνR^{μν} + R_{μνρσ}R^{μνρσ}
 * modifies the gravitational wave spectrum and can support inflation
 * with steep potentials.
 *
 * params: p[0] = V_0, p[1] = λ, p[2] = ξ_0
 *
 * Reference: Guo & Schwarz, PRD 81, 123520 (2010)
 * ============================================================================ */

double V_gauss_bonnet(double phi, const double p[6])
{
    double V0 = p[0];
    double lambda = p[1];
    return V0 * exp(-lambda * phi);
}

double dV_gauss_bonnet(double phi, const double p[6])
{
    double V0 = p[0];
    double lambda = p[1];
    return -lambda * V0 * exp(-lambda * phi);
}

double d2V_gauss_bonnet(double phi, const double p[6])
{
    double V0 = p[0];
    double lambda = p[1];
    return lambda * lambda * V0 * exp(-lambda * phi);
}

/* ============================================================================
 * Factory Functions — L5 (Dispatcher Pattern)
 * ============================================================================ */

void inflaton_potential_create(PotentialType type, const double params[6],
                               InflatonPotential *pot)
{
    if (!pot) return;
    memset(pot, 0, sizeof(InflatonPotential));
    pot->type = type;

    /* Copy parameters */
    for (int i = 0; i < 6; i++) pot->params[i] = params[i];

    switch (type) {
    case POT_QUADRATIC:
        pot->V   = V_quadratic;
        pot->dV  = dV_quadratic;
        pot->d2V = d2V_quadratic;
        pot->d3V = d3V_quadratic;
        pot->name = "Quadratic (m²φ²/2)";
        pot->reference = "Linde, PLB 129, 177 (1983)";
        break;
    case POT_QUARTIC:
        pot->V   = V_quartic;
        pot->dV  = dV_quartic;
        pot->d2V = d2V_quartic;
        pot->d3V = d3V_quartic;
        pot->name = "Quartic (λφ⁴/4)";
        pot->reference = "Linde, PLB 129, 177 (1983)";
        break;
    case POT_STAROBINSKY:
        pot->V   = V_starobinsky;
        pot->dV  = dV_starobinsky;
        pot->d2V = d2V_starobinsky;
        pot->d3V = d3V_starobinsky;
        pot->name = "Starobinsky R²";
        pot->reference = "Starobinsky, PLB 91, 99 (1980)";
        break;
    case POT_HILLTOP:
        pot->V   = V_hilltop;
        pot->dV  = dV_hilltop;
        pot->d2V = d2V_hilltop;
        pot->d3V = d3V_hilltop;
        pot->name = "Hilltop";
        pot->reference = "Boubekeur & Lyth, JCAP 0507, 010 (2005)";
        break;
    case POT_NATURAL:
        pot->V   = V_natural;
        pot->dV  = dV_natural;
        pot->d2V = d2V_natural;
        pot->d3V = d3V_natural;
        pot->name = "Natural Inflation";
        pot->reference = "Freese, Frieman & Olinto, PRL 65, 3233 (1990)";
        break;
    case POT_ALPHA_ATTRACTOR:
        pot->V   = V_alpha_attractor_T;
        pot->dV  = dV_alpha_attractor_T;
        pot->d2V = d2V_alpha_attractor_T;
        pot->d3V = d3V_alpha_attractor_T;
        pot->name = "α-Attractor T-Model";
        pot->reference = "Kallosh & Linde, JCAP 1307, 002 (2013)";
        break;
    case POT_DBI:
        pot->V   = V_dbi;
        pot->dV  = dV_dbi;
        pot->d2V = d2V_dbi;
        pot->d3V = NULL;
        pot->name = "DBI Inflation";
        pot->reference = "Silverstein & Tong, PRD 70, 103505 (2004)";
        break;
    case POT_MONODROMY:
        pot->V   = V_monodromy;
        pot->dV  = dV_monodromy;
        pot->d2V = d2V_monodromy;
        pot->d3V = d3V_monodromy;
        pot->name = "Axion Monodromy";
        pot->reference = "McAllister et al., PRD 82, 046003 (2010)";
        break;
    case POT_HIGGS_INFLATION:
        pot->V   = V_higgs_inflation;
        pot->dV  = dV_higgs_inflation;
        pot->d2V = d2V_higgs_inflation;
        pot->d3V = NULL;
        pot->name = "Higgs Inflation";
        pot->reference = "Bezrukov & Shaposhnikov, PLB 659, 703 (2008)";
        break;
    case POT_GAUSS_BONNET:
        pot->V   = V_gauss_bonnet;
        pot->dV  = dV_gauss_bonnet;
        pot->d2V = d2V_gauss_bonnet;
        pot->d3V = NULL;
        pot->name = "Gauss-Bonnet Coupled";
        pot->reference = "Guo & Schwarz, PRD 81, 123520 (2010)";
        break;
    default:
        /* Unknown type: leave as all NULLs */
        pot->name = "Unknown";
        pot->reference = "";
        break;
    }
}

void inflaton_potential_eval_all(const InflatonPotential *pot, double phi,
                                 double *V, double *dV, double *d2V)
{
    if (!pot) return;
    if (V)   *V   = pot->V   ? pot->V(phi, pot->params)   : 0.0;
    if (dV)  *dV  = pot->dV  ? pot->dV(phi, pot->params)  : 0.0;
    if (d2V) *d2V = pot->d2V ? pot->d2V(phi, pot->params) : 0.0;
}

void inflaton_potential_slowroll(const InflatonPotential *pot, double phi,
                                 double M_pl, double *epsilon, double *eta)
{
    if (!pot) return;
    double V_val, dV_val, d2V_val;
    inflaton_potential_eval_all(pot, phi, &V_val, &dV_val, &d2V_val);
    if (epsilon) *epsilon = slow_roll_epsilon(V_val, dV_val, M_pl);
    if (eta)     *eta     = slow_roll_eta(V_val, d2V_val, M_pl);
}

void inflaton_potential_slowroll_full(const InflatonPotential *pot, double phi,
                                      double M_pl,
                                      double *eps, double *eta, double *xi2)
{
    if (!pot) return;
    double V_val, dV_val, d2V_val;
    inflaton_potential_eval_all(pot, phi, &V_val, &dV_val, &d2V_val);
    if (eps) *eps = slow_roll_epsilon(V_val, dV_val, M_pl);
    if (eta) *eta = slow_roll_eta(V_val, d2V_val, M_pl);
    if (xi2 && pot->d3V) {
        double d3V_val = pot->d3V(phi, pot->params);
        *xi2 = slow_roll_xi2(V_val, dV_val, d3V_val, M_pl);
    } else if (xi2) {
        *xi2 = 0.0;
    }
}
