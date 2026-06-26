/**
 * @file inflation_perturbations.c
 * @brief Primordial perturbation spectra from inflation.
 *
 * Implements the computation of scalar and tensor power spectra,
 * spectral indices, tensor-to-scalar ratio, and non-Gaussianity
 * from slow-roll inflation.
 *
 * This is where the theory of inflation makes contact with observations:
 * the CMB temperature and polarization anisotropies are the direct
 * consequence of quantum fluctuations stretched to cosmic scales.
 *
 * Knowledge coverage: L2 (Core Concepts), L3 (Math Structures),
 * L4 (Fundamental Laws), L5 (Numerical), L8 (Non-Gaussianity)
 */

#include "inflation_perturbations.h"
#include <math.h>
#include <stdio.h>

/* ============================================================================
 * L1: Power Spectrum Initialization
 * ============================================================================ */

void power_spectrum_init_planck2018(PowerSpectrum *ps)
{
    if (!ps) return;
    /* Planck 2018 TT,TE,EE+lowE+lensing best-fit values */
    ps->A_s        = 2.100e-9;    /* 10^10 A_s = 3.044 ⇒ A_s ≈ 2.10×10⁻⁹ */
    ps->n_s        = 0.9649;
    ps->alpha_s    = -0.0045;
    ps->beta_s     = 0.0;         /* not significantly detected */
    ps->A_t        = 0.0;
    ps->n_t        = 0.0;
    ps->r          = 0.0;         /* no detection yet */
    ps->k_pivot    = 0.05;        /* Mpc⁻¹ */
    ps->has_tensors = 0;
}

/* ============================================================================
 * L2: Scalar Power Spectrum Amplitude
 *
 * The amplitude of primordial scalar perturbations is the key observable
 * that normalizes inflationary models. A_s ≈ 2.1×10⁻⁹ fixes the energy
 * scale of inflation: V_*^{1/4} ∼ 10¹⁶ GeV × (r/0.01)^{1/4}.
 * ============================================================================ */

double scalar_amplitude(double V, double epsilon, double M_pl)
{
    /* P_R = V / (24π² M_pl⁴ ε)  — evaluated at horizon crossing */
    if (epsilon < 1e-300) {
        return INFINITY; /* ε → 0 would give infinite power */
    }
    double M_pl4 = M_pl * M_pl * M_pl * M_pl;
    return V / (24.0 * M_PI * M_PI * M_pl4 * epsilon);
}

double ln_10e10_As(double V, double epsilon, double M_pl)
{
    double As = scalar_amplitude(V, epsilon, M_pl);
    if (As <= 0.0) return -INFINITY;
    return log(1.0e10 * As);
}

double scalar_power(const PowerSpectrum *ps, double k)
{
    if (!ps) return 0.0;
    if (ps->A_s <= 0.0) return 0.0;

    double x = k / ps->k_pivot;
    if (x <= 0.0) return 0.0;

    /* P_R(k) = A_s * (k/k_*)^{n_s - 1 + ½ α_s ln(k/k_*)} */
    double exponent = (ps->n_s - 1.0);
    if (fabs(ps->alpha_s) > 1e-15) {
        exponent += 0.5 * ps->alpha_s * log(x);
    }
    /* Add beta_s contribution at 3rd order */
    if (fabs(ps->beta_s) > 1e-15) {
        double lnx = log(x);
        exponent += (1.0 / 6.0) * ps->beta_s * lnx * lnx;
    }
    return ps->A_s * pow(x, exponent);
}

/* ============================================================================
 * L2: Tensor Power Spectrum
 * ============================================================================ */

double tensor_amplitude(double V, double M_pl)
{
    /* P_T = 2V / (3π² M_pl⁴) — tensor modes are independent of ε */
    double M_pl4 = M_pl * M_pl * M_pl * M_pl;
    return (2.0 * V) / (3.0 * M_PI * M_PI * M_pl4);
}

double tensor_power(const PowerSpectrum *ps, double k)
{
    if (!ps || !ps->has_tensors) return 0.0;
    if (ps->A_t <= 0.0) return 0.0;

    double x = k / ps->k_pivot;
    if (x <= 0.0) return 0.0;

    return ps->A_t * pow(x, ps->n_t);
}

/* ============================================================================
 * L2: Spectral Index — the Tilt of the Primordial Power Spectrum
 *
 * n_s = 1 is the scale-invariant (Harrison-Zel'dovich) spectrum.
 * Inflation generically predicts n_s < 1 (red tilt) because ε, η > 0
 * during slow-roll. Planck 2018: n_s = 0.9649 ± 0.0042 → >5σ deviation
 * from scale invariance. This is a triumph of inflation.
 * ============================================================================ */

double spectral_index_ns(double epsilon, double eta)
{
    /* n_s - 1 = -6ε + 2η (first-order slow-roll) */
    return 1.0 - 6.0 * epsilon + 2.0 * eta;
}

double spectral_index_ns_2nd_order(double epsilon, double eta, double xi2)
{
    /* Full second-order expression with Stewart-Lyth coefficients.
     * Uses C = -2 + ln 2 + γ ≈ -0.7296 (numerical constant from
     * the expansion of Hankel functions for the mode equation).
     */
    const double C = -0.729637;
    double eps2 = epsilon * epsilon;
    double eta2 = eta * eta;

    double correction = -(10.0/3.0 + 24.0*C) * eps2
                        + (2.0/3.0) * eta2
                        + (16.0*C + 8.0/3.0) * epsilon * eta
                        + (2.0*C + 2.0/3.0) * xi2;

    return 1.0 - 6.0 * epsilon + 2.0 * eta + correction;
}

double running_spectral_index(double epsilon, double eta, double xi2)
{
    /* α_s = dn_s/dln k = -16 ε η + 24 ε² + 2 ξ² */
    return -16.0 * epsilon * eta + 24.0 * epsilon * epsilon + 2.0 * xi2;
}

double running_of_running(double epsilon, double eta, double xi2, double omega3)
{
    /* β_s = d²n_s/d(ln k)² — full slow-roll expression */
    return -192.0 * epsilon * epsilon * epsilon
           + 192.0 * epsilon * epsilon * eta
           - 32.0 * epsilon * eta * eta
           - 24.0 * epsilon * xi2
           + 2.0 * eta * xi2
           + 2.0 * omega3;
}

double tensor_spectral_index(double epsilon)
{
    /* n_T = -2ε (single-field slow-roll consistency condition) */
    return -2.0 * epsilon;
}

/* ============================================================================
 * L2: Tensor-to-Scalar Ratio — Smoking Gun of Inflation
 *
 * r = P_T / P_R = 16 ε (first order)
 *
 * Detection of primordial B-modes (r ≠ 0) would be definitive proof of
 * inflation. Current bound: r < 0.036 (95% CL, BK18+Planck).
 * CMB-S4 aims for σ(r) ≈ 5×10⁻⁴.
 * ============================================================================ */

double tensor_to_scalar_ratio(double epsilon)
{
    return 16.0 * epsilon;
}

double consistency_relation_residual(double r, double n_t)
{
    /* r + 8 n_T should be zero for single-field slow-roll */
    return fabs(r + 8.0 * n_t);
}

double r_from_ns_alpha_attractor(double ns, double alpha)
{
    /* α-attractor universal prediction:
     * N = 2/(1-n_s), r = 12α/N² = 3α(1-n_s)² */
    return 3.0 * alpha * (1.0 - ns) * (1.0 - ns);
}

/* ============================================================================
 * L8: Primordial Non-Gaussianity
 *
 * Single-field slow-roll inflation predicts f_NL ~ O(ε, η) ~ 0.01,
 * unobservably small. This is the single-field consistency condition:
 * a detection of f_NL^local ≫ 1 would rule out all single-field models.
 *
 * Multi-field models (curvaton, modulated reheating) can produce large f_NL.
 * DBI inflation produces large equilateral f_NL ∝ 1/c_s².
 * ============================================================================ */

double fNL_local(double ns)
{
    /* Maldacena's consistency relation: f_NL^local = (5/12)(1 - n_s) */
    return 5.0 / 12.0 * (1.0 - ns);
}

double fNL_equilateral(double cs)
{
    /* Equilateral non-Gaussianity from sound speed:
     * f_NL^equil ≈ (1/c_s² - 1) × O(1) coefficient
     * For canonical inflation (c_s = 1), f_NL^equil ≈ 0.
     * For DBI (c_s ≪ 1), can be large.
     */
    if (cs < 0.01) cs = 0.01;  /* clamp to avoid divergence */
    double cs2 = cs * cs;
    return 0.324 * (1.0 / cs2 - 1.0);
}

double fNL_orthogonal(double cs)
{
    /* Orthogonal template, also enhanced at low c_s */
    if (cs < 0.01) cs = 0.01;
    double cs2 = cs * cs;
    return 0.192 * (1.0 / cs2 - 1.0);
}

/* ============================================================================
 * L3: Quantum Origin of Perturbations
 *
 * The de Sitter temperature T_dS = H/2π. Quantum fluctuations of the
 * inflaton field δφ ∼ H/(2π) become classical upon horizon exit.
 * This is the quantum-to-classical transition that seeds all structure.
 * ============================================================================ */

double quantum_fluctuation_rms(double H)
{
    /* δφ_rms = H/(2π) — Bunch-Davies vacuum in de Sitter */
    return H / (2.0 * M_PI);
}

double curvature_perturbation(double H, double delta_phi, double phi_dot)
{
    /* ζ = -H δφ / φ̇  — gauge-invariant curvature perturbation
     * on uniform-density hypersurfaces */
    if (fabs(phi_dot) < 1e-300) return 0.0;
    return -H * delta_phi / phi_dot;
}

double bunch_davies_mode_magnitude(double k, double tau)
{
    /* |v_k(τ)| = (1/√(2k)) √[1 + 1/(k²τ²)]
     *
     * Deep inside horizon (-kτ ≫ 1): |v_k| ≈ 1/√(2k)
     * (Minkowski vacuum normalization)
     *
     * Far outside horizon (-kτ ≪ 1): |v_k| ≈ 1/(√(2k) |kτ|)
     * (growing mode, → δρ/ρ ∼ constant on superhorizon scales)
     */
    double k2 = k * k;
    double tau2 = tau * tau;
    if (k2 * tau2 < 1e-300) return INFINITY;
    return sqrt(1.0 + 1.0 / (k2 * tau2)) / sqrt(2.0 * k);
}

double power_from_mode(double k, double zeta_k_sq)
{
    /* P_R(k) = k³/(2π²) |ζ_k|²  — dimensionless power spectrum */
    return k * k * k * zeta_k_sq / (2.0 * M_PI * M_PI);
}
