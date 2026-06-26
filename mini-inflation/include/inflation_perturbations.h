/**
 * @file inflation_perturbations.h
 * @brief Primordial perturbations from inflation (L2-L4)
 *
 * Computes scalar and tensor power spectra, spectral indices,
 * tensor-to-scalar ratio, non-Gaussianity, and their relation to
 * slow-roll parameters through the inflationary consistency relations.
 *
 * References:
 *   - Baumann, "Inflation and String Theory" (2015), Ch. 6-7
 *   - Liddle & Lyth (2000), Ch. 7-8
 *   - Planck 2018 Inflation (A&A 641, A10, 2020)
 */

#ifndef INFLATION_PERTURBATIONS_H
#define INFLATION_PERTURBATIONS_H

#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L1: Power Spectrum Types
 * ============================================================================ */

/**
 * @brief Primordial power spectrum parameters (L1 Definition)
 *
 * Encodes the full statistical description of primordial scalar
 * and tensor perturbations at the pivot scale.
 */
typedef struct {
    double A_s;           /**< Scalar amplitude at k_pivot */
    double n_s;           /**< Scalar spectral index */
    double alpha_s;       /**< Running of scalar index dn_s/dln k */
    double beta_s;        /**< Running of running d²n_s/d(ln k)² */
    double A_t;           /**< Tensor amplitude at k_pivot */
    double n_t;           /**< Tensor spectral index */
    double r;             /**< Tensor-to-scalar ratio r = A_t/A_s */
    double k_pivot;       /**< Pivot scale (Mpc^{-1}) */
    int    has_tensors;   /**< Flag: tensor modes included */
} PowerSpectrum;

/**
 * @brief Initialize a power spectrum with Planck 2018 best-fit scalar values.
 *
 * Defaults: ln(10^10 A_s) = 3.044, n_s = 0.9649, no tensors.
 */
void power_spectrum_init_planck2018(PowerSpectrum *ps);

/* ============================================================================
 * L2: Primordial Scalar Power Spectrum
 * ============================================================================ */

/**
 * @brief Primordial scalar power spectrum amplitude from slow-roll.
 *
 * @f[
 *   \mathcal{P}_\mathcal{R}(k_*) = \frac{1}{24\pi^2 M_{pl}^4}
 *                                   \frac{V}{\epsilon_V}
 * @f]
 *
 * Evaluated at horizon crossing k_* = aH.
 *
 * @param V          Potential at horizon crossing
 * @param epsilon    Slow-roll ε at horizon crossing
 * @param M_pl       Reduced Planck mass
 * @return           P_R(k_*), dimensionless
 */
double scalar_amplitude(double V, double epsilon, double M_pl);

/**
 * @brief ln(10^10 A_s) — the conventional CMB normalization.
 *
 * @param V          V(φ_*)
 * @param epsilon    ε(φ_*)
 * @param M_pl       M_pl in GeV
 * @return           ln(10^10 * A_s)
 */
double ln_10e10_As(double V, double epsilon, double M_pl);

/**
 * @brief Scalar power spectrum P_R(k) with tilt.
 *
 * @f[
 *   \mathcal{P}_\mathcal{R}(k) = A_s \left(\frac{k}{k_*}\right)^{n_s - 1
 *                                 + \frac{1}{2}\alpha_s \ln(k/k_*)}
 * @f]
 *
 * @param ps          Power spectrum parameters
 * @param k           Wavenumber (same units as k_pivot)
 * @return            P_R(k)
 */
double scalar_power(const PowerSpectrum *ps, double k);

/* ============================================================================
 * L2: Primordial Tensor Power Spectrum
 * ============================================================================ */

/**
 * @brief Primordial tensor amplitude from slow-roll.
 *
 * @f[
 *   \mathcal{P}_T(k_*) = \frac{2V}{3\pi^2 M_{pl}^4}
 * @f]
 *
 * @param V          Potential at horizon crossing
 * @param M_pl       Reduced Planck mass
 * @return           P_T(k_*)
 */
double tensor_amplitude(double V, double M_pl);

/**
 * @brief Tensor power spectrum P_T(k).
 *
 * @param ps          Power spectrum parameters
 * @param k           Wavenumber
 * @return            P_T(k)
 */
double tensor_power(const PowerSpectrum *ps, double k);

/* ============================================================================
 * L2: Spectral Index and Running
 * ============================================================================ */

/**
 * @brief Scalar spectral index n_s (first-order slow-roll).
 *
 * @f[
 *   n_s - 1 = -6\epsilon_V + 2\eta_V
 * @f]
 *
 * @param epsilon    ε_V
 * @param eta        η_V
 * @return           n_s
 *
 * Reference: Liddle & Lyth §7.5
 */
double spectral_index_ns(double epsilon, double eta);

/**
 * @brief Scalar spectral index with second-order corrections.
 *
 * @f[
 *   n_s - 1 = -6\epsilon + 2\eta - \left(\frac{10}{3} + 24C\right)\epsilon^2
 *             + \frac{2}{3}\eta^2 + \left(16C + \frac{8}{3}\right)\epsilon\eta
 *             + \left(2C + \frac{2}{3}\right)\xi^2
 * @f]
 *
 * where C = -2 + ln 2 + γ ≈ -0.7296.
 *
 * @param epsilon    ε_V
 * @param eta        η_V
 * @param xi2        ξ²_V
 * @return           n_s (second-order)
 */
double spectral_index_ns_2nd_order(double epsilon, double eta, double xi2);

/**
 * @brief Running of the spectral index α_s = dn_s/dln k.
 *
 * @f[
 *   \alpha_s = -16\epsilon\eta + 24\epsilon^2 + 2\xi^2
 * @f]
 *
 * @param epsilon    ε
 * @param eta        η
 * @param xi2        ξ²
 * @return           α_s
 */
double running_spectral_index(double epsilon, double eta, double xi2);

/**
 * @brief Running of running β_s = d²n_s/d(ln k)².
 *
 * @f[
 *   \beta_s = -192\epsilon^3 + 192\epsilon^2\eta - 32\epsilon\eta^2
 *             - 24\epsilon\xi^2 + 2\eta\xi^2 + 2\omega^3
 * @f]
 *
 * @param epsilon    ε
 * @param eta        η
 * @param xi2        ξ²
 * @param omega3     ω³
 * @return           β_s
 */
double running_of_running(double epsilon, double eta, double xi2, double omega3);

/**
 * @brief Tensor spectral index n_T.
 *
 * @f[
 *   n_T = -2\epsilon_V
 * @f]
 *
 * @param epsilon    ε_V
 * @return           n_T
 */
double tensor_spectral_index(double epsilon);

/* ============================================================================
 * L2: Tensor-to-Scalar Ratio and Consistency Relation
 * ============================================================================ */

/**
 * @brief Tensor-to-scalar ratio r (first-order slow-roll).
 *
 * @f[
 *   r \equiv \frac{\mathcal{P}_T}{\mathcal{P}_\mathcal{R}} = 16\epsilon_V
 * @f]
 *
 * @param epsilon    ε_V
 * @return           r
 */
double tensor_to_scalar_ratio(double epsilon);

/**
 * @brief Inflationary consistency relation.
 *
 * @f[
 *   r = -8 n_T
 * @f]
 *
 * Verifies that r and n_T satisfy the single-field slow-roll consistency
 * condition. Returns the residual |r + 8n_T|.
 *
 * @param r      Tensor-to-scalar ratio
 * @param n_t    Tensor spectral index
 * @return       |r + 8 n_T| — should be ~0 for consistent models
 */
double consistency_relation_residual(double r, double n_t);

/**
 * @brief Compute r from n_s for the universal α-attractor prediction.
 *
 * @f[
 *   r = \frac{12\alpha}{N^2}, \quad n_s = 1 - \frac{2}{N}
 *   \Rightarrow r = 3\alpha (1 - n_s)^2
 * @f]
 *
 * @param ns        n_s
 * @param alpha     α parameter
 * @return          r
 */
double r_from_ns_alpha_attractor(double ns, double alpha);

/* ============================================================================
 * L8: Non-Gaussianity
 * ============================================================================ */

/**
 * @brief Local-type non-Gaussianity f_NL^local from slow-roll.
 *
 * @f[
 *   f_{NL}^{\rm local} = \frac{5}{12}(1 - n_s)
 * @f]
 *
 * In single-field slow-roll, f_NL^local is O(slow-roll) ~ 0.01,
 * i.e., unobservably small. A detection of f_NL^local ≫ O(0.01)
 * would rule out single-field slow-roll.
 *
 * @param ns     Scalar spectral index
 * @return       f_NL^local
 *
 * Reference: Maldacena, JHEP 0305, 013 (2003)
 */
double fNL_local(double ns);

/**
 * @brief Equilateral non-Gaussianity for general sound speed c_s.
 *
 * @f[
 *   f_{NL}^{\rm equil} \propto \frac{1}{c_s^2}
 * @f]
 *
 * DBI inflation can produce large equilateral f_NL when c_s ≪ 1.
 *
 * @param cs     Sound speed (cs ≤ 1, cs → 1 in canonical SR)
 * @return       f_NL^equil (approximate scaling)
 */
double fNL_equilateral(double cs);

/**
 * @brief Orthogonal non-Gaussianity template amplitude.
 *
 * @param cs     Sound speed
 * @return       f_NL^orthog
 */
double fNL_orthogonal(double cs);

/* ============================================================================
 * L3: Mode Functions and Quantum Fluctuations
 * ============================================================================ */

/**
 * @brief Quantum fluctuation amplitude of a light scalar in de Sitter.
 *
 * @f[
 *   \langle \delta\phi^2 \rangle = \left(\frac{H}{2\pi}\right)^2
 * @f]
 *
 * This is the origin of primordial density perturbations:
 * quantum fluctuations stretched to superhorizon scales become classical.
 *
 * @param H      Hubble parameter
 * @return       δφ_rms = H/(2π)
 *
 * Reference: Baumann §6.5
 */
double quantum_fluctuation_rms(double H);

/**
 * @brief Curvature perturbation from inflaton fluctuation.
 *
 * @f[
 *   \zeta = -H\frac{\delta\phi}{\dot{\phi}}
 * @f]
 *
 * Gauge-invariant curvature perturbation on uniform-density hypersurfaces.
 *
 * @param H          Hubble parameter
 * @param delta_phi  Inflaton fluctuation amplitude
 * @param phi_dot    Background field velocity
 * @return           ζ
 */
double curvature_perturbation(double H, double delta_phi, double phi_dot);

/**
 * @brief Bunch-Davies vacuum mode function magnitude for de Sitter.
 *
 * @f[
 *   |v_k| = \frac{1}{\sqrt{2k}} \sqrt{1 + \frac{1}{k^2\tau^2}}
 * @f]
 *
 * where τ is conformal time (τ → 0⁻ at end of inflation).
 *
 * @param k       Comoving wavenumber
 * @param tau     Conformal time (negative in inflation)
 * @return        |v_k(τ)|
 */
double bunch_davies_mode_magnitude(double k, double tau);

/**
 * @brief Power spectrum from mode function at horizon crossing.
 *
 * @f[
 *   \mathcal{P}_\mathcal{R}(k) = \frac{k^3}{2\pi^2} |\zeta_k|^2
 *                              \Big|_{k = aH}
 * @f]
 *
 * @param k          Wavenumber
 * @param zeta_k_sq  |ζ_k|² at horizon crossing
 * @return           P_R(k)
 */
double power_from_mode(double k, double zeta_k_sq);

#ifdef __cplusplus
}
#endif

#endif /* INFLATION_PERTURBATIONS_H */
