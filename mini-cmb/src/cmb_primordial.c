/**
 * @file cmb_primordial.c
 * @brief Primordial power spectrum, inflation, matter power spectrum
 *
 * Knowledge points:
 * - Scalar primordial power spectrum P_s(k) (L1): nearly scale-invariant
 * - Spectral index n_s and running alpha_s (L1): deviation from scale-invariance
 * - Tensor power spectrum P_t(k) (L8): primordial gravitational waves
 * - Tensor-to-scalar ratio r (L1/L8): key inflationary observable
 * - Slow-roll parameters epsilon, eta (L8): inflation dynamics
 * - Consistency relation n_t = -r/8 (L4/L8): single-field slow-roll prediction
 * - Inflation energy scale (L8): V^{1/4} from r
 * - Matter power spectrum P_m(k) (L7): late-time large-scale structure
 * - Growth factor D(z) (L7): linear growth of structure
 * - sigma_8 (L7): amplitude of matter clustering
 *
 * Refs: Planck 2018, Dodelson & Schmidt Ch.7, Baumann (2009) TASI lectures
 */
#include "cmb_primordial.h"
#include <math.h>
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * Scalar Primordial Power Spectrum (L1/L4)
 * ============================================================================ */

/**
 * Dimensionful scalar power spectrum:
 * P_s(k) = A_s * (k / k_pivot)^{n_s - 1}
 *
 * Units: P_s(k) has dimensions of Mpc^3.
 * The dimensionless spectrum: Delta_s^2(k) = (k^3 / 2 pi^2) * P_s(k)
 *
 * Planck 2018 best-fit: A_s = 2.10e-9 at k_pivot = 0.05 Mpc^{-1}, n_s = 0.9649
 *
 * The near scale-invariance (n_s close to 1) is a generic prediction of
 * inflation: quantum fluctuations in a nearly de Sitter background produce
 * a nearly scale-invariant spectrum. The ~5 sigma deviation from n_s=1
 * (n_s < 1, a "red" tilt) is a key discovery confirming inflation.
 *
 * Theorem: In single-field slow-roll, n_s - 1 = 2*eta - 6*epsilon,
 * which is naturally small for slow-roll parameters epsilon, eta << 1.
 */
double cmb_primordial_scalar_Pk(double k, double A_s, double n_s, double k_pivot) {
    if (k <= 0.0 || k_pivot <= 0.0) return 0.0;
    return A_s * pow(k / k_pivot, n_s - 1.0);
}

/**
 * Scalar power spectrum with running spectral index.
 *
 * P_s(k) = A_s * (k/k_pivot)^{n_s - 1 + (1/2) * alpha_s * ln(k/k_pivot)}
 *
 * Running alpha_s = d n_s / d ln k arises from the second-order slow-roll
 * expansion. Planck 2018 finds alpha_s = -0.0045 +/- 0.0067 (consistent with 0).
 *
 * A significant running would indicate features in the inflationary potential
 * beyond simple slow-roll.
 */
double cmb_primordial_scalar_Pk_running(double k, double A_s, double n_s,
                                         double alpha_s, double k_pivot) {
    if (k <= 0.0 || k_pivot <= 0.0) return 0.0;
    double log_ratio = log(k / k_pivot);
    double n_eff = n_s - 1.0 + 0.5 * alpha_s * log_ratio;
    return A_s * pow(k / k_pivot, n_eff);
}

/**
 * Dimensionless scalar power spectrum:
 * Delta_s^2(k) = (k^3 / (2 pi^2)) * P_s(k)
 *
 * At the pivot scale (k=0.05 Mpc^{-1}): Delta_s^2 ? 2.1e-9 (Planck 2018).
 * This remarkably small number (~10^{-9}) quantifies the tiny amplitude
 * of primordial density fluctuations: d rho / rho ~ 10^{-5} at horizon entry.
 */
double cmb_dimensionless_scalar(double k, double A_s, double n_s, double k_pivot) {
    double Pk = cmb_primordial_scalar_Pk(k, A_s, n_s, k_pivot);
    return k * k * k / (2.0 * M_PI * M_PI) * Pk;
}

/**
 * Spectral index at scale k:
 * n_s(k) = n_s(k_pivot) + alpha_s * ln(k / k_pivot)
 *
 * The running allows the spectral index to vary with scale.
 * In slow-roll inflation, alpha_s ~ O(epsilon^2, epsilon*eta) ~ 10^{-3},
 * which is below current detection sensitivity.
 */
double cmb_spectral_index_at_k(double k, double n_s_pivot, double alpha_s,
                                double k_pivot) {
    if (k <= 0.0 || k_pivot <= 0.0) return n_s_pivot;
    return n_s_pivot + alpha_s * log(k / k_pivot);
}

/* ============================================================================
 * Tensor Power Spectrum (L8: Primordial Gravitational Waves)
 * ============================================================================ */

/**
 * Tensor (gravitational wave) power spectrum:
 * P_t(k) = A_t * (k / k_pivot)^{n_t}
 *
 * Where A_t = r * A_s (tensor-to-scalar ratio defines amplitude).
 *
 * Primordial gravitational waves are a key prediction of inflation.
 * Detection of B-mode polarization in the CMB at degree scales (l ~ 80)
 * would be a smoking-gun signal of inflationary gravitational waves.
 * Current upper limit: r < 0.036 (95% CL, BICEP/Keck + Planck 2018).
 */
double cmb_primordial_tensor_Pk(double k, double A_t, double n_t, double k_pivot) {
    if (k <= 0.0 || k_pivot <= 0.0) return 0.0;
    return A_t * pow(k / k_pivot, n_t);
}

/**
 * Inflationary consistency relation (single-field slow-roll):
 * n_t = -r / 8
 *
 * This is a fundamental prediction of single-field slow-roll inflation.
 * It relates the tensor spectral index to the tensor-to-scalar ratio.
 *
 * Derivation: n_t = -2*epsilon, r = 16*epsilon ? n_t = -r/8.
 *
 * A violation of this relation would indicate multi-field or
 * non-canonical inflation. Testing this requires measuring both
 * r and n_t, which is extremely challenging (requires detecting
 * B-modes and measuring their scale dependence).
 *
 * Theorem source: Liddle & Lyth (1992), Phys. Lett. B 291, 391
 */
double cmb_tensor_spectral_index_from_r(double r) {
    return -r / 8.0;
}

/**
 * Compute tensor amplitude from r: A_t = r * A_s
 */
double cmb_tensor_amplitude_from_r(double r, double A_s) {
    return r * A_s;
}

/* ============================================================================
 * Primordial PS Initialization
 * ============================================================================ */

/**
 * Initialize Planck 2018 TT+lowE best-fit primordial power spectrum.
 * A_s = 2.100e-9, n_s = 0.9649, k_pivot = 0.05 Mpc^{-1}, r = 0 (no tensors).
 */
void cmb_primordial_init_planck2018(PrimordialPS *ps) {
    if (!ps) return;
    ps->scalar.A_s      = 2.100e-9;
    ps->scalar.n_s      = 0.9649;
    ps->scalar.alpha_s  = 0.0;
    ps->scalar.beta_s   = 0.0;
    ps->scalar.k_pivot  = 0.05;
    ps->tensor.A_t      = 0.0;
    ps->tensor.n_t      = 0.0;
    ps->tensor.r        = 0.0;
    ps->tensor.consistency = 1;
    ps->has_tensors     = 0;
}

void cmb_primordial_init(PrimordialPS *ps, double A_s, double n_s,
                          double k_pivot, double r, int has_tensors) {
    if (!ps) return;
    ps->scalar.A_s      = A_s;
    ps->scalar.n_s      = n_s;
    ps->scalar.alpha_s  = 0.0;
    ps->scalar.beta_s   = 0.0;
    ps->scalar.k_pivot  = k_pivot;
    ps->has_tensors     = has_tensors;
    if (has_tensors) {
        ps->tensor.r    = r;
        ps->tensor.A_t  = cmb_tensor_amplitude_from_r(r, A_s);
        ps->tensor.n_t  = cmb_tensor_spectral_index_from_r(r);
        ps->tensor.consistency = 1;
    } else {
        ps->tensor.r    = 0.0;
        ps->tensor.A_t  = 0.0;
        ps->tensor.n_t  = 0.0;
        ps->tensor.consistency = 0;
    }
}

/* ============================================================================
 * Slow-Roll Inflation Parameters (L8)
 * ============================================================================ */

/**
 * First slow-roll parameter: epsilon = r / 16
 *
 * epsilon = -dH/dt / H^2 = (M_pl^2/2) (V'/V)^2
 *
 * epsilon quantifies how fast the Hubble parameter changes.
 * Inflation requires epsilon < 1 (accelerated expansion).
 * Current bound r < 0.036 ? epsilon < 0.00225.
 */
double cmb_slowroll_epsilon_from_r(double r) {
    return r / 16.0;
}

/**
 * Second slow-roll parameter: eta
 *
 * From the scalar spectral index: n_s - 1 = 2*eta - 6*epsilon
 * ? eta = (n_s - 1 + 6*epsilon) / 2
 *
 * eta = M_pl^2 * V''/V measures the curvature of the potential.
 * |eta| << 1 is required for sufficient inflation.
 *
 * For Planck values: epsilon ~ 0.001, n_s=0.965 ? eta ~ -0.0145.
 * The negative value indicates a concave-down potential (V'' < 0),
 * characteristic of plateau inflation models (e.g., Starobinsky R^2).
 */
double cmb_slowroll_eta(double n_s, double epsilon) {
    return (n_s - 1.0 + 6.0 * epsilon) / 2.0;
}

/**
 * Energy scale of inflation (in GeV):
 *
 * V^{1/4} ? (3 pi^2 A_s r / 2)^{1/4} * M_pl
 * M_pl = 2.435e18 GeV (reduced Planck mass)
 *
 * For A_s = 2.1e-9, r = 0.036:
 * V^{1/4} ~ 1.6e16 GeV (GUT scale!)
 *
 * This connects CMB observations (r) directly to the energy scale of
 * inflation, probing physics at ~10^{16} GeV, far beyond the LHC.
 *
 * Theorem: In single-field slow-roll, the tensor amplitude directly
 * measures H_inf: P_t = 2 H^2 / (pi^2 M_pl^2). So r = P_t/P_s
 * gives H_inf ~ 2.5e-5 * sqrt(r/0.01) * M_pl.
 */
double cmb_inflation_energy_scale(double A_s, double r) {
    double M_pl_GeV = 2.435e18;  /* reduced Planck mass [GeV] */
    double prefactor = 3.0 * M_PI * M_PI * A_s * r / 2.0;
    if (prefactor <= 0.0) return 0.0;
    return pow(prefactor, 0.25) * M_pl_GeV;
}

/**
 * Number of e-folds from pivot scale (k=0.05/Mpc) to end of inflation.
 *
 * N_* ? 57 + (1/4) * ln(r/0.07)
 *
 * For r=0.036: N_* ? 55.7 e-folds.
 *
 * The exact number depends on the reheating history. Standard
 * assumptions (efficient reheating, GUT scale inflation) give
 * N_* ~ 50-60. Lower N_* ? larger r at fixed n_s.
 */
double cmb_efolds_from_r(double r) {
    if (r <= 0.0) return 60.0;
    return 57.0 + 0.25 * log(r / 0.07);
}

/* ============================================================================
 * Matter Power Spectrum (L7: Large-Scale Structure)
 * ============================================================================ */

/**
 * Matter power spectrum today (linear theory):
 *
 * P_m(k) = (2 pi^2 / k^3) * (4/9) * (k/H_0)^4 * T^2(k) * Delta_s^2(k)
 *
 * Derivation sketch:
 * - Poisson equation: delta_m(k) ~ k^2 * Phi(k)
 * - Primordial potential: Phi(k) = (3/5) * R(k) * T(k)
 * - Primordial curvature: Delta_R^2 = (4/25) * Delta_s^2 (for adiabatic modes)
 * - Combine: P_m(k) = (2 pi^2 / k^3) * (4/25) * (k^4/H_0^4) * (3/5)^2 * T^2(k) * Delta_s^2
 *
 * Units: Mpc^3
 *
 * H0 in km/s/Mpc; c in km/s for consistency.
 */
double cmb_matter_power(double k, double A_s, double n_s, double k_pivot,
                         double T_k, double H0) {
    if (k <= 0.0 || H0 <= 0.0) return 0.0;
    double c_km_s = 2.99792458e5;  /* c in km/s */
    double Delta_s2 = cmb_dimensionless_scalar(k, A_s, n_s, k_pivot);
    double factor = (4.0 / 25.0) * (9.0 / 25.0);  /* (4/9)*(3/5)^2 */
    return (2.0 * M_PI * M_PI / (k * k * k))
           * factor * (k * c_km_s / H0) * (k * c_km_s / H0)
           * (k * c_km_s / H0) * (k * c_km_s / H0)
           * T_k * T_k * Delta_s2;
}

/**
 * Growth factor D(z) in flat LCDM (Heath 1977 integral approximation):
 *
 * D(z) = H(z)/H0 * integral_z^{inf} (1+z') / H^3(z') dz'
 *        / [H(0)/H0 * integral_0^{inf} (1+z')/H^3(z') dz']
 *
 * Normalized to D(0) = 1. In matter-dominated universe: D(z) ~ 1/(1+z).
 * With Lambda: growth slows at low z because dark energy suppresses
 * structure formation.
 *
 * Approximate fitting (Carroll, Press & Turner 1992):
 * D(z) ~ (5 Omega_m / 2) / (1+z) *
 *         [Omega_m^{4/7} - Omega_Lambda + (1+Omega_m/2)(1+Omega_Lambda/70)]^{-1}
 *
 * For Planck LCDM: D(z=1) ~ 0.54 (growth suppressed by ~15% vs matter-only).
 */
double cmb_growth_factor(double z, double Omega_m, double Omega_Lambda) {
    if (Omega_m <= 0.0) return 0.0;

    /* Carroll, Press & Turner (1992) fitting formula */
    double a = 1.0 / (1.0 + z);
    double Omega_m_z = Omega_m / (Omega_m + Omega_Lambda / (a * a * a));
    double Omega_L_z  = Omega_Lambda / (Omega_m * a * a * a + Omega_Lambda);

    /* Approximation for growth factor D(a) normalized to D(1)=1 */
    double D_a = (5.0 * Omega_m_z / 2.0)
                 / (pow(Omega_m_z, 4.0/7.0) - Omega_L_z
                    + (1.0 + Omega_m_z / 2.0) * (1.0 + Omega_L_z / 70.0));

    /* Normalize to D(z=0)=1 */
    double Omega_m0 = Omega_m;
    double Omega_L0 = Omega_Lambda;
    double D0 = (5.0 * Omega_m0 / 2.0)
                / (pow(Omega_m0, 4.0/7.0) - Omega_L0
                   + (1.0 + Omega_m0 / 2.0) * (1.0 + Omega_L0 / 70.0));

    if (D0 <= 0.0) return 0.0;
    return D_a / D0;
}

/**
 * Matter power spectrum at redshift z:
 * P_m(k,z) = D^2(z) * P_m(k,0)
 *
 * In linear theory, each Fourier mode evolves independently:
 * delta_k(z) = D(z) * delta_k(0). The power spectrum scales as D^2.
 */
double cmb_matter_power_at_z(double k, double z, double A_s, double n_s,
                              double k_pivot, double T_k, double H0,
                              double Omega_m, double Omega_Lambda) {
    double Pk0 = cmb_matter_power(k, A_s, n_s, k_pivot, T_k, H0);
    double Dz = cmb_growth_factor(z, Omega_m, Omega_Lambda);
    return Dz * Dz * Pk0;
}

/* ============================================================================
 * sigma_R and sigma_8 (L7)
 * ============================================================================ */

/**
 * RMS mass fluctuation in a sphere of radius R:
 *
 * sigma_R^2 = (1 / 2 pi^2) * integral_0^{inf} k^2 P(k) W^2(kR) dk
 *
 * where W(x) = 3 * (sin x - x cos x) / x^3 is the top-hat window function.
 *
 * sigma_8 = sigma_R(R = 8 h^{-1} Mpc) is a standard cosmological parameter
 * measuring the amplitude of matter clustering on 8 Mpc/h scales.
 * Planck 2018: sigma_8 = 0.811 +/- 0.006.
 *
 * The "sigma_8 tension": local measurements (weak lensing, cluster counts)
 * give sigma_8 ~ 0.75-0.80, slightly lower than CMB-inferred LCDM value.
 * This is one of several tensions in modern cosmology.
 */
double cmb_sigma_r(double R, const double *k, const double *Pk, size_t n_k) {
    if (!k || !Pk || n_k < 2 || R <= 0.0) return 0.0;

    /* Trapezoidal integration in k */
    double integral = 0.0;
    for (size_t i = 0; i < n_k; i++) {
        double x = k[i] * R;
        double W;
        if (x < 1e-6) {
            W = 1.0;  /* W(x->0) = 1 */
        } else {
            W = 3.0 * (sin(x) - x * cos(x)) / (x * x * x);
        }
        double dk;
        if (i == 0) {
            dk = k[1] - k[0];
        } else if (i == n_k - 1) {
            dk = k[i] - k[i - 1];
        } else {
            dk = (k[i + 1] - k[i - 1]) / 2.0;
        }
        double w_trap = (i == 0 || i == n_k - 1) ? 0.5 : 1.0;
        integral += w_trap * k[i] * k[i] * Pk[i] * W * W * dk;
    }
    return sqrt(integral / (2.0 * M_PI * M_PI));
}

/**
 * sigma_8: RMS mass fluctuation on 8 h^{-1} Mpc scale.
 *
 * R = 8 / h Mpc.
 */
double cmb_sigma8(const double *k, const double *Pk, size_t n_k, double h) {
    if (h <= 0.0) return 0.0;
    double R8 = 8.0 / h;  /* Mpc */
    return cmb_sigma_r(R8, k, Pk, n_k);
}
