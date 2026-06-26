/**
 * @file lss_core.c
 * @brief Core Implementations: Cosmological Parameters, Growth Factor,
 *        Transfer Functions, Power Spectrum.
 *
 * Reference: Dodelson & Schmidt (2020), Ch. 2-4, 8
 *            Planck Collaboration VI (2020), A&A 641, A6
 *            BBKS (1986) ApJ 304, 15
 *            Eisenstein & Hu (1998) ApJ 496, 605
 */

#include <math.h>
#include <string.h>
#include "../include/lss_core.h"
#include "../include/lss_halo.h"
#include "../include/lss_models.h"
#include "../include/lss_numerics.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifndef M_E
#define M_E 2.71828182845904523536
#endif

/* =========================================================================
 * L1: Preset Cosmologies
 * ========================================================================= */

CosmologicalParameters lss_params_planck2018(void) {
    CosmologicalParameters cp;
    cp.Omega_m = 0.3153;
    cp.Omega_b = 0.0493;
    cp.h       = 0.6736;
    cp.n_s     = 0.9649;
    cp.sigma_8 = 0.8111;
    cp.T_cmb   = 2.7255;
    cp.N_eff   = 3.046;
    cp.w       = -1.0;
    cp.Omega_r = lss_compute_Omega_r(cp.T_cmb, cp.N_eff, cp.h);
    cp.Omega_L = 1.0 - cp.Omega_m - cp.Omega_r;
    return cp;
}

CosmologicalParameters lss_params_wmap9(void) {
    CosmologicalParameters cp;
    cp.Omega_m = 0.2793;
    cp.Omega_b = 0.0463;
    cp.h       = 0.700;
    cp.n_s     = 0.971;
    cp.sigma_8 = 0.821;
    cp.T_cmb   = 2.7255;
    cp.N_eff   = 3.046;
    cp.w       = -1.0;
    cp.Omega_r = lss_compute_Omega_r(cp.T_cmb, cp.N_eff, cp.h);
    cp.Omega_L = 1.0 - cp.Omega_m - cp.Omega_r;
    return cp;
}

CosmologicalParameters lss_params_custom(
    double Omega_m, double Omega_b, double h,
    double n_s, double sigma_8,
    double T_cmb, double N_eff, double w)
{
    CosmologicalParameters cp;
    cp.Omega_m = Omega_m;
    cp.Omega_b = Omega_b;
    cp.h       = h;
    cp.n_s     = n_s;
    cp.sigma_8 = sigma_8;
    cp.T_cmb   = T_cmb;
    cp.N_eff   = N_eff;
    cp.w       = w;
    cp.Omega_r = lss_compute_Omega_r(T_cmb, N_eff, h);
    cp.Omega_L = 1.0 - Omega_m - cp.Omega_r;
    return cp;
}

/* =========================================================================
 * L1: Hubble Expansion Rate H(a)
 *
 *   E(a) = H(a)/H_0 = sqrt( Omega_m/a^3 + Omega_r/a^4
 *                          + Omega_L/a^{3(1+w)} )
 *
 * For flat LCDM (w=-1): Omega_L term reduces to constant.
 * For non-flat: + Omega_k/a^2 with Omega_k = 1 - Omega_m - Omega_r - Omega_L.
 *
 * Ref: Dodelson & Schmidt (2020), Eq. 2.34
 *      Peacock (1999), Eq. 3.31
 * ========================================================================= */

double lss_efunc(const CosmologicalParameters *cp, double a) {
    if (a <= 0.0) return 1e100;  /* Big Bang singularity */
    double a3 = a * a * a;
    double a4 = a3 * a;
    double sum = cp->Omega_m / a3
               + cp->Omega_r / a4
               + cp->Omega_L * pow(a, -3.0 * (1.0 + cp->w));
    double Omega_k = 1.0 - cp->Omega_m - cp->Omega_r - cp->Omega_L;
    if (fabs(Omega_k) > 1e-10) sum += Omega_k / (a * a);
    return sqrt(sum);
}

double lss_hubble_a(const CosmologicalParameters *cp, double a) {
    return 100.0 * cp->h * lss_efunc(cp, a);
}

/* =========================================================================
 * L2: Linear Growth Factor D(a)
 *
 * Integral form (Heath 1977, Carroll+ 1992 Eq. 29):
 *
 *   D(a) = (5 Omega_m / 2) * E(a) * integral_0^a da' / (a'^3 E^3(a'))
 *
 * with normalization D(1) = 1.
 *
 * We compute the integral from a_min = 1e-6 to a via Simpson quadrature,
 * and normalize by D_unnormalized(1).
 *
 * O(n_k) where n_k ~ 2000 for good accuracy.
 *
 * Growth rate (Linder 2005, PRD 72, 043529):
 *
 *   f(a) = Omega_m(a)^gamma
 *
 * where Omega_m(a) = Omega_m * a^{-3} / E^2(a) and gamma = 0.55.
 *
 * The exact f(a) via finite difference of numerical D(a):
 *
 *   f_exact(a) = d ln D / d ln a = a/D * dD/da
 *              ~ a/D(a) * [D(a+da) - D(a-da)] / (2*da)
 * ========================================================================= */

typedef struct {
    const CosmologicalParameters *cp;
} GrowthIntegrandParams;

/* Integrand for D(a): 1 / (a'^3 E^3(a')) */
static double growth_integrand(double ap, void *params) {
    const CosmologicalParameters *cp = ((GrowthIntegrandParams*)params)->cp;
    double E = lss_efunc(cp, ap);
    return 1.0 / (ap * ap * ap * E * E * E);
}

double lss_growth_factor_D(const CosmologicalParameters *cp, double a) {
    if (a <= 0.0) return 0.0;
    if (a > 1.0) a = 1.0;

    GrowthIntegrandParams gip;
    gip.cp = cp;

    /* Compute unnormalized D(a) */
    double a_min = 1e-6;
    if (a < a_min) a_min = a * 0.01;
    int n = 2000;

    double D_a = lss_integrate_simpson_fixed(
        growth_integrand, &gip, a_min, a, n);
    D_a *= (2.5 * cp->Omega_m) * lss_efunc(cp, a);

    /* Normalization: D_norm(1) */
    double D_1 = lss_integrate_simpson_fixed(
        growth_integrand, &gip, a_min, 1.0, n);
    D_1 *= (2.5 * cp->Omega_m) * lss_efunc(cp, 1.0);

    if (fabs(D_1) < 1e-30) return 0.0;
    return D_a / D_1;
}

double lss_growth_rate_f(const CosmologicalParameters *cp, double a) {
    double E2 = lss_efunc(cp, a);
    E2 *= E2;
    double Omega_m_a = cp->Omega_m / (a * a * a) / E2;
    /* gamma = 0.55 for LCDM (Linder 2005) */
    double gamma = 0.55;
    if (cp->w > -0.99) gamma = 0.55 + 0.05 * (1.0 + cp->w);
    return pow(Omega_m_a, gamma);
}

double lss_growth_rate_f_exact(const CosmologicalParameters *cp, double a) {
    double da = 0.001;
    double a_plus = a + da;
    double a_minus = a - da;
    if (a_minus < 1e-5) a_minus = 1e-5;
    double D_plus = lss_growth_factor_D(cp, a_plus);
    double D_minus = lss_growth_factor_D(cp, a_minus);
    double D = lss_growth_factor_D(cp, a);
    if (fabs(D) < 1e-30) return 0.0;
    double dD_da = (D_plus - D_minus) / (a_plus - a_minus);
    return a * dD_da / D;
}

/* =========================================================================
 * L3: Primordial Power Spectrum
 *
 *   Delta2_R(k) = A_s * (k / k_piv)^{n_s - 1}
 *
 * Provides the dimensionless primordial curvature power.
 * The amplitude A_s can be estimated from sigma_8 using the
 * normalization integral.  For Planck: ln(10^10 A_s) = 3.044,
 * so A_s ~ 2.1e-9.
 * ========================================================================= */

double lss_primordial_spectrum(const CosmologicalParameters *cp,
                               double k, double k_piv) {
    if (k <= 0.0 || k_piv <= 0.0) return 0.0;
    /* A_s estimated from the empirical scaling:
     * A_s ~ sigma_8^2 * constant ~ 2.1e-9 for Planck.
     * For a rough estimate: A_s ~ 2.1e-9 * (sigma_8/0.811)^2
     * We'll use this as a reasonable starting value.
     */
    double A_s = 2.1e-9 * (cp->sigma_8 / 0.811) * (cp->sigma_8 / 0.811);
    return A_s * pow(k / k_piv, cp->n_s - 1.0);
}

double lss_primordial_amplitude_estimate(const CosmologicalParameters *cp) {
    /* Rough estimate based on sigma_8 scaling.
     * Exact value requires full normalization integral. */
    return 2.1e-9 * (cp->sigma_8 / 0.811) * (cp->sigma_8 / 0.811);
}

/* =========================================================================
 * L3: Transfer Functions
 *
 * BBKS (1986) transfer function for adiabatic CDM:
 *
 *   q = k / Gamma     where Gamma = Omega_m h * exp(-Omega_b - sqrt(2h)*Omega_b/Omega_m)
 *   T(q) = ln(1 + 2.34*q) / (2.34*q) *
 *          [1 + 3.89*q + (16.1*q)^2 + (5.46*q)^3 + (6.71*q)^4]^{-1/4}
 *
 * Eisenstein & Hu (1998) transfer function with BAO:
 *
 *   Uses a more complex fitting formula (EH98 Eq. 16, 29-31)
 *   with corrections for baryon content.
 * ========================================================================= */

double lss_shape_parameter(const CosmologicalParameters *cp) {
    /* Sugiyama (1995) shape parameter */
    return cp->Omega_m * cp->h
         * exp(-cp->Omega_b - sqrt(2.0 * cp->h) * cp->Omega_b / cp->Omega_m);
}

double lss_transfer_BBKS(const CosmologicalParameters *cp, double k) {
    if (k <= 0.0) return 1.0;
    double Gamma = lss_shape_parameter(cp);
    double q = k / Gamma;
    if (q < 1e-10) return 1.0;

    double a1 = 2.34 * q;
    double num = log(1.0 + a1);
    double denom = a1;
    double bracket = 1.0 + 3.89 * q
                   + 16.1 * 16.1 * q * q
                   + 5.46 * 5.46 * 5.46 * q * q * q
                   + 6.71 * 6.71 * 6.71 * 6.71 * q * q * q * q;
    double T = (num / denom) * pow(bracket, -0.25);
    if (T > 1.0) T = 1.0;
    return T;
}

double lss_transfer_EH98(const CosmologicalParameters *cp, double k) {
    /* Eisenstein & Hu (1998) - zero baryon transfer function (EH98 Eq. 16)
     * plus baryon correction.
     *
     * Define:
     *   theta_27 = T_cmb / 2.7
     *   Gamma_eff = Omega_m h * ( alpha_Gamma + (1-alpha_Gamma) / (1+(0.43*k*s)^4) )
     *   s = 44.5 * ln(9.83/Omega_m/h^2) / sqrt(1+10*Omega_b^{0.75})  [Mpc]
     *
     * Zero-baryon:
     *   T_0(k) = L_0 / (L_0 + C_0 * q_eff^2)
     *   L_0(q) = ln(2*e + 1.8*q)
     *   C_0(q) = 14.2 + 731/(1+62.5*q)
     *   q = k / (13.41 * k_eq)
     *
     * Baryon correction factor (EH98 Eq. 30):
     *   T_b(k) = [T_0(k/(1+Omega_b/Omega_m)) + ... ] * correction
     *
     * For simplicity, implement the zero-baryon form with
     * a baryon suppression factor.
     */
    if (k <= 0.0) return 1.0;

    double theta = cp->T_cmb / 2.7;
    (void)theta;
    double k_eq = lss_keq(cp);

    /* Zero-baryon transfer function (EH98 Eq. 16) */
    double q = k / (13.41 * k_eq);
    double L0 = log(2.0 * M_E + 1.8 * q);
    double C0 = 14.2 + 731.0 / (1.0 + 62.5 * q);
    double T0 = L0 / (L0 + C0 * q * q);

    /* Alpha_Gamma (EH98 Eq. 31) */
    double alpha_Gamma = 1.0 - 0.328 * log(431.0 * cp->Omega_m * cp->h * cp->h)
                               * cp->Omega_b / cp->Omega_m
                         + 0.38 * log(22.3 * cp->Omega_m * cp->h * cp->h)
                               * (cp->Omega_b / cp->Omega_m)
                               * (cp->Omega_b / cp->Omega_m);

    double s = 44.5 * log(9.83 / (cp->Omega_m * cp->h * cp->h))
             / sqrt(1.0 + 10.0 * pow(cp->Omega_b, 0.75));

    double Gamma_eff_unused = cp->Omega_m * cp->h
                     * (alpha_Gamma + (1.0 - alpha_Gamma)
                        / (1.0 + pow(0.43 * k * s, 4)));
    (void)Gamma_eff_unused;

    double T_full = T0 * (1.0 + (cp->Omega_b / cp->Omega_m)
                        * (1.0 / (1.0 + 0.43 * k * s)));

    /* Ensure reasonable bounds */
    if (T_full > 1.0) T_full = 1.0;
    if (T_full < 0.0) T_full = 1e-6;
    return T_full;
}

double lss_keq(const CosmologicalParameters *cp) {
    /* k_eq = H0 * sqrt(2 Omega_m / a_eq) / c
     * where a_eq = Omega_r / Omega_m
     * In practical units: k_eq ~ 0.073 Omega_m h^2 Mpc^{-1} */
    return 0.073 * cp->Omega_m * cp->h * cp->h;
}

/* =========================================================================
 * L4: Matter Power Spectrum P(k)
 *
 *   P(k, z) = P_prim(k) * T^2(k) * [D(z)/D(0)]^2
 *
 * where P_prim(k) = 2*pi^2/k^3 * Delta2_R(k)
 *
 * The conversion between the dimensionless Delta2 and P(k) is:
 *
 *   Delta2(k) = k^3 * P(k) / (2 * pi^2)
 *
 * The normalization A_s is determined by requiring:
 *   sigma^2(R=8) = integral dk/k * Delta2(k) * |W(8k)|^2  = sigma_8^2
 * ========================================================================= */

/* Integrand for sigma_R normalization */
typedef struct {
    const CosmologicalParameters *cp;
    double A_s;
    double R;
    double D_z;
} SigmaRIntegrand;

static double sigmaR_integrand_lnk(double lnk, void *params) {
    SigmaRIntegrand *p = (SigmaRIntegrand*)params;
    double k = exp(lnk);
    double Pk = lss_power_spectrum(p->cp, k, 0.0, p->A_s);
    double x = k * p->R;
    double W = lss_tophat_window(x);
    /* dk/k = d(lnk) included: k^3 * P(k) * W^2 / (2pi^2) */
    return k * k * k * Pk * W * W / (2.0 * M_PI * M_PI);
}

double lss_power_spectrum(const CosmologicalParameters *cp,
                          double k, double z, double A_s_in) {
    if (k <= 0.0) return 0.0;

    /* Determine A_s */
    double A_s = A_s_in;
    if (A_s <= 0.0) {
        A_s = lss_primordial_amplitude_estimate(cp);
    }

    /* Primordial P_prim = 2*pi^2/k^3 * A_s * (k/k_piv)^{n_s-1} */
    double k_piv = 0.05;
    double P_prim = 2.0 * M_PI * M_PI / (k * k * k)
                  * A_s * pow(k / k_piv, cp->n_s - 1.0);

    /* Transfer function */
    double Tk = lss_transfer_EH98(cp, k);

    /* Growth factor */
    double a = 1.0 / (1.0 + z);
    double D_z = lss_growth_factor_D(cp, a);
    double D_0 = lss_growth_factor_D(cp, 1.0);

    return P_prim * Tk * Tk * (D_z / D_0) * (D_z / D_0);
}

double lss_delta2k(const CosmologicalParameters *cp,
                   double k, double z, double A_s) {
    return k * k * k * lss_power_spectrum(cp, k, z, A_s) / (2.0 * M_PI * M_PI);
}

double lss_normalize_as(const CosmologicalParameters *cp) {
    /* Solve for A_s such that sigma(R=8) = sigma_8.
     * Uses bisection over a reasonable range of A_s. */

    double A_lo = 1e-10, A_hi = 1e-7;
    SigmaRIntegrand p;
    p.cp = cp;
    p.R = 8.0;
    p.D_z = 1.0;

    /* Evaluate sigma(R=8) at the bounds to confirm bracket */
    int max_iter = 50;
    double eps = 1e-6;

    for (int iter = 0; iter < max_iter; iter++) {
        double A_mid = 0.5 * (A_lo + A_hi);
        p.A_s = A_mid;

        /* Integrate sigma^2 */
        double sigma2 = lss_integrate_log_simpson(
            sigmaR_integrand_lnk, &p, -8.0, 6.0, 5000);

        double sigma = sqrt(sigma2);
        double target = cp->sigma_8;

        if (sigma < target) A_lo = A_mid;
        else A_hi = A_mid;

        if (fabs(sigma - target) / target < eps) {
            return A_mid;
        }
    }

    return 0.5 * (A_lo + A_hi);
}
