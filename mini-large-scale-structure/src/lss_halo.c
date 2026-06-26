
/**
 * @file lss_halo.c
 * @brief Halo Model: Virial Radii, Mass Functions (Press-Schechter,
 *        Sheth-Tormen, Tinker), Halo Bias, Concentration-Mass Relation,
 *        and Halo Occupation Distribution.
 *
 * Reference:
 *   Press & Schechter (1974) ApJ 187, 425
 *   Sheth & Tormen (1999) MNRAS 308, 119
 *   Tinker+ (2008) ApJ 688, 709
 *   Tinker+ (2010) ApJ 724, 878
 *   Mo & White (1996) MNRAS 282, 347
 *   Bryan & Norman (1998) ApJ 495, 80
 *   Duffy+ (2008) MNRAS 390, L64
 */

#include <math.h>
#include "../include/lss_core.h"
#include "../include/lss_halo.h"
#include "../include/lss_numerics.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* =========================================================================
 * L1: Virial Overdensity and Halo Radii
 *
 * In a flat LCDM universe, the virial overdensity relative to
 * the mean matter density is given by Bryan & Norman (1998):
 *
 *   Delta_vir = 18*pi^2 + 82*x - 39*x^2
 *   where x = Omega_m(z) - 1
 *
 * For EdS (Omega_m = 1): Delta_vir = 18*pi^2 ~ 178
 * For LCDM at z=0: Delta_vir ~ 330-370 depending on Omega_m.
 *
 * The virial radius encloses a mean density of Delta_vir * rho_mean:
 *
 *   r_vir = [3*M / (4*pi * Delta_vir * rho_crit(z) * Omega_m(z))]^{1/3}
 *
 * Critical density:
 *   rho_crit(z) = 3*H^2(z) / (8*pi*G)
 *               = 2.7755e11 * h^2 * E^2(z)  [M_sun Mpc^{-3}]
 * ========================================================================= */

double lss_virial_overdensity(double Omega_m_z) {
    double x = Omega_m_z - 1.0;
    double Delta = 18.0 * M_PI * M_PI + 82.0 * x - 39.0 * x * x;
    if (Delta < 60.0) Delta = 60.0;  /* floor for extreme cosmologies */
    return Delta;
}

double lss_critical_density(const CosmologicalParameters *cp, double z) {
    double a = 1.0 / (1.0 + z);
    double E = lss_efunc(cp, a);
    /* 3*H0^2/(8*pi*G) in M_sun/Mpc^3 with H0 = 100 h km/s/Mpc */
    double rho_crit_0 = 2.77536627e11 * cp->h * cp->h;  /* M_sun Mpc^{-3} */
    return rho_crit_0 * E * E;
}

double lss_mean_matter_density(const CosmologicalParameters *cp, double z) {
    double rho_crit_0 = 2.77536627e11 * cp->h * cp->h;
    return cp->Omega_m * rho_crit_0 * (1.0 + z) * (1.0 + z) * (1.0 + z);
}

double lss_virial_radius(const CosmologicalParameters *cp, double M, double z) {
    if (M <= 0.0) return 0.0;
    double a = 1.0 / (1.0 + z);
    double Omega_m_z = cp->Omega_m / (a * a * a)
                     / (lss_efunc(cp, a) * lss_efunc(cp, a));
    double Delta_vir = lss_virial_overdensity(Omega_m_z);
    double rho_m_z = lss_mean_matter_density(cp, z);
    double r3 = (3.0 * M) / (4.0 * M_PI * Delta_vir * rho_m_z);
    return pow(r3, 1.0 / 3.0);
}

/* =========================================================================
 * L3: Window Functions
 *
 * Top-hat in Fourier space:
 *   W_tilde(x) = 3 * (sin(x) - x*cos(x)) / x^3
 *
 * For x -> 0: W_tilde(0) = 1  (by Taylor expansion).
 *
 * Gaussian:
 *   W_G(kR) = exp(-k^2 * R^2 / 2)
 * ========================================================================= */

double lss_tophat_window(double x) {
    if (fabs(x) < 1e-6) {
        /* Taylor: W(x) = 1 - x^2/10 + O(x^4) */
        double x2 = x * x;
        return 1.0 - x2 / 10.0 + x2 * x2 / 280.0;
    }
    return 3.0 * (sin(x) - x * cos(x)) / (x * x * x);
}

double lss_gaussian_window(double kR) {
    return exp(-0.5 * kR * kR);
}

/* =========================================================================
 * L3: Mass Variance sigma(M)
 *
 * sigma^2(M) = (1/2pi^2) * integral_0^inf dk k^2 P(k) |W(kR)|^2
 *
 * where R = [3M/(4*pi*bar_rho_m)]^{1/3}
 *
 * Integration is performed in ln(k) space with Simpson's rule
 * over k_min = 1e-4 Mpc^{-1} to k_max = 1e3 Mpc^{-1}.
 * ========================================================================= */

typedef struct {
    const CosmologicalParameters *cp;
    double A_s;
    double R;
    double z;
} SigmaIntegrandParams;

static double sigma_integrand_lnk(double lnk, void *params) {
    SigmaIntegrandParams *p = (SigmaIntegrandParams*)params;
    double k = exp(lnk);
    double Pk = lss_power_spectrum(p->cp, k, p->z, p->A_s);
    double x = k * p->R;
    double W = lss_tophat_window(x);
    /* dk/k = d(lnk) -- already accounted: integrand = k^3*P(k)*W^2/(2pi^2) */
    return k * k * k * Pk * W * W / (2.0 * M_PI * M_PI);
}

double lss_sigma_M(const CosmologicalParameters *cp, double M, double A_s) {
    if (M <= 0.0) return 0.0;

    double rho_m = cp->Omega_m * 2.77536627e11 * cp->h * cp->h;
    double R = pow(3.0 * M / (4.0 * M_PI * rho_m), 1.0 / 3.0);

    double A_s_use = A_s;
    if (A_s_use <= 0.0) {
        A_s_use = lss_primordial_amplitude_estimate(cp);
    }

    SigmaIntegrandParams p;
    p.cp = cp;
    p.A_s = A_s_use;
    p.R = R;
    p.z = 0.0;

    double sigma2 = lss_integrate_log_simpson(
        sigma_integrand_lnk, &p, -10.0, 8.0, 5000);

    if (sigma2 < 0.0) sigma2 = 0.0;
    return sqrt(sigma2);
}

double lss_sigma_8_measured(const CosmologicalParameters *cp, double A_s) {
    double rho_m = cp->Omega_m * 2.77536627e11 * cp->h * cp->h;
    double M8 = (4.0 * M_PI / 3.0) * rho_m * 8.0 * 8.0 * 8.0;  /* M_sun/h */
    return lss_sigma_M(cp, M8, A_s);
}

double lss_dlnsigma_dlnM(const CosmologicalParameters *cp, double M, double A_s) {
    /* Central finite difference in ln(M) */
    double dlnM = 0.01;
    double M_plus = M * exp(dlnM);
    double M_minus = M * exp(-dlnM);
    double sigma_plus = lss_sigma_M(cp, M_plus, A_s);
    double sigma_minus = lss_sigma_M(cp, M_minus, A_s);
    double sigma = lss_sigma_M(cp, M, A_s);
    if (sigma < 1e-30) return 0.0;
    return (log(sigma_plus) - log(sigma_minus)) / (2.0 * dlnM);
}

/* =========================================================================
 * L4/L6: Press-Schechter Mass Function
 *
 *   dn/dM = sqrt(2/pi) * (bar_rho_m / M^2) * (delta_c / sigma) *
 *           |d ln sigma / d ln M| * exp(-delta_c^2 / (2*sigma^2))
 *
 * where delta_c = 1.686 is the critical linear overdensity for
 * spherical collapse.
 *
 * The collapse threshold has a weak cosmology dependence
 * (approximately 1.686 for most cosmologies).
 * ========================================================================= */

double lss_multiplicity_PS(double nu) {
    /* f(nu) = nu * sqrt(2/pi) * exp(-nu/2), valid for Press-Schechter.
     * In the nu*f(nu) convention: nu*f(nu) = nu * sqrt(2*nu/pi) * exp(-nu/2) */
    if (nu <= 0.0) return 0.0;
    return nu * sqrt(2.0 * nu / M_PI) * exp(-0.5 * nu);
}

double lss_mass_function_PS(const CosmologicalParameters *cp,
                            double M, double z, double A_s) {
    if (M <= 0.0) return 0.0;
    double sigma = lss_sigma_M(cp, M, A_s);
    if (sigma < 1e-30) return 0.0;

    /* Cosmology-dependent delta_c (Kitayama & Suto 1996):
     * delta_c ~ 1.686 * [Omega_m(z)]^{0.0055} for LCDM -- very weak */
    double a = 1.0 / (1.0 + z);
    double Omega_m_z = cp->Omega_m / (a * a * a)
                     / (lss_efunc(cp, a) * lss_efunc(cp, a));
    double delta_c = 1.686 * pow(Omega_m_z, 0.0055);

    double rho_m = lss_mean_matter_density(cp, z);
    double dlns_dlnM = fabs(lss_dlnsigma_dlnM(cp, M, A_s));
    double dn_dM = sqrt(2.0 / M_PI) * (rho_m / (M * M))
                 * (delta_c / sigma) * dlns_dlnM
                 * exp(-0.5 * delta_c * delta_c / (sigma * sigma));

    return dn_dM;
}

/* =========================================================================
 * L6: Sheth-Tormen Mass Function (ellipsoidal collapse)
 *
 * Based on fitting to N-body simulations:
 *
 *   nu*f(nu) = A * sqrt(2*a*nu/pi) * [1 + (a*nu)^{-p}] * exp(-a*nu/2)
 *
 * where A=0.3222, a=0.707, p=0.3 (Sheth & Tormen 1999).
 * The normalization A is chosen so that integral f(nu) dnu = 1.
 *
 * dn/dM = (rho_bar / M) * nu * f(nu) * d ln nu / d ln M
 *       = -(rho_bar / M) * nu * f(nu) * d ln sigma / d ln M
 * ========================================================================= */

double lss_multiplicity_ST(double nu) {
    if (nu <= 0.0) return 0.0;
    double a = 0.707;
    double p = 0.3;
    double A = 0.3222;
    double anu = a * nu;
    double factor = 1.0 + pow(anu, -p);
    return A * sqrt(2.0 * anu / M_PI) * factor * exp(-0.5 * anu);
}

double lss_mass_function_ST(const CosmologicalParameters *cp,
                            double M, double z, double A_s) {
    if (M <= 0.0) return 0.0;
    double sigma = lss_sigma_M(cp, M, A_s);
    if (sigma < 1e-30) return 0.0;

    double a = 1.0 / (1.0 + z);
    double Omega_m_z = cp->Omega_m / (a * a * a)
                     / (lss_efunc(cp, a) * lss_efunc(cp, a));
    double delta_c = 1.686 * pow(Omega_m_z, 0.0055);

    double nu = delta_c * delta_c / (sigma * sigma);  /* nu = (delta_c/sigma)^2 */
    double nu_f_nu = lss_multiplicity_ST(nu);

    double rho_m = lss_mean_matter_density(cp, z);
    double dlns_dlnM = fabs(lss_dlnsigma_dlnM(cp, M, A_s));

    return (rho_m / M) * nu_f_nu * dlns_dlnM / M;
}

/* =========================================================================
 * L6: Tinker+ (2008) Mass Function
 *
 * N-body calibrated mass function with redshift-dependent parameters.
 * dn/dM = f(sigma) * rho_bar / M * d ln sigma^{-1} / dM
 *
 * where f(sigma) = A * [(sigma/b)^{-a} + 1] * exp(-c/sigma^2)
 * and A, a, b, c are functions of Delta and redshift.
 *
 * For Delta=200 relative to mean:
 * A(z) = A0 * (1+z)^{-0.14}
 * a(z) = a0 * (1+z)^{-0.06}
 * b(z) = b0 * (1+z)^{-alpha}
 * c(z) = c0
 *
 * Tinker+ (2008) Table 2 parameters for Delta=200:
 * A0=0.186, a0=1.47, b0=2.57, c0=1.19
 * ========================================================================= */

double lss_mass_function_Tinker(const CosmologicalParameters *cp,
                                 double M, double z, double A_s, double Delta) {
    if (M <= 0.0) return 0.0;
    double sigma = lss_sigma_M(cp, M, A_s);
    if (sigma < 1e-30) return 0.0;

    /* Tinker+ (2008) parameters for Delta=200 (mean) */
    double A0 = 0.186, a0 = 1.47, b0 = 2.57, c0 = 1.19;
    double alpha = 0.0;

    /* Adjust for different Delta (approximate from Tinker+ Table 2) */
    if (fabs(Delta - 500.0) < 10.0) {
        A0 = 0.194; a0 = 1.59; b0 = 2.16; c0 = 1.27;
    } else if (fabs(Delta - 2500.0) < 10.0) {
        A0 = 0.218; a0 = 1.81; b0 = 1.69; c0 = 1.39;
    }

    double A = A0 * pow(1.0 + z, -0.14);
    double ap = a0 * pow(1.0 + z, -0.06);
    double bp = b0 * pow(1.0 + z, -alpha);
    double c_param = c0;

    double f_sigma = A * (pow(sigma / bp, -ap) + 1.0)
                   * exp(-c_param / (sigma * sigma));

    double rho_m = lss_mean_matter_density(cp, z);
    double dlns_dlnM = fabs(lss_dlnsigma_dlnM(cp, M, A_s));

    return f_sigma * (rho_m / M) * dlns_dlnM / M;
}

/* =========================================================================
 * L2/L6: Halo Bias
 *
 * Press-Schechter (peak-background split; Mo & White 1996):
 *   b_PS(M) = 1 + (nu^2 - 1) / delta_c
 *   where nu = delta_c / sigma(M)
 *
 * Sheth-Tormen (1999) ellipsoidal collapse bias:
 *   b_ST(M) = 1 + (a*nu - 1)/delta_c + 2*p/(delta_c * (1 + (a*nu)^p))
 *   where nu = (delta_c/sigma)^2
 *
 * Tinker+ (2010) N-body calibrated bias:
 *   b(nu) = 1 - A * nu^a / (nu^a + delta_c^a) + B * nu^b + C * nu^c
 *
 * For Delta=200: A=1.0, a=0.132, B=0.183, b=1.5, C=0.265, c=2.4
 * (Tinker+ 2010, Table 2)
 * ========================================================================= */

double lss_bias_PS(const CosmologicalParameters *cp, double M, double A_s) {
    double sigma = lss_sigma_M(cp, M, A_s);
    if (sigma < 1e-30) return 1.0;
    double delta_c = 1.686;
    double nu = delta_c / sigma;
    return 1.0 + (nu * nu - 1.0) / delta_c;
}

double lss_bias_ST(const CosmologicalParameters *cp, double M, double A_s) {
    double sigma = lss_sigma_M(cp, M, A_s);
    if (sigma < 1e-30) return 1.0;
    double delta_c = 1.686;
    double a = 0.707;
    double p = 0.3;
    double nu = delta_c * delta_c / (sigma * sigma);  /* nu = (delta_c/sigma)^2 */
    double anu = a * nu;

    return 1.0 + (a * nu - 1.0) / delta_c
               + 2.0 * p / (delta_c * (1.0 + pow(anu, p)));
}

double lss_bias_Tinker(const CosmologicalParameters *cp,
                       double M, double z, double A_s, double Delta) {
    (void)z;
    double sigma = lss_sigma_M(cp, M, A_s);
    if (sigma < 1e-30) return 1.0;

    double delta_c = 1.686;
    double nu = delta_c / sigma;

    /* Tinker+ (2010) fitting parameters, Table 2 for Delta=200 */
    double y = log10(Delta);
    double A = 1.0 + 0.24 * y * exp(-pow(4.0 / y, 4));
    double a = 0.44 * y - 0.88;
    double B = 0.183;
    double b = 1.5;
    double C = 0.019 + 0.107 * y + 0.19 * exp(-pow(4.0 / y, 4));
    double c = 2.4;

    double nu_a = pow(nu, a);
    double nu_b = pow(nu, b);
    double nu_c = pow(nu, c);

    return 1.0 - A * nu_a / (nu_a + pow(delta_c, a))
               + B * nu_b + C * nu_c;
}

/* =========================================================================
 * L3: Halo Concentration-Mass Relation
 *
 * Duffy+ (2008) calibration for relaxed halos:
 *   c(M, z) = A * (M / M_piv)^B * (1+z)^C
 *
 * Full sample: A=5.71, B=-0.084, C=-0.47
 * Relaxed: A=6.71, B=-0.091, C=-0.44
 * M_piv = 2e12 h^{-1} M_sun
 *
 * NFW characteristic density:
 *   rho_s = M / [4*pi * r_s^3 * f(c)]
 *   where f(c) = ln(1+c) - c/(1+c)
 *   and r_s = r_vir / c
 * ========================================================================= */

double lss_concentration_Duffy(const CosmologicalParameters *cp,
                                double M, double z) {
    (void)cp;
    double M_piv = 2.0e12;  /* M_sun h^{-1} */
    double A = 5.71;
    double B = -0.084;
    double C = -0.47;
    return A * pow(M / M_piv, B) * pow(1.0 + z, C);
}

double lss_nfw_rho_s(const CosmologicalParameters *cp,
                     double M, double z) {
    double c = lss_concentration_Duffy(cp, M, z);
    double r_vir = lss_virial_radius(cp, M, z);
    if (r_vir <= 0.0 || c <= 0.0) return 0.0;
    double r_s = r_vir / c;
    double fc = log(1.0 + c) - c / (1.0 + c);
    if (fc <= 0.0) return 0.0;
    return M / (4.0 * M_PI * r_s * r_s * r_s * fc);
}

/* =========================================================================
 * L7: Halo Occupation Distribution (HOD)
 *
 * Mean central occupation:
 *   <N_cen>(M) = 0.5 * [1 + erf((log10(M) - log10(M_min)) / sigma_logM)]
 *
 * This is a softened step function: halos above M_min host
 * one central galaxy with increasing probability.
 *
 * Mean satellite occupation:
 *   <N_sat>(M) = ((M - M0) / M1)^alpha    for M > M0
 *               = 0                        otherwise
 *
 * Total: <N>(M) = <N_cen>(M) * (1 + <N_sat>(M))
 * (satellites only exist in halos with a central)
 * ========================================================================= */

double lss_hod_Ncen(double M, double M_min, double sigma_logM) {
    if (M <= 0.0 || M_min <= 0.0) return 0.0;
    double x = (log10(M) - log10(M_min)) / sigma_logM;
    return 0.5 * (1.0 + erf(x));
}

double lss_hod_Nsat(double M, double M0, double M1, double alpha) {
    if (M <= M0 || M1 <= 0.0) return 0.0;
    return pow((M - M0) / M1, alpha);
}
