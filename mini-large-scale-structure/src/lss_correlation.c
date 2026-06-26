
/**
 * @file lss_correlation.c
 * @brief Correlation Functions, Galaxy Power Spectra, Comoving Distances,
 *        and Redshift-Space Distortions (Kaiser + Nonlinear).
 *
 * Reference:
 *   Peacock (1999) "Cosmological Physics", Ch. 16-17
 *   Dodelson & Schmidt (2020) "Modern Cosmology", Ch. 11
 *   Kaiser (1987) MNRAS 227, 1
 *   Hamilton (1992) ApJ 385, L5
 *   Peacock & Dodds (1994) MNRAS 267, 1020
 */

#include <math.h>
#include <stdio.h>
#include "../include/lss_core.h"
#include "../include/lss_halo.h"
#include "../include/lss_correlation.h"
#include "../include/lss_numerics.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* =========================================================================
 * L1: Two-Point Correlation Function xi(r)
 *
 * xi(r) = (1/2*pi^2) * integral_0^inf dk k^2 * P(k) * sin(k*r)/(k*r)
 *
 * Implemented as integral in log(k) with Simpson's rule.
 *
 * For very small or large r, P(k) is sharply peaked at k ~ 1/r,
 * so we integrate over a generous k-range.
 * ========================================================================= */

typedef struct {
    const CosmologicalParameters *cp;
    double z;
    double A_s;
    double r;
} XiIntegrandParams;

static double xi_integrand_lnk(double lnk, void *params) {
    XiIntegrandParams *p = (XiIntegrandParams*)params;
    double k = exp(lnk);
    double Pk = lss_power_spectrum(p->cp, k, p->z, p->A_s);
    double kr = k * p->r;
    double sinc;
    if (fabs(kr) < 1e-6) {
        sinc = 1.0 - kr*kr/6.0;
    } else {
        sinc = sin(kr) / kr;
    }
    /* dk = k d(lnk) => integrand = k^3 P(k) sinc(kr) / (2pi^2) */
    return k * k * k * Pk * sinc / (2.0 * M_PI * M_PI);
}

double lss_correlation_xi(const CosmologicalParameters *cp,
                          double r, double z, double A_s) {
    if (r <= 0.0) return 0.0;

    double A_s_use = A_s;
    if (A_s_use <= 0.0) {
        A_s_use = lss_primordial_amplitude_estimate(cp);
    }

    XiIntegrandParams p;
    p.cp = cp;
    p.z = z;
    p.A_s = A_s_use;
    p.r = r;

    /* k range: 1e-5/r to 1e3/r covers the main contribution */
    double k_min = 1e-5 / r;
    double k_max = 1e3 / r;
    double lnk_min = log(k_min);
    double lnk_max = log(k_max);

    return lss_integrate_log_simpson(xi_integrand_lnk, &p,
                                      lnk_min, lnk_max, 5000);
}

double lss_xi_powerlaw(double r, double r0, double gamma) {
    if (r <= 0.0 || r0 <= 0.0) return 0.0;
    return pow(r / r0, -gamma);
}

double lss_wp_projected(const CosmologicalParameters *cp,
                        double rp, double pi_max, double z, double A_s) {
    if (rp <= 0.0 || pi_max <= 0.0) return 0.0;

    /* Integrate xi(sqrt(r_p^2 + pi^2)) along LOS */
    int n_pi = 200;
    double dpi = pi_max / n_pi;
    double wp = 0.0;

    for (int i = 0; i < n_pi; i++) {
        double pi = (i + 0.5) * dpi;
        double r = sqrt(rp * rp + pi * pi);
        double xi_val = lss_correlation_xi(cp, r, z, A_s);
        wp += xi_val * dpi;
    }
    return 2.0 * wp;  /* symmetry: integral from -pi_max to +pi_max */
}

/* =========================================================================
 * L3: Angular Correlation Function via Limber's Equation
 *
 * w(theta) = integral dz n^2(z) * (dx/dz)^{-1} *
 *            integral dk k/(2pi) P(k,z) J_0(k * x(z) * theta)
 *
 * For simplicity, we use the small-angle approximation:
 * w(theta) ~ integral dz n^2(z) * (dx/dz)^{-1}
 *           * integral d(ln k) k^2 P(k,z) J_0(k * x(z) * theta) / (2pi^2)
 *
 * The Bessel J_0 is approximated with a polynomial.
 * ========================================================================= */

static double j0_approx(double x) {
    /* Bessel J_0 via polynomial approximation (Abramowitz & Stegun 9.4.1) */
    if (fabs(x) < 3.0) {
        double x2 = (x / 3.0) * (x / 3.0);
        return 1.0 - 2.2499997*x2 + 1.2656208*x2*x2
               - 0.3163866*x2*x2*x2 + 0.0444479*x2*x2*x2*x2
               - 0.0039444*x2*x2*x2*x2*x2 + 0.0002100*x2*x2*x2*x2*x2*x2;
    } else {
        double y = 3.0 / x;
        double theta0 = x - 0.78539816
            - 0.04166397*y + 0.00003954*y*y
            + 0.00262573*y*y*y - 0.00054125*y*y*y*y
            - 0.00029333*y*y*y*y*y + 0.00013558*y*y*y*y*y*y;
        double f0 = 0.79788456
            - 0.00000077*y - 0.00552740*y*y
            - 0.00009512*y*y*y + 0.00137237*y*y*y*y
            - 0.00072805*y*y*y*y*y + 0.00014476*y*y*y*y*y*y;
        return f0 * cos(theta0) / sqrt(x);
    }
}

static double ang_integrand_lnk(double lnk, void *params);

typedef struct {
    const CosmologicalParameters *cp;
    double z;
    double A_s;
    double k_perp;
} AngIntegrandParams;

static double ang_integrand_lnk(double lnk, void *params) {
    AngIntegrandParams *p = (AngIntegrandParams*)params;
    double k = exp(lnk);
    double Pk = lss_power_spectrum(p->cp, k, p->z, p->A_s);
    return k * k * Pk * j0_approx(k * p->k_perp) / (2.0 * M_PI);
}

double lss_angular_correlation(const CosmologicalParameters *cp,
                                double theta, double z_mean,
                                double sigma_z, double A_s) {
    if (theta <= 0.0) return 0.0;

    double A_s_use = A_s;
    if (A_s_use <= 0.0) {
        A_s_use = lss_primordial_amplitude_estimate(cp);
    }

    /* Integrate over redshift with Gaussian n(z) */
    (void)z_mean; /* used in Gaussian n(z) integration */
    int n_z = 100;
    double z_min = z_mean - 3.0 * sigma_z;
    double z_max = z_mean + 3.0 * sigma_z;
    if (z_min < 0.0) z_min = 0.0;
    double dz = (z_max - z_min) / n_z;

    double w_theta = 0.0;

    for (int i = 0; i < n_z; i++) {
        double zi = z_min + (i + 0.5) * dz;
        double chi_z = lss_comoving_distance(cp, zi);
        if (chi_z <= 0.0) continue;

        /* Gaussian n(z) */
        double nz = exp(-0.5 * (zi - z_mean) * (zi - z_mean)
                         / (sigma_z * sigma_z))
                  / (sigma_z * sqrt(2.0 * M_PI));

        /* dchi/dz = c / (H0 * E(z)) */
        double a = 1.0 / (1.0 + zi);
        double dchi_dz = 2997.92458 / cp->h / lss_efunc(cp, a);

        AngIntegrandParams ap;
        ap.cp = cp;
        ap.z = zi;
        ap.A_s = A_s_use;
        ap.k_perp = chi_z * theta;

        double k_int = lss_integrate_log_simpson(
            ang_integrand_lnk, &ap, -10.0, 8.0, 2000);

        w_theta += nz * nz * k_int / dchi_dz * dz;
    }

    return w_theta;
}

/* =========================================================================
 * L2: Comoving Distances
 *
 * chi(z) = (c/H_0) * integral_0^z dz' / E(z')
 *
 * Hogg (1999) astro-ph/9905116
 *
 * c/H_0 = 2997.92458 / h  [Mpc]
 *
 * For flat LCDM: transverse comoving distance D_M = chi.
 * D_A = D_M / (1+z),  D_L = (1+z) * D_M.
 *
 * Volume element: dV_c/(dz dOmega) = chi^2 * (c/H_0) / E(z)
 * ========================================================================= */

typedef struct {
    const CosmologicalParameters *cp;
} DistIntegrandParams;

static double dist_integrand(double zp, void *params) {
    const CosmologicalParameters *cp = ((DistIntegrandParams*)params)->cp;
    double a = 1.0 / (1.0 + zp);
    return 1.0 / lss_efunc(cp, a);
}

double lss_comoving_distance(const CosmologicalParameters *cp, double z) {
    if (z <= 0.0) return 0.0;
    double dh = 2997.92458 / cp->h;  /* c/H_0 in Mpc */
    DistIntegrandParams dp;
    dp.cp = cp;
    return dh * lss_integrate_simpson_fixed(dist_integrand, &dp,
                                             0.0, z, 2000);
}

double lss_comoving_volume_element(const CosmologicalParameters *cp, double z) {
    double chi = lss_comoving_distance(cp, z);
    double dh = 2997.92458 / cp->h;
    double a = 1.0 / (1.0 + z);
    double E = lss_efunc(cp, a);
    return chi * chi * dh / E;  /* Mpc^3 h^{-3} sr^{-1} */
}

double lss_angular_diameter_distance(const CosmologicalParameters *cp, double z) {
    return lss_comoving_distance(cp, z) / (1.0 + z);
}

double lss_luminosity_distance(const CosmologicalParameters *cp, double z) {
    return lss_comoving_distance(cp, z) * (1.0 + z);
}

/* =========================================================================
 * L3: Galaxy Power Spectrum with Bias
 *
 * P_gg(k) = b^2 * P_mm(k)
 * P_gm(k) = b * r_cc * P_mm(k)
 *
 * The effective bias is the HOD-weighted average:
 * b_eff = integral dM (dn/dM) * b(M) * <N>(M) / n_gal
 * n_gal = integral dM (dn/dM) * <N>(M)
 * ========================================================================= */

double lss_galaxy_power_spectrum(const CosmologicalParameters *cp,
                                  double k, double z, double A_s, double b) {
    return b * b * lss_power_spectrum(cp, k, z, A_s);
}

double lss_cross_power_spectrum(const CosmologicalParameters *cp,
                                 double k, double z, double A_s,
                                 double b, double r_cc) {
    return b * r_cc * lss_power_spectrum(cp, k, z, A_s);
}

double lss_effective_bias(const CosmologicalParameters *cp,
                          double z, double A_s,
                          double M_min, double sigma_logM,
                          double M0, double M1, double alpha) {
    /* Integrate over mass range */
    double logM_min = 10.0;
    double logM_max = 16.0;
    int nM = 200;
    double dlogM = (logM_max - logM_min) / nM;

    double num = 0.0;  /* integral b(M) * dn/dM * <N>(M) dM */
    double den = 0.0;  /* integral dn/dM * <N>(M) dM */

    double A_s_use = A_s;
    if (A_s_use <= 0.0) {
        A_s_use = lss_primordial_amplitude_estimate(cp);
    }

    for (int i = 0; i < nM; i++) {
        double logM = logM_min + (i + 0.5) * dlogM;
        double M = pow(10.0, logM);

        double dndM = lss_mass_function_ST(cp, M, z, A_s_use);
        double b_M = lss_bias_ST(cp, M, A_s_use);
        double Ncen = lss_hod_Ncen(M, M_min, sigma_logM);
        double Nsat = lss_hod_Nsat(M, M0, M1, alpha);
        double Ntot = Ncen * (1.0 + Nsat);

        double dM = M * log(10.0) * dlogM;
        num += b_M * dndM * Ntot * dM;
        den += dndM * Ntot * dM;
    }

    if (den < 1e-60) return 0.0;
    return num / den;
}

/* =========================================================================
 * L4: Redshift-Space Distortions — Kaiser Effect
 *
 * Linear RSD (Kaiser 1987):
 *   P_s(k, mu) = (1 + beta*mu^2)^2 * P_r(k)
 *
 * Multipole expansion using Legendre polynomials:
 *
 *   P_l(k) = (2l+1)/2 * integral_{-1}^{1} dmu P_s(k,mu) * L_l(mu)
 *
 * L_0 = 1, L_2 = (3*mu^2-1)/2, L_4 = (35*mu^4 - 30*mu^2 + 3)/8
 *
 * Monopole:  P_0 = (1 + 2*beta/3 + beta^2/5) * P_r
 * Quadrupole: P_2 = (4*beta/3 + 4*beta^2/7) * P_r
 * Hexadecapole: P_4 = (8*beta^2/35) * P_r
 * ========================================================================= */

double lss_rsd_power_spectrum(const CosmologicalParameters *cp,
                               double k, double mu, double z,
                               double A_s, double beta) {
    double Pr = lss_power_spectrum(cp, k, z, A_s);
    double factor = 1.0 + beta * mu * mu;
    return factor * factor * Pr;
}

double lss_rsd_monopole(const CosmologicalParameters *cp,
                         double k, double z, double A_s, double beta) {
    double Pr = lss_power_spectrum(cp, k, z, A_s);
    return (1.0 + 2.0*beta/3.0 + beta*beta/5.0) * Pr;
}

double lss_rsd_quadrupole(const CosmologicalParameters *cp,
                           double k, double z, double A_s, double beta) {
    double Pr = lss_power_spectrum(cp, k, z, A_s);
    return (4.0*beta/3.0 + 4.0*beta*beta/7.0) * Pr;
}

double lss_rsd_hexadecapole(const CosmologicalParameters *cp,
                             double k, double z, double A_s, double beta) {
    double Pr = lss_power_spectrum(cp, k, z, A_s);
    return (8.0*beta*beta/35.0) * Pr;
}

/* =========================================================================
 * L8: Nonlinear RSD Models
 *
 * Gaussian dispersion model:
 *   P_s(k,mu) = (1+beta*mu^2)^2 * P_r(k) * exp(-k^2*mu^2*sigma_v^2/2)
 *
 * where sigma_v is the pairwise velocity dispersion in km/s,
 * converted to Mpc/h using sigma_v_Mpc = sigma_v_phys / (100h * E(z)).
 *
 * Lorentzian (exponential) damping:
 *   D(k,mu) = 1 / (1 + k^2*mu^2*sigma_v^2/2)
 *
 * This provides a better fit to N-body simulations on small scales
 * since the pairwise velocity distribution has exponential wings.
 * ========================================================================= */

double lss_rsd_dispersion_model(const CosmologicalParameters *cp,
                                 double k, double mu, double z,
                                 double A_s, double beta, double sigma_v) {
    double Pr = lss_power_spectrum(cp, k, z, A_s);
    double factor = 1.0 + beta * mu * mu;
    double a = 1.0 / (1.0 + z);
    double H_z = 100.0 * cp->h * lss_efunc(cp, a);  /* km/s/Mpc */
    double sigma_v_Mpc = sigma_v / H_z;  /* convert km/s -> Mpc/h */
    double damping = exp(-0.5 * k * k * mu * mu * sigma_v_Mpc * sigma_v_Mpc);
    return factor * factor * Pr * damping;
}

double lss_rsd_lorentzian_model(const CosmologicalParameters *cp,
                                 double k, double mu, double z,
                                 double A_s, double beta, double sigma_v) {
    double Pr = lss_power_spectrum(cp, k, z, A_s);
    double factor = 1.0 + beta * mu * mu;
    double a = 1.0 / (1.0 + z);
    double H_z = 100.0 * cp->h * lss_efunc(cp, a);
    double sigma_v_Mpc = sigma_v / H_z;
    double k2mu2 = k * k * mu * mu;
    double damping = 1.0 / (1.0 + 0.5 * k2mu2 * sigma_v_Mpc * sigma_v_Mpc);
    return factor * factor * Pr * damping;
}
