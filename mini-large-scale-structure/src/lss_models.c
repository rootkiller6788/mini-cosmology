
/**
 * @file lss_models.c
 * @brief Extended Cosmological Models: Cosmic Time, Distances,
 *        BAO Scale, Growth Index, Alcock-Paczynski Test.
 *
 * Reference:
 *   Dodelson & Schmidt (2020), Ch. 2
 *   Hogg (1999) astro-ph/9905116
 *   Eisenstein & Hu (1998) ApJ 496, 605
 *   Linder (2005) PRD 72, 043529
 *   Alcock & Paczynski (1979) Nature 281, 358
 */

#include <math.h>
#include "../include/lss_core.h"
#include "../include/lss_models.h"
#include "../include/lss_correlation.h"
#include "../include/lss_numerics.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* =========================================================================
 * L1: Cosmic Time and Age
 *
 * t(a) = (1/H_0) * integral_0^a da' / (a' * E(a'))
 *
 * With H_0 = 100 h km/s/Mpc, the Hubble time is:
 * t_H = 1/H_0 = 9.7776e9 / h years
 * (using 1 Mpc / (1 km/s) = 9.7776e9 years)
 *
 * So t(a) = (9.7776 / h) * integral_0^a da'/(a'*E(a'))  [Gyr]
 *
 * Age of universe: t_0 = t(a=1)
 * Lookback time: t_L(z) = t_0 - t(a=1/(1+z))
 * ========================================================================= */

typedef struct {
    const CosmologicalParameters *cp;
} TimeIntegrandParams;

static double time_integrand(double ap, void *params) {
    const CosmologicalParameters *cp = ((TimeIntegrandParams*)params)->cp;
    double E = lss_efunc(cp, ap);
    if (E <= 0.0) return 0.0;
    return 1.0 / (ap * E);
}

double lss_cosmic_time(const CosmologicalParameters *cp, double a) {
    if (a <= 0.0) return 0.0;
    if (a > 1.0) a = 1.0;

    TimeIntegrandParams tp;
    tp.cp = cp;

    double a_min = 1e-8;  /* effectively the Big Bang */
    double integral = lss_integrate_simpson_fixed(
        time_integrand, &tp, a_min, a, 2000);

    double t_Hubble_Gyr = 9.7776 / cp->h;  /* Hubble time in Gyr */
    return t_Hubble_Gyr * integral;
}

double lss_age_of_universe(const CosmologicalParameters *cp) {
    return lss_cosmic_time(cp, 1.0);
}

double lss_lookback_time(const CosmologicalParameters *cp, double z) {
    double t0 = lss_age_of_universe(cp);
    double a = 1.0 / (1.0 + z);
    double tz = lss_cosmic_time(cp, a);
    return t0 - tz;
}

/* =========================================================================
 * L1: Redshift-Distance Relations
 *
 * Transverse comoving distance for general curvature:
 *
 * For Omega_k = 0: D_M = chi(z)  (comoving line-of-sight)
 * For Omega_k > 0: D_M = (c/H_0) * sin(sqrt(Omega_k) * E_chi) / sqrt(Omega_k)
 * For Omega_k < 0: D_M = (c/H_0) * sinh(sqrt(|Omega_k|) * E_chi) / sqrt(|Omega_k|)
 *
 * where E_chi = (H_0/c) * chi(z)
 *
 * Distance modulus:
 *   mu = 5 * log10(D_L / 10pc) = 5 * log10(D_L / Mpc) + 25
 *   (since 1 Mpc = 10^6 pc, so 10 pc = 10^{-5} Mpc)
 * ========================================================================= */

double lss_transverse_comoving_distance(const CosmologicalParameters *cp,
                                         double z) {
    double chi = lss_comoving_distance(cp, z);
    double Omega_k = 1.0 - cp->Omega_m - cp->Omega_r - cp->Omega_L;
    double dh = 2997.92458 / cp->h;

    if (fabs(Omega_k) < 1e-8) {
        return chi;
    }

    double sqrt_k = sqrt(fabs(Omega_k));
    double E_chi = chi / dh;

    if (Omega_k > 0.0) {
        /* Closed universe */
        return dh * sin(sqrt_k * E_chi) / sqrt_k;
    } else {
        /* Open universe */
        return dh * sinh(sqrt_k * E_chi) / sqrt_k;
    }
}

double lss_distance_modulus(const CosmologicalParameters *cp, double z) {
    double D_L = lss_transverse_comoving_distance(cp, z) * (1.0 + z);
    if (D_L <= 0.0) return 0.0;
    return 5.0 * log10(D_L) + 25.0;  /* D_L in Mpc, mu = 5log10(D_L/10pc) */
}

/* =========================================================================
 * L2: Cosmic Inventory — Time-Dependent Density Parameters
 *
 * Omega_m(a) = Omega_m * a^{-3} / E^2(a)
 * Omega_L(a) = Omega_L * a^{-3(1+w)} / E^2(a)
 * Omega_r(a) = Omega_r * a^{-4} / E^2(a)
 *
 * Equality redshifts:
 *   z_eq = Omega_m / Omega_r - 1     (matter-radiation)
 *   z_acc ~ [2 Omega_L / Omega_m]^{1/3} - 1  (matter-DE, approximate)
 * ========================================================================= */

double lss_Omega_m_at_a(const CosmologicalParameters *cp, double a) {
    double E2 = lss_efunc(cp, a);
    E2 *= E2;
    return cp->Omega_m / (a * a * a) / E2;
}

double lss_Omega_L_at_a(const CosmologicalParameters *cp, double a) {
    double E2 = lss_efunc(cp, a);
    E2 *= E2;
    return cp->Omega_L * pow(a, -3.0 * (1.0 + cp->w)) / E2;
}

double lss_compute_Omega_r(double T_cmb, double N_eff, double h) {
    /* Radiation density parameter.
     *
     * Photon energy density (Stefan-Boltzmann):
     *   rho_gamma = a_rad * T_cmb^4
     *   a_rad = pi^2 k_B^4 / (15 hbar^3 c^3) = 7.5657e-16 J m^{-3} K^{-4}
     *
     * Neutrino energy density (for T_nu = (4/11)^{1/3} T_cmb):
     *   rho_nu = N_eff * (7/8) * (4/11)^{4/3} * rho_gamma
     *
     * Omega_r = (rho_gamma + rho_nu) / rho_crit
     *
     * For T_cmb = 2.7255 K, h=0.6736: Omega_r ~ 9.2e-5
     *
     * Simplified formula calibrated to CLASS/CAMB output:
     *   Omega_r h^2 = 4.15e-5 * (T_cmb/2.7255)^4 * [1 + N_eff*0.2271]
     */
    double theta = T_cmb / 2.7255;
    double theta4 = theta * theta * theta * theta;
    double omega_r_h2 = 4.15e-5 * theta4 * (1.0 + N_eff * 0.2271);
    return omega_r_h2 / (h * h);
}

double lss_z_eq(const CosmologicalParameters *cp) {
    return cp->Omega_m / cp->Omega_r - 1.0;
}

double lss_z_acc(const CosmologicalParameters *cp) {
    /* Matter-Lambda equality (onset of cosmic acceleration)
     *
     * The deceleration parameter q(z) = Omega_m(z)/2 - Omega_L(z) = 0
     * For w=-1: z_acc = (2*Omega_L/Omega_m)^{1/3} - 1 */
    if (cp->Omega_m <= 0.0) return 0.0;
    return pow(2.0 * cp->Omega_L / cp->Omega_m, 1.0 / 3.0) - 1.0;
}

/* =========================================================================
 * L3: Baryon Acoustic Oscillation Scale
 *
 * Sound horizon at drag epoch (Eisenstein & Hu 1998 Eq. 4):
 *
 *   r_drag = (c/H_0) * integral_{z_drag}^{inf} c_s(z) dz / E(z)
 *
 * where c_s(z) = c / sqrt(3 * (1 + 3*rho_b/(4*rho_gamma)))
 *              = c / sqrt(3 * (1 + 3*Omega_b/(4*Omega_gamma) * a))
 *
 * EH98 fitting formula for z_drag:
 *   z_drag = 1291 * (Omega_m h^2)^{0.251} / (1 + 0.659*(Omega_m h^2)^{0.828})
 *            * (1 + b1 * (Omega_b h^2)^{b2})
 *   b1 = 0.313*(Omega_m h^2)^{-0.419}*[1+0.607*(Omega_m h^2)^{0.674}]
 *   b2 = 0.238*(Omega_m h^2)^{0.223}
 *
 * Fitting formula for r_drag (EH98 Eq. 6, simplified):
 *   r_drag ~ 44.5 * ln(9.83/Omega_m/h^2) / sqrt(1+10*Omega_b^{0.75})  Mpc
 *
 * The BAO dilation parameter:
 *   alpha = (D_V(z) / r_drag) / (D_V(z)/r_drag)_fiducial
 *
 * D_V(z) = [z * D_M(z)^2 * D_H(z)]^{1/3}
 * D_H(z) = c / H(z)  (Hubble distance at z)
 * ========================================================================= */

double lss_sound_horizon_drag(const CosmologicalParameters *cp) {
    /* EH98 fitting formula for r_drag [Mpc/h]
     *
     * Compute z_drag first (EH98 Eq. 4):
     */
    double omh2 = cp->Omega_m * cp->h * cp->h;
    double obh2 = cp->Omega_b * cp->h * cp->h;

    double b1 = 0.313 * pow(omh2, -0.419) * (1.0 + 0.607 * pow(omh2, 0.674));
    double b2 = 0.238 * pow(omh2, 0.223);
    double z_drag = 1291.0 * pow(omh2, 0.251)
                  / (1.0 + 0.659 * pow(omh2, 0.828))
                  * (1.0 + b1 * pow(obh2, b2));
    (void)z_drag;

    /* r_drag in Mpc (EH98 Eq. 6), simplified */
    double r_drag = 44.5 * log(9.83 / omh2)
                  / sqrt(1.0 + 10.0 * pow(cp->Omega_b, 0.75));

    return r_drag;
}

double lss_hubble_distance(const CosmologicalParameters *cp, double z) {
    double a = 1.0 / (1.0 + z);
    return 2997.92458 / cp->h / lss_efunc(cp, a);
}

double lss_dilation_volume(const CosmologicalParameters *cp, double z) {
    double D_M = lss_transverse_comoving_distance(cp, z);
    double D_H = lss_hubble_distance(cp, z);
    return pow(z * D_M * D_M * D_H, 1.0 / 3.0);
}

double lss_bao_dilation_scale(const CosmologicalParameters *cp,
                               double z, double r_d) {
    double D_V = lss_dilation_volume(cp, z);
    if (r_d <= 0.0) return 0.0;
    return D_V / r_d;
}

/* =========================================================================
 * L7: Alcock-Paczynski (AP) Test
 *
 * The AP parameter:
 *   F_AP(z) = D_M(z) * H(z) / c  =  D_M(z) / D_H(z)
 *
 * is independent of H_0 and is a geometric test of cosmology.
 *
 * In a flat LCDM universe:
 *   F_AP(z) = E(z) * integral_0^z dz'/E(z')
 *
 * AP distortion factors when using a fiducial cosmology:
 *   alpha_perp = D_M(z) / D_M^fid(z)
 *   alpha_par  = D_H(z) / D_H^fid(z)
 * ========================================================================= */

double lss_alcock_paczynski_F(const CosmologicalParameters *cp, double z) {
    double D_M = lss_transverse_comoving_distance(cp, z);
    double D_H = lss_hubble_distance(cp, z);
    if (D_H <= 0.0) return 0.0;
    return D_M / D_H;
}

void lss_ap_distortion(const CosmologicalParameters *cp,
                       const CosmologicalParameters *cp_fid,
                       double z, double *alpha_perp, double *alpha_par) {
    double D_M_true = lss_transverse_comoving_distance(cp, z);
    double D_M_fid = lss_transverse_comoving_distance(cp_fid, z);
    double D_H_true = lss_hubble_distance(cp, z);
    double D_H_fid = lss_hubble_distance(cp_fid, z);

    *alpha_perp = D_M_true / D_M_fid;
    *alpha_par  = D_H_true / D_H_fid;
}

/* =========================================================================
 * L3: Growth Index Parameterization
 *
 * Growth index gamma encodes the modification to gravity:
 *
 *   f(z) = Omega_m(z)^gamma
 *
 * For GR-LCDM: gamma ~ 0.545 (theoretical)
 * For w != -1: gamma = 0.55 + 0.05*(1+w) (Linder 2005)
 * For DGP braneworld: gamma ~ 0.68
 *
 * D(z) using gamma parameterization:
 *   D(z) = exp( - integral_0^z dz' f(z')/(1+z') )
 *        = exp( - integral_0^z dz' Omega_m(z')^gamma / (1+z') )
 * ========================================================================= */

double lss_growth_index(const CosmologicalParameters *cp) {
    /* For GR with constant w: gamma = 0.55 + 0.02*(1+w)
     * (Linder 2005, improved by Linder & Cahn 2007) */
    return 0.55 + 0.02 * (1.0 + cp->w);
}

typedef struct {
    const CosmologicalParameters *cp;
    double gamma;
} GrowthGammaIntegrand;

static double growth_gamma_integrand(double zp, void *params) {
    GrowthGammaIntegrand *p = (GrowthGammaIntegrand*)params;
    double a = 1.0 / (1.0 + zp);
    double Omega_m_a = lss_Omega_m_at_a(p->cp, a);
    double fz = pow(Omega_m_a, p->gamma);
    return fz / (1.0 + zp);
}

double lss_growth_factor_gamma(const CosmologicalParameters *cp,
                                double z, double gamma) {
    if (z <= 0.0) return 1.0;

    GrowthGammaIntegrand gi;
    gi.cp = cp;
    gi.gamma = gamma;

    double integral = lss_integrate_simpson_fixed(
        growth_gamma_integrand, &gi, 0.0, z, 1000);

    return exp(-integral);
}
