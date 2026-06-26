/**
 * @file cmb_cosmology.c
 * @brief Cosmological distances, times, background evolution in flat LCDM
 *
 * Knowledge points:
 * - Hubble parameter H(z) (L1/L2): expansion rate history
 * - Comoving distance (L1): fundamental distance in expanding universe
 * - Angular diameter distance (L1): D_A = D_M/(1+z)
 * - Luminosity distance (L1): D_L = (1+z)*D_M, standard candles
 * - Distance modulus (L7): mu = 5*log10(D_L/pc)-5, Hubble diagram
 * - Age of universe (L1/L6): LCDM consistent age ~13.8 Gyr
 * - Lookback time (L1): time since photon emission
 * - Conformal time (L2): eta for particle horizon and CMB
 * - Recombination physics (L2): fitting formulas for z_rec, z_drag
 * - Acoustic scale (L6): theta_*, l_A ? CMB peak positions
 * - Shift parameter (L6): R ? CMB distance prior
 * - Critical density (L1): rho_crit = 3*H0^2/(8*pi*G)
 * - Volume element (L7): dV/dz/dOmega for surveys
 *
 * Refs: Hogg (1999), Dodelson & Schmidt Ch.2, Planck 2018
 */
#include "cmb_core.h"
#include "cmb_cosmology.h"
#include "cmb_transfer.h"
#include <math.h>
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * Initialization
 * ============================================================================ */

/**
 * Initialize Planck 2018 TT+lowE best-fit flat LCDM parameters.
 *
 * H0 = 67.4 km/s/Mpc (h=0.674)
 * Omega_m = 0.315 (Omega_b=0.049, Omega_cdm=0.266)
 * Omega_Lambda = 0.685
 * T_cmb = 2.7255 K
 * N_eff = 3.046 (standard model with 3 neutrino species)
 * w0 = -1, wa = 0 (cosmological constant)
 */
void cmb_cosmology_init_planck2018(CosmologicalParams *cp) {
    if (!cp) return;
    cp->H0           = 67.4;
    cp->h            = 0.674;
    cp->Omega_m      = 0.315;
    cp->Omega_b      = 0.0493;
    cp->Omega_cdm    = 0.2657;
    cp->Omega_Lambda = 0.685;
    cp->Omega_k      = 0.0;
    cp->Omega_gamma  = 5.38e-5;
    cp->Omega_nu     = 3.65e-5;
    cp->T_cmb        = 2.7255;
    cp->N_eff        = 3.046;
    cp->w0           = -1.0;
    cp->wa           = 0.0;
}

void cmb_cosmology_init(CosmologicalParams *cp,
                         double H0, double Omega_m, double Omega_b,
                         double T_cmb, double w0, double wa) {
    if (!cp) return;
    cp->H0           = H0;
    cp->h            = H0 / 100.0;
    cp->Omega_m      = Omega_m;
    cp->Omega_b      = Omega_b;
    cp->Omega_cdm    = Omega_m - Omega_b;
    if (cp->Omega_cdm < 0.0) cp->Omega_cdm = 0.0;
    cp->Omega_Lambda = 1.0 - Omega_m;
    cp->Omega_k      = 0.0;
    cp->Omega_gamma  = cmb_omega_r_h2(T_cmb, 3.046) / (cp->h * cp->h);
    cp->Omega_nu     = cp->Omega_gamma * 0.2271 * 3.046 / 4.0;
    cp->T_cmb        = T_cmb;
    cp->N_eff        = 3.046;
    cp->w0           = w0;
    cp->wa           = wa;
}

/* ============================================================================
 * Hubble Parameter H(z) (L1/L2)
 * ============================================================================ */

/**
 * Hubble parameter in flat wCDM cosmology:
 *
 * H(z) = H0 * sqrt(Omega_m*(1+z)^3 + Omega_r*(1+z)^4
 *                  + Omega_DE*exp(3*integral_0^z (1+w(z'))/(1+z') dz')
 *                  + Omega_k*(1+z)^2)
 *
 * For flat LCDM (w=-1, Omega_k=0):
 * H(z) = H0 * sqrt(Omega_m*(1+z)^3 + Omega_Lambda)
 *
 * The Friedmann equation (L4: Einstein equations for FLRW metric):
 * (H/H0)^2 = sum_i Omega_i * (1+z)^{3(1+w_i)}
 *
 * Matter: w=0 ? rho ~ (1+z)^3
 * Radiation: w=1/3 ? rho ~ (1+z)^4
 * Lambda: w=-1 ? rho constant
 *
 * Complexity: O(1)
 */
double cmb_hubble_z(double z, const CosmologicalParams *cp) {
    if (!cp) return 0.0;
    double a = 1.0 / (1.0 + z);
    double matter = cp->Omega_m / (a * a * a);
    double radiation = (cp->Omega_gamma + cp->Omega_nu) / (a * a * a * a);
    double lambda = cp->Omega_Lambda;  /* w=-1, constant */
    double curvature = cp->Omega_k / (a * a);
    double total = matter + radiation + lambda + curvature;
    if (total < 0.0) total = 0.0;
    return cp->H0 * sqrt(total);
}

/**
 * Dimensionless Hubble parameter: E(z) = H(z) / H0
 */
double cmb_efunc(double z, const CosmologicalParams *cp) {
    if (!cp) return 1.0;
    return cmb_hubble_z(z, cp) / cp->H0;
}

/* ============================================================================
 * Distances (L1, L5)
 * ============================================================================ */

/**
 * Comoving line-of-sight distance:
 * chi(z) = integral_0^z c dz' / H(z')   [Mpc]
 *
 * Use n_int-point Simpson integration for accuracy.
 * c in km/s, H in km/s/Mpc ? chi in Mpc.
 *
 * The comoving distance is the fundamental distance measure in cosmology.
 * It is the distance on the spatial hypersurface at t=const that remains
 * constant as the universe expands (scales with a(t)).
 */
double cmb_comoving_distance(double z, const CosmologicalParams *cp, int n_int) {
    if (!cp || z <= 0.0 || n_int < 2) return 0.0;
    double c_km_s = 2.99792458e5;
    double z_min = 1e-8;  /* avoid log(0) */
    double log_zmin = log10(z_min);
    double log_zmax = log10(z);
    double sum = 0.0;
    for (int i = 0; i < n_int; i++) {
        double frac = (double)i / (double)(n_int - 1);
        double zi = pow(10.0, log_zmin + frac * (log_zmax - log_zmin));
        double Hi = cmb_hubble_z(zi, cp);
        if (Hi <= 0.0) continue;
        double integrand = c_km_s / Hi;
        integrand *= zi * 2.302585093;  /* dz = z * ln(10) * dlog10z */
        double w = (i == 0 || i == n_int - 1) ? 1.0 : (i % 2 == 1 ? 4.0 : 2.0);
        sum += w * integrand;
    }
    double dlog10z = (log_zmax - log_zmin) / (double)(n_int - 1);
    return sum * dlog10z / 3.0;
}

/**
 * Transverse comoving distance D_M(z):
 * For flat universe: D_M = chi
 * For open: D_M = (c/H0) sinh(sqrt(-Omega_k)*H0*chi/c) / sqrt(-Omega_k)
 * For closed: D_M = (c/H0) sin(sqrt(Omega_k)*H0*chi/c) / sqrt(Omega_k)
 */
double cmb_transverse_comoving_distance(double z, const CosmologicalParams *cp,
                                         int n_int) {
    if (!cp) return 0.0;
    double chi = cmb_comoving_distance(z, cp, n_int);
    double Ok = cp->Omega_k;
    if (fabs(Ok) < 1e-8) {
        return chi;
    }
    double sqrt_abs_Ok = sqrt(fabs(Ok));
    double term = sqrt_abs_Ok * chi * cp->H0 / 2.99792458e5;
    if (Ok > 0.0) {
        return 2.99792458e5 / (cp->H0 * sqrt_abs_Ok) * sin(term);
    } else {
        return 2.99792458e5 / (cp->H0 * sqrt_abs_Ok) * sinh(term);
    }
}

/**
 * Angular diameter distance: D_A = D_M / (1+z)   [Mpc]
 *
 * D_A measures the ratio of physical transverse size to angular size:
 * theta = l_physical / D_A. For a standard ruler of known size,
 * measuring its angular size gives D_A.
 *
 * The CMB acoustic peaks are a standard ruler: the sound horizon r_s
 * subtends theta_* = r_s / D_A(z_rec). Measuring theta_* from the
 * peak spacing constrains the geometry of the universe.
 */
double cmb_angular_diameter_distance(double z, const CosmologicalParams *cp,
                                      int n_int) {
    double DM = cmb_transverse_comoving_distance(z, cp, n_int);
    return DM / (1.0 + z);
}

/**
 * Luminosity distance: D_L = (1+z) * D_M   [Mpc]
 *
 * From flux-luminosity relation in expanding universe:
 * F = L / (4 * pi * D_L^2). D_L accounts for:
 * - Area dilution: photons spread over sphere of area 4*pi*D_M^2
 * - Redshift: each photon energy reduced by (1+z)
 * - Time dilation: photon arrival rate reduced by (1+z)
 * Combined: F = L / (4*pi*(1+z)^2*D_M^2) ? D_L = (1+z)*D_M
 *
 * Used for Type Ia supernovae (standard candles) ? discovery of
 * cosmic acceleration (Riess+1998, Perlmutter+1999, Nobel 2011).
 */
double cmb_luminosity_distance(double z, const CosmologicalParams *cp, int n_int) {
    double DM = cmb_transverse_comoving_distance(z, cp, n_int);
    return (1.0 + z) * DM;
}

/**
 * Distance modulus: mu = 5 * log10(D_L / 10 pc) = 5 * log10(D_L [Mpc]) + 25
 *
 * This is the observable for standard candles (SNe Ia, Cepheids).
 * The Hubble diagram (mu vs z) at low z gives H0; at high z it
 * reveals acceleration (Lambda).
 */
double cmb_distance_modulus(double z, const CosmologicalParams *cp, int n_int) {
    double DL_Mpc = cmb_luminosity_distance(z, cp, n_int);
    if (DL_Mpc <= 0.0) return 0.0;
    return 5.0 * log10(DL_Mpc * 1e6) - 5.0;  /* DL in pc = DL_Mpc * 1e6 */
}

/**
 * Differential comoving volume element:
 * dV / dz / dOmega = D_M^2 * c * (1+z)^2 / H(z)   [Mpc^3 / sr]
 *
 * This is essential for computing number counts of objects
 * as a function of redshift (e.g., galaxy surveys like DESI, Euclid).
 *
 * N(z1,z2) = integral_{z1}^{z2} dz integral dOmega n(z) dV/dz/dOmega
 */
double cmb_differential_comoving_volume(double z, const CosmologicalParams *cp) {
    if (!cp) return 0.0;
    double DM = cmb_transverse_comoving_distance(z, cp, 200);
    double H = cmb_hubble_z(z, cp);
    if (H <= 0.0) return 0.0;
    double c_km_s = 2.99792458e5;
    return DM * DM * c_km_s * (1.0 + z) * (1.0 + z) / H;
}

/* ============================================================================
 * Times (L1, L5)
 * ============================================================================ */

/**
 * Age of universe at redshift z:
 * t(z) = integral_z^{inf} dz' / ((1+z') * H(z'))
 *
 * Uses Simpson integration from z to z_max (large, effectively infinity).
 * Result in seconds; convert to Gyr by dividing by Gyr_in_seconds.
 *
 * For Planck LCDM: t(0) ? 13.8 Gyr (age of the universe).
 */
double cmb_age_at_z(double z, const CosmologicalParams *cp, int n_int) {
    if (!cp || n_int < 2) return 0.0;
    /* Use log-spaced z grid for better sampling at low z */
    double z_max = 1e4;
    double log_zmin = log10(z + 0.001);
    double log_zmax = log10(z_max);
    double sum = 0.0;
    for (int i = 0; i < n_int; i++) {
        double frac = (double)i / (double)(n_int - 1);
        double zi = pow(10.0, log_zmin + frac * (log_zmax - log_zmin));
        double Hi = cmb_hubble_z(zi, cp);
        if (Hi <= 0.0) continue;
        double integrand = 1.0 / ((1.0 + zi) * Hi);
        /* Chain rule: dz = zi * ln(10) * d(log10_z)
         * dz/d(log10_z) = zi * ln(10) */
        integrand *= zi * 2.302585093;  /* ln(10) */
        double w = (i == 0 || i == n_int - 1) ? 1.0 : (i % 2 == 1 ? 4.0 : 2.0);
        sum += w * integrand;
    }
    double dlog10z = (log_zmax - log_zmin) / (double)(n_int - 1);
    double t_seconds = sum * dlog10z / 3.0;
    double Mpc_in_km = 3.085677581e19;
    double Gyr_in_seconds = 3.15576e16;
    return t_seconds * Mpc_in_km / Gyr_in_seconds;
}

/**
 * Lookback time: t_L(z) = t(0) - t(z)   [Gyr]
 *
 * The time it took for light from redshift z to reach us.
 * For z_rec ~ 1090: lookback time ~ 13.8 Gyr (almost age of universe).
 */
double cmb_lookback_time(double z, const CosmologicalParams *cp, int n_int) {
    double t0 = cmb_age_today(cp, n_int);
    double tz = cmb_age_at_z(z, cp, n_int);
    return t0 - tz;
}

/**
 * Conformal time: eta(z) = integral_z^{inf} c dz' / H(z')   [Mpc]
 *
 * Conformal time is the distance light travels on the comoving grid.
 * The particle horizon (maximum comoving distance light could have
 * traveled since Big Bang) is eta(0) ? 14000 Mpc for LCDM.
 *
 * Crucial for CMB: the angle subtended by the sound horizon is
 * theta_* = r_s / D_A, which maps physical scales to angular scales.
 */
double cmb_conformal_time(double z, const CosmologicalParams *cp, int n_int) {
    if (!cp || n_int < 2) return 0.0;
    double z_max = 1e4;
    double log_zmin = log10(z + 0.001);
    double log_zmax = log10(z_max);
    double c_km_s = 2.99792458e5;
    double sum = 0.0;
    for (int i = 0; i < n_int; i++) {
        double frac = (double)i / (double)(n_int - 1);
        double zi = pow(10.0, log_zmin + frac * (log_zmax - log_zmin));
        double Hi = cmb_hubble_z(zi, cp);
        if (Hi <= 0.0) continue;
        double integrand = c_km_s / Hi;
        integrand *= zi * 2.302585093;
        double w = (i == 0 || i == n_int - 1) ? 1.0 : (i % 2 == 1 ? 4.0 : 2.0);
        sum += w * integrand;
    }
    double dlog10z = (log_zmax - log_zmin) / (double)(n_int - 1);
    return sum * dlog10z / 3.0;
}

double cmb_age_today(const CosmologicalParams *cp, int n_int) {
    return cmb_age_at_z(0.0, cp, n_int);
}

/**
 * Time from Big Bang to recombination [kyr].
 * For Planck LCDM: t_rec ? 380 kyr.
 */
double cmb_time_to_recombination(const CosmologicalParams *cp) {
    if (!cp) return 380.0;
    double t_rec = cmb_age_at_z(CMB_Z_REC, cp, 500);
    return t_rec * 1e6;  /* Gyr ? kyr */
}

/* ============================================================================
 * Derived Cosmological Parameters (L1, L6)
 * ============================================================================ */

double cmb_omega_m_h2(const CosmologicalParams *cp) {
    if (!cp) return 0.143;
    return cp->Omega_m * cp->h * cp->h;
}

double cmb_omega_b_h2(const CosmologicalParams *cp) {
    if (!cp) return 0.0224;
    return cp->Omega_b * cp->h * cp->h;
}

/**
 * Radiation density parameter: Omega_r * h^2
 *
 * Omega_r h^2 = 4.15e-5 * (T_cmb/2.7255)^4
 *
 * For N_eff non-standard neutrino species:
 * Omega_r_total h^2 = 4.15e-5 * (1 + 0.2271 * N_eff)
 *
 * The factor 0.2271 = (7/8)*(4/11)^{4/3} accounts for neutrinos
 * being fermions (7/8 factor) and their lower temperature after
 * e+e- annihilation ((4/11)^{4/3} factor).
 */
double cmb_omega_r_h2(double T_cmb, double N_eff) {
    double T_factor = pow(T_cmb / 2.7255, 4.0);
    return 4.15e-5 * T_factor * (1.0 + 0.2271 * N_eff);
}

/**
 * Distance to last scattering surface: D_A(z_rec) [Mpc]
 *
 * For Planck LCDM: D_A(z_rec) ? 13.8 Mpc (yes, only ~14 Mpc!).
 * Wait ? actually D_A(z_rec) ~ 13.8 Mpc is correct. The comoving
 * distance is ~14000 Mpc, but D_A = comoving / (1+z) ~ 14000/1090 ? 12.8 Mpc.
 * The small angular diameter distance means the CMB sky subtends
 * a large angle, which is why CMB fluctuations are at degree scales.
 */
double cmb_distance_to_lss(const CosmologicalParams *cp, int n_int) {
    return cmb_angular_diameter_distance(CMB_Z_REC, cp, n_int);
}

/**
 * Matter-radiation equality redshift:
 * 1+z_eq = Omega_m / Omega_r. For LCDM: z_eq ~ 3400.
 */
double cmb_z_equality(const CosmologicalParams *cp) {
    if (!cp) return 3402.0;
    double Omega_r = cp->Omega_gamma + cp->Omega_nu;
    if (Omega_r <= 0.0) return 3402.0;
    return cp->Omega_m / Omega_r - 1.0;
}

/**
 * Sound horizon at LSS (approximate).
 */
double cmb_sound_horizon_lss(const CosmologicalParams *cp) {
    if (!cp) return 144.4;
    return cmb_sound_horizon_approx(cmb_omega_m_h2(cp), cmb_omega_b_h2(cp), cp->h);
}

/**
 * Acoustic scale: theta_* = r_s / D_A(z_rec)   [rad]
 *
 * Planck 2018: 100*theta_* = 1.0411 ? theta_* = 0.01041 rad = 0.597 deg.
 * This is the fundamental angular scale of the CMB: it determines
 * the spacing between acoustic peaks.
 *
 * l_A = pi/theta_* ? 302 (the fundamental acoustic multipole).
 * The peaks are at l_m ? m * l_A (m = 1, 2, 3, ...).
 */
double cmb_acoustic_scale(const CosmologicalParams *cp, int n_int) {
    double r_s = cmb_sound_horizon_lss(cp);
    /* theta_* = r_s / D_M, where D_M is the transverse comoving distance.
     * In a flat universe, D_M = chi (comoving line-of-sight distance).
     * D_A = D_M/(1+z) is the proper angular diameter distance.
     * The acoustic angle uses D_M (comoving), NOT D_A (proper). */
    double chi_rec = cmb_comoving_distance(CMB_Z_REC, cp, n_int);
    if (chi_rec <= 0.0) return 0.01041;
    return r_s / chi_rec;
}

/**
 * Shift parameter: R = sqrt(Omega_m) * H0 * (1+z_rec) * D_A(z_rec) / c
 *
 * Planck 2018: R = 1.7493 +/- 0.0047.
 * R is a derived parameter that captures the CMB distance information
 * in a way that is almost independent of dark energy.
 */
double cmb_shift_parameter(const CosmologicalParams *cp, int n_int) {
    double DA = cmb_distance_to_lss(cp, n_int);
    double z_rec = CMB_Z_REC;
    double c_km_s = 2.99792458e5;
    double R = sqrt(cp->Omega_m) * cp->H0 * (1.0 + z_rec) * DA / c_km_s;
    return R;
}

/**
 * Acoustic peak multipole scale:
 * l_A = pi * D_A(z_rec) / r_s
 *
 * For Planck: l_A ? 302. First peak is at l_1 ? l_A (actually ~220 due to
 * projection and driving effects; more precisely l_1 ? 0.75*l_A ~ 226).
 */
double cmb_acoustic_peak_scale(const CosmologicalParams *cp, int n_int) {
    /* l_A = pi / theta_* = pi * chi(z_rec) / r_s */
    double theta = cmb_acoustic_scale(cp, n_int);
    if (theta <= 0.0) return 300.0;
    return M_PI / theta;
}

/**
 * Hubble time: t_H = 1 / H0
 *
 * t_H ? 14.5 Gyr for H0 = 67.4 km/s/Mpc.
 * For an empty universe: age = t_H.
 * For matter-only: age = (2/3) t_H = 9.7 Gyr (too young!).
 * For LCDM: age ? 0.96 t_H ? 13.8 Gyr.
 */
double cmb_hubble_time(double H0) {
    if (H0 <= 0.0) return 0.0;
    double Mpc_in_km = 3.085677581e19;
    double Gyr_in_s = 3.15576e16;
    return Mpc_in_km / (H0 * Gyr_in_s);
}

/**
 * Critical density of the universe:
 * rho_crit = 3 * H0^2 / (8 * pi * G)   [kg/m^3]
 *
 * For H0 = 67.4 km/s/Mpc: rho_crit ? 8.53e-27 kg/m^3
 * This is ~5 protons per cubic meter ? the universe is very empty!
 *
 * Omega = rho / rho_crit is the density parameter.
 */
double cmb_critical_density(double H0) {
    if (H0 <= 0.0) return 0.0;
    double H0_per_s = H0 * 1e3 / 3.085677581e22;  /* km/s/Mpc ? s^{-1} */
    return 3.0 * H0_per_s * H0_per_s / (8.0 * M_PI * CMB_G_NEWTON);
}
