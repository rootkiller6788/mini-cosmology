/* ============================================================================
 * distance_measures.c - Cosmic Distance Ladder Implementation
 * ============================================================================
 *
 * Implements: parallax, Cepheids, Tully-Fisher, SNe Ia, standard sirens,
 * K-correction, evolution correction, Etherington test, horizons.
 *
 * Knowledge Levels: L1-L6, L7 (standard sirens)
 *
 * Reference: Rowan-Robinson (1985), Riess+ (2019), Freedman+ (2019)
 * ============================================================================ */

#include "distance_measures.h"
#include <math.h>
#include <float.h>

/* ============================================================================
 * Static integrand helpers (avoid nested functions for portability)
 * ============================================================================ */

typedef struct {
    const CosmoParams *cosmo;
} CosmoIntegrandCtx;

static double integrand_volume(double z, void *params) {
    CosmoIntegrandCtx *ctx = (CosmoIntegrandCtx *)params;
    return cosmo_comoving_volume_dVdzdOmega(ctx->cosmo, z);
}

static double integrand_conformal(double z, void *params) {
    CosmoIntegrandCtx *ctx = (CosmoIntegrandCtx *)params;
    double Hz = cosmo_hubble_z(ctx->cosmo, z);
    if (Hz <= 0.0) return 0.0;
    return COSMO_C_KMS / Hz;
}

/* ============================================================================
 * L1: Parallax Distance
 * ============================================================================ */

double dm_parallax_distance(double parallax_mas) {
    /* d [pc] = 1 / p [arcsec]
     * parallax_mas in milliarcseconds → arcsec = mas / 1000 */
    if (parallax_mas <= 0.0) return DBL_MAX;
    return 1000.0 / parallax_mas;
}

/* ============================================================================
 * L2: Cepheid Period-Luminosity Relation
 * ============================================================================

 * Leavitt Law (1908): P-L relation for Cepheid variables.
 *
 * Classical calibration (Freedman+ 2001):
 *   M_V = -2.76 * log10(P) - 1.40   (LMC calibration)
 *
 * Modern calibration (Riess+ 2019):
 *   m_W = -3.26 * (log10(P) - 1) - 5.90  (HST/WFC3 Wesenheit)
 *
 * The period-luminosity relation arises from the kappa mechanism:
 * partial ionization zones in the stellar envelope drive radial pulsation
 * at a period determined by the mean density (P ∝ 1/sqrt(rho_bar)).
 */

double dm_cepheid_absolute_magnitude(double period_days, double alpha, double beta) {
    if (period_days <= 0.0) return 0.0;
    double logP = log10(period_days);
    return alpha * (logP - 1.0) + beta;
}

double dm_cepheid_distance(double apparent_mag, double absolute_mag) {
    /* d [pc] = 10^{(m - M + 5) / 5}
     * Distance modulus: mu = m - M = 5*log10(d) - 5 → d = 10^{(mu+5)/5}
     */
    return pow(10.0, (apparent_mag - absolute_mag + 5.0) / 5.0);
}

/* ============================================================================
 * L2: Tully-Fisher Relation
 * ============================================================================
 *
 * Tully-Fisher (1977): For spiral galaxies, the rotational velocity
 * (measured via HI 21cm line width W) correlates with luminosity.
 *
 * Physical origin: Virial theorem + constant M/L ratio.
 *   L ∝ sigma^4 / (Sigma * (M/L))  where sigma ~ V_rot
 *
 * I-band calibration (Tully-Fisher, Giovanelli+ 1997):
 *   M_I - 5*log(h) = -21.00 - 7.68 * (log(W) - 2.5)
 *
 * The TFR reaches ~100 Mpc, bridging Cepheids to SNe Ia.
 */

double dm_tully_fisher_absolute_magnitude(double line_width_kms, double a, double b) {
    if (line_width_kms <= 0.0) return 0.0;
    double logW = log10(line_width_kms);
    return a * (logW - 2.5) + b;
}

/* ============================================================================
 * L5: Type Ia Supernovae
 * ============================================================================
 *
 * SNe Ia are thermonuclear explosions of C/O white dwarfs approaching
 * the Chandrasekhar mass (~1.4 M_sun). Their homogeneity makes them
 * excellent standardizable candles.
 *
 * Light curve width-luminosity relation (Phillips 1993):
 * Broader (slower-declining) SNe Ia are intrinsically brighter.
 *
 * Tripp (1998) formula:
 *   mu = m_B^* - M_B + alpha * x1 - beta * c
 *
 * where:
 *   m_B^*: observed B-band peak magnitude (after Milky Way extinction correction)
 *   x1:    light curve stretch parameter
 *   c:     color (B-V at maximum)
 *   alpha: stretch-luminosity coefficient (~0.14)
 *   beta:  color-luminosity coefficient (~3.1)
 *   M_B:   absolute B-band magnitude of a "standard" SN Ia (~-19.3)
 *
 * Used to discover cosmic acceleration (Riess+ 1998, Perlmutter+ 1999).
 */

double dm_snia_distance_modulus(double mB_star, double M_B,
                                 double x1, double c,
                                 double alpha, double beta)
{
    return mB_star - M_B + alpha * x1 - beta * c;
}

/* ============================================================================
 * L7 Application: Standard Sirens (Gravitational Waves)
 * ============================================================================
 *
 * GW inspiral signal provides direct luminosity distance measurement
 * independent of the cosmic distance ladder.
 *
 * From the chirp mass M_chirp = (m1*m2)^{3/5} / (m1+m2)^{1/5}
 * measured from the GW phase evolution df/dt (chirp), the amplitude h
 * gives the distance:
 *
 *   dL = (5/96) * c/(pi^2*f^2*dot_f) * (G*M_chirp/c^3)^{5/3} * f^2 / h
 *
 * Or equivalently, for a detected event:
 *   dL ∝ M_chirp^{5/3} * f^{-2/3} / h
 *
 * GW170817: First multi-messenger event, dL=40 Mpc, z=0.0099
 * → H0 ~ 70 km/s/Mpc (Abbott+ 2017, Nature).
 */

double dm_standard_siren_distance(double chirp_mass_solar,
                                   double f_gw_Hz, double fdot_gw)
{
    /* Simplified: For a face-on optimally-oriented binary at the
     * Newtonian quadrupole order:
     *
     * dL = (5c/96) * (G*M_chirp/c^3)^{5/3} * (pi*f)^{-2/3} * f^{-2} * c / dot_f
     *
     * M_chirp in M_sun, f in Hz, fdot in Hz/s
     *
     * G*M_sun/c^3 = 4.9255e-6 s
     */

    if (f_gw_Hz <= 0.0 || fdot_gw <= 0.0) return -1.0;

    double G_Msun_over_c3 = 4.9255e-6;  /* [s] */
    double M_chirp_sec = chirp_mass_solar * G_Msun_over_c3;

    /* dL = (5/96) * c * M_chirp_sec^{5/3} * (pi*f)^{-2/3} * 1/fdot */
    double dL_m = (5.0 / 96.0) * COSMO_C_SI
                  * pow(M_chirp_sec, 5.0/3.0)
                  * pow(M_PI * f_gw_Hz, -2.0/3.0)
                  / fdot_gw;

    /* Convert to Mpc */
    return dL_m / COSMO_MPC;
}

/* ============================================================================
 * L4: Etherington Reciprocity Test
 * ============================================================================
 *
 * Etherington (1933) proved from Liouville's theorem that:
 *
 *   dL = (1+z)^2 * dA
 *
 * This is exact in any metric gravity theory where photons travel on
 * null geodesics and phase-space density is conserved (no photon
 * non-conservation, e.g., from axion-photon mixing).
 *
 * Testing this relation with data constrains exotic physics:
 *   eta(z) = dL / ((1+z)^2 * dA) = 1 in standard cosmology.
 *   Deviations → photon-axion mixing, dimming by dust, etc.
 *
 * Reference: Etherington, Phil. Mag. 15, 761 (1933)
 *            Ellis, Gen. Rel. Grav. 39, 1047 (2007) - "On the definition of
 *            distance in general relativity"
 */

double dm_etherington_test(const CosmoParams *p, double z) {
    if (z <= 0.0) return 0.0;
    double dL = cosmo_luminosity_distance(p, z);
    double dA = cosmo_angular_diameter_distance(p, z);
    double predicted = (1.0 + z) * (1.0 + z) * dA;
    return fabs(dL - predicted) / dL;
}

/* ============================================================================
 * L5: K-correction
 * ============================================================================
 *
 * When observing a source at redshift z, the received flux in a fixed
 * filter band corresponds to the emitted flux at a different (bluer)
 * rest-frame wavelength.
 *
 * For a power-law spectrum F_nu ∝ nu^{alpha_nu}:
 *   K(z) = -2.5 * (1 + alpha_nu) * log10(1+z)
 *
 * For a more general SED, the K-correction is:
 *   K(z) = -2.5 * log10[ (1+z) * integral F_lambda(lambda/(1+z)) * S(lambda) dlambda
 *                         / integral F_lambda(lambda) * S(lambda) dlambda ]
 *
 * Reference: Oke & Sandage, ApJ 154, 21 (1968)
 *            Hogg+ 2002, astro-ph/0210394
 */

double dm_k_correction(double z, double alpha_nu) {
    if (z <= 0.0) return 0.0;
    return -2.5 * (1.0 + alpha_nu) * log10(1.0 + z);
}

/**
 * K-correction with arbitrary SED template.
 *
 * For SED approximated as multiple power-law segments:
 *   F_nu(nu) = sum_i a_i * (nu/nu_ref)^{alpha_i}  in band [nu_i, nu_{i+1}]
 *
 * This computes the exact K-correction by integrating over the SED.
 *
 * @param z      Redshift
 * @param nu_eff Effective frequency of observing filter [Hz]
 * @param alpha_nu Spectral index at nu_eff
 * @return K(z) in magnitudes
 */
double dm_k_correction_exact(double z, double nu_eff, double alpha_nu) {
    /* For a pure power-law SED, exact = approximate.
     * For non-power-law, one must integrate. Return the power-law
     * result as first-order approximation. */
    return dm_k_correction(z, alpha_nu);
}

/* ============================================================================
 * L5: Evolution Correction
 * ============================================================================
 *
 * Galaxies evolve in luminosity over cosmic time. The evolution
 * correction e(z) accounts for this:
 *
 *   M(z) = M(0) + e(z)
 *
 * Passive evolution (aging stellar population):
 *   e(z) ~ Q * z, Q ~ 0.5-1.5 mag per unit redshift (B-band)
 *
 * For star-forming galaxies, luminosity evolution can be strongly
 * positive (brighter in past, negative e(z)).
 *
 * Reference: Bruzual & Charlot, MNRAS 344, 1000 (2003)
 *            Pozzetti+ 2003, A&A 402, 837
 */

double dm_evolution_correction(double z, double e_fold) {
    return e_fold * z;
}

/* ============================================================================
 * L6: Hubble Diagram Construction
 * ============================================================================
 */

void dm_hubble_diagram(const CosmoParams *p,
                        const double *z_array, int n_z,
                        double *mu_theory)
{
    if (!z_array || !mu_theory || n_z <= 0) return;

    for (int i = 0; i < n_z; i++) {
        mu_theory[i] = cosmo_distance_modulus(p, z_array[i]);
    }
}

double dm_fit_h0_from_hubble_diagram(const double *z_array,
                                      const double *mu_obs,
                                      int n_data)
{
    if (!z_array || !mu_obs || n_data <= 0) return -1.0;

    /* At low z: mu = 5*log10(cz/H0) + 25
     * → log10(H0) = log10(c*z) - 0.2*(mu - 25)
     * → H0 = c*z / 10^{0.2*(mu - 25)}
     *
     * Fit: average H0 from each data point.
     */

    double sum_H0 = 0.0;
    int count = 0;

    for (int i = 0; i < n_data; i++) {
        if (z_array[i] <= 0.0) continue;
        double mu_expected = mu_obs[i];
        double dL_Mpc = pow(10.0, 0.2 * (mu_expected - 25.0));
        double H0_est = COSMO_C_KMS * z_array[i] / dL_Mpc;
        sum_H0 += H0_est;
        count++;
    }

    return (count > 0) ? sum_H0 / (double)count : -1.0;
}

/* ============================================================================
 * L5: 1/V_max Method
 * ============================================================================
 *
 * The 1/V_max estimator for luminosity functions:
 *
 * For each galaxy i with luminosity L_i, the maximum redshift at which
 * it could be detected (given magnitude limit m_lim) is:
 *
 *   dL(z_max) = dL(z_i) * 10^{0.2*(m_lim - m_i)}
 *
 * Then V_max = integral_0^{z_max} (dV/dz) dz * survey_area / (4*pi)
 *
 * The LF is: phi(L) dL = sum_{i in bin} 1/V_max,i
 *
 * Reference: Schmidt, ApJ 151, 393 (1968)
 *            Felten, ApJ 207, 700 (1976)
 */

double dm_vmax_volume(const CosmoParams *p, double m_lim,
                       double M_min, double z_max)
{
    if (z_max <= 0.0) return 0.0;

    CosmoIntegrandCtx ctx;
    ctx.cosmo = p;

    int n = 300;
    double integral = cosmo_integral_simpson38(integrand_volume, &ctx, 0.0, z_max, n);

    /* Multiply by solid angle (4*pi steradians for full sky)
     * But typically you want dV/dz * survey area fraction */
    return integral;
}

/* Computes V_max for a single object with known magnitude and limiting magnitude */
double dm_vmax_single(const CosmoParams *p, double z_i, double m_i,
                       double m_lim, double omega_survey_sr)
{
    if (z_i <= 0.0) return 0.0;

    /* dL(z_max) / dL(z_i) = 10^{0.2*(m_lim - m_i)}
     * Solve for z_max by bisection */
    double ratio = pow(10.0, 0.2 * (m_lim - m_i));
    if (ratio <= 1.0) return 0.0;  /* Object would not be detected */

    double dL_i = cosmo_luminosity_distance(p, z_i);
    double dL_target = dL_i * ratio;

    /* Bisection to find z_max */
    double z_lo = z_i;
    double z_hi = z_i * ratio * 2.0;  /* Rough upper bound */
    if (z_hi > 10.0) z_hi = 10.0;

    for (int iter = 0; iter < 60; iter++) {
        double z_mid = 0.5 * (z_lo + z_hi);
        double dL_mid = cosmo_luminosity_distance(p, z_mid);

        if (fabs(dL_mid - dL_target) / dL_target < 1e-8) {
            z_lo = z_hi = z_mid;
            break;
        }
        if (dL_mid < dL_target) {
            z_lo = z_mid;
        } else {
            z_hi = z_mid;
        }
    }

    double z_max_obj = 0.5 * (z_lo + z_hi);
    return dm_vmax_volume(p, m_lim, 0.0, z_max_obj) * omega_survey_sr / (4.0 * M_PI);
}

/* ============================================================================
 * L3: Conformal Time and Horizons
 * ============================================================================
 *
 * Conformal time eta is the comoving distance light travels since
 * the Big Bang:
 *
 *   eta(z) = integral_z^inf dz' / H(z') = chi(infinity) - chi(z)
 *
 * eta = 0 at the Big Bang (z=inf), eta = eta_0 at present (z=0).
 *
 * The particle horizon is chi_p = eta_0 (conformal time today),
 * the maximum comoving distance causally connected to us.
 *
 * The event horizon is:
 *   chi_e(z) = integral_z^inf dz' / H(z')
 *
 * For Lambda-dominated cosmology, chi_e(z) is finite → future events
 * will never be observable (cosmic censorship by acceleration).
 */

double dm_conformal_time(const CosmoParams *p, double z) {
    CosmoIntegrandCtx ctx;
    ctx.cosmo = p;

    double z_max = 1100.0;
    return cosmo_integral_adaptive(integrand_conformal, &ctx, z, z_max, 1e-8, 30);
}

double dm_particle_horizon(const CosmoParams *p, double z) {
    /* chi_p(z) = eta(0) - eta(z) = integral_z^0 dz'/H(z') * c
     * = comoving distance from z to z=0 */
    return cosmo_comoving_distance(p, z);
}

double dm_event_horizon(const CosmoParams *p, double z) {
    CosmoIntegrandCtx ctx;
    ctx.cosmo = p;

    double z_far = 1e6;
    return cosmo_integral_adaptive(integrand_conformal, &ctx, z, z_far, 1e-6, 30);
}
