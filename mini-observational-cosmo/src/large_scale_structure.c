/* ============================================================================
 * large_scale_structure.c - Large-Scale Structure Implementation
 * ============================================================================
 *
 * Implements: power spectrum, transfer functions, correlation function,
 * BAO, RSD, galaxy bias, Limber approximation, Schechter LF, halo MF.
 *
 * Knowledge Levels: L1-L6
 *
 * Reference: Peacock (1999), Dodelson & Schmidt (2020) Ch. 8-11
 *            Eisenstein & Hu (1998), Cole+ (2005)
 * ============================================================================ */

#include "large_scale_structure.h"
#include <math.h>
#include <string.h>

/* ============================================================================
 * L4: Transfer Functions
 * ============================================================================
 */

double lss_transfer_function_bbks(double k, const CosmoParams *p) {
    if (k <= 0.0 || !p) return 0.0;

    double h = cosmo_little_h(p);
    /* Gamma = Omega_m * h for zero-baryon model;
     * with baryons: Gamma = Omega_m*h*exp(-Omega_b*(1+sqrt(2h)/Omega_m)) */
    double Gamma = p->Omega_m * h;
    double q = k / (Gamma * h);

    if (q < 1e-10) return 1.0;

    double num = log(1.0 + 2.34 * q) / (2.34 * q);
    double q2 = q * q;
    double q3 = q2 * q;
    double q4 = q2 * q2;
    double denom = 1.0 + 3.89 * q + 16.1 * 16.1 * q2
                   + 5.46 * 5.46 * 5.46 * 5.46 * q3
                   + 6.71 * 6.71 * 6.71 * 6.71 * q4;
    return num * pow(denom, -0.25);
}

double lss_transfer_function_eh(double k, const CosmoParams *p) {
    if (k <= 0.0 || !p) return 0.0;

    /* Eisenstein & Hu (1998) fitting formula with baryon acoustic features.
     *
     * The full EH formula is quite complex. Here we implement the
     * zero-baryon CDM transfer function and add the BAO wiggles
     * via a sinusoidal modulation.
     *
     * T(k) = T_CDM(k) * [1 + A_baryon * sin(k*s + phi)]
     *
     * where s = sound horizon at drag epoch.
     */

    /* CDM-only transfer function */
    double h = cosmo_little_h(p);
    double Gamma = p->Omega_m * h;
    double q = k / (Gamma * h);

    if (q < 1e-10) return 1.0;

    double num = log(1.0 + 2.34 * q) / (2.34 * q);
    double q2 = q * q;
    double denom = 1.0 + 3.89 * q + pow(16.1 * q, 2.0)
                   + pow(5.46 * q, 3.0) + pow(6.71 * q, 4.0);
    double T_cdm = num * pow(denom, -0.25);

    /* Add baryon oscillations.
     * The BAO wiggles amplitude ~ Omega_b/Omega_m ~ 0.15
     * The wiggles are a decaying sinusoid in k.
     */
    double Omega_b = 0.049; /* Planck 2018 baryon density */
    double f_baryon = Omega_b / p->Omega_m;
    double s = 147.0;  /* sound horizon in Mpc (approximate) */

    /* BAO wiggles: A * sin(k*s) * exp(-(k/k_silk)^2)
     * where k_silk is the Silk damping scale */
    double k_silk = 0.3;  /* h/Mpc, Silk damping scale */
    double bao_mod = 1.0 + f_baryon * sin(k * s) * exp(-(k/k_silk) * (k/k_silk));

    return T_cdm * bao_mod;
}

/* ============================================================================
 * L1: Linear Matter Power Spectrum
 * ============================================================================
 *
 * P(k, z) = T^2(k) * P_prim(k) * D^2(z)
 *
 * P_prim(k) = (2*pi^2/k^3) * A_s * (k/k_pivot)^{n_s-1}
 *
 * The power spectrum has characteristic features:
 *   - Turnover at k_eq ~ 0.01 h/Mpc (horizon at matter-radiation equality)
 *   - BAO wiggles at k ~ 0.05-0.3 h/Mpc
 *   - Peak at k ~ 0.02 h/Mpc
 *
 * Normalization: sigma_8 = RMS fluctuation in 8 Mpc/h spheres.
 */

double lss_linear_power_spectrum(const CosmoParams *p, double k, double z) {
    if (k <= 0.0 || !p) return 0.0;

    double k_pivot = 0.05;  /* Planck pivot scale [Mpc^{-1}] */

    /* Primordial power spectrum amplitude:
     * The normalization A_s relates to sigma_8 via:
     * sigma_8^2 = integral P(k) * W^2(k*8) * k^2 dk / (2*pi^2)
     *
     * For now, we use a simplified normalization scheme:
     * A_s is encoded in sigma_8. We scale the power spectrum
     * so that sigma(R=8Mpc/h, z=0) = sigma_8.
     */

    double T_k = lss_transfer_function_bbks(k, p);
    double D_z = cosmo_growth_factor_D(p, z);

    /* P_prim(k) = (2*pi^2/k^3) * Delta_R^2 * (k/k_pivot)^{n_s-1}
     * Delta_R^2 = A_s (primordial curvature perturbation amplitude)
     *
     * For Planck: A_s = 2.1e-9 → Delta_R^2 = A_s.
     * P(k) = (2*pi^2/k^3) * Delta_R^2(k_pivot) * (k/k_pivot)^{n_s-1}
     *
     * We estimate A_s from sigma_8.
     * Approximately: A_s ~ 2.0e-9 * (sigma_8/0.81)^2
     */
    double A_s_est = 2.1e-9 * (p->sigma_8 / 0.81) * (p->sigma_8 / 0.81);

    double P_prim = (2.0 * M_PI * M_PI / (k * k * k))
                     * A_s_est
                     * pow(k / k_pivot, p->n_s - 1.0);

    return P_prim * T_k * T_k * D_z * D_z;
}

/* ============================================================================
 * L1: Two-Point Correlation Function
 * ============================================================================
 *
 * xi(r) = (1/2pi^2) * integral_0^inf P(k) * sin(kr)/(kr) * k^2 dk
 *
 * This is the inverse Fourier transform of the power spectrum.
 *
 * For a power-law P(k) ∝ k^n:
 *   xi(r) ∝ r^{-(n+3)}
 *
 * Observed galaxy xi(r):
 *   xi(r) = (r/r0)^{-gamma}, gamma ≈ 1.8, r0 ≈ 5 h^{-1} Mpc
 *
 * The BAO feature appears as a bump at r ~ 105 h^{-1} Mpc in xi(r).
 * This was detected by SDSS and 2dFGRS (Eisenstein+ 2005).
 */

double lss_correlation_function(const CosmoParams *p, double r_mpch, double z) {
    if (r_mpch <= 0.0 || !p) return 0.0;

    /* Integrate P(k) * sin(kr)/(kr) * k^2 dk using Simpson on log-k grid.
     *
     * k range: 1e-4 to 1e2 h/Mpc
     */

    int nk = 200;
    double k_min = 1e-4;
    double k_max = 1e2;
    double dlogk = (log10(k_max) - log10(k_min)) / (double)(nk - 1);

    double integral = 0.0;

    for (int i = 0; i < nk; i++) {
        double k = k_min * pow(10.0, i * dlogk);
        double Pk = lss_linear_power_spectrum(p, k, z);
        double kr = k * r_mpch;
        double sinc;
        if (kr < 1e-8) {
            sinc = 1.0 - kr * kr / 6.0;
        } else {
            sinc = sin(kr) / kr;
        }
        double dk = k * log(10.0) * dlogk;

        integral += Pk * sinc * k * k * dk;
    }

    return integral / (2.0 * M_PI * M_PI);
}

double lss_angular_correlation(const CosmoParams *p,
                                double theta_arcmin, double z_mean)
{
    if (theta_arcmin <= 0.0 || !p) return 0.0;

    /* Limber approximation: project xi(r) to w(theta).
     *
     * w(theta) = integral dz N^2(z) * integral du xi(sqrt(u^2 + chi^2*theta^2))
     *
     * For a narrow redshift slice at z_mean:
     * w(theta) ≈ integral_{-inf}^{inf} xi( sqrt(r_perp^2 + r_par^2) ) dr_par
     *
     * where r_perp = chi(z_mean) * theta.
     */

    double chi = cosmo_comoving_distance(p, z_mean);
    double r_perp = chi * theta_arcmin / 60.0 * M_PI / 180.0;  /* radians → dimensionless */

    /* For steep xi(r) ∝ r^{-gamma}, the projection integral gives
     * w(theta) ∝ theta^{1-gamma}
     *
     * With gamma = 1.8: w(theta) ∝ theta^{-0.8} */

    double gamma = 1.8;
    double r0 = 5.0 / cosmo_little_h(p);  /* Mpc */

    return pow(r_perp / r0, 1.0 - gamma);
}

/* ============================================================================
 * L2: Baryon Acoustic Oscillations
 * ============================================================================
 */

double lss_sound_horizon_drag(const CosmoParams *p) {
    if (!p) return 0.0;

    /* Sound horizon at drag epoch:
     *
     * r_d = integral_{z_drag}^{inf} c_s(z) / H(z) dz
     *
     * where c_s(z) = c / sqrt(3*(1+R)) is the sound speed, and
     * R = 3*rho_b/(4*rho_gamma) ≈ 3*Omega_b/(4*Omega_gamma)*(1+z)^{-1}
     *
     * z_drag ~ 1059 (Planck 2018) — redshift when baryons decouple
     * from photons (slightly after recombination, z_* ~ 1090).
     *
     * Approximate fitting formula (Eisenstein & Hu 1998):
     * r_d ≈ 55.154 * exp(-72.3*(Omega_nu*h^2+0.0006)^2)
     *        / (Omega_m*h^2)^{0.25351} / (Omega_b*h^2)^{0.12807}  [Mpc]
     *
     * For Planck 2018: r_d ≈ 147.09 ± 0.26 Mpc.
     */

    double h = cosmo_little_h(p);
    double Omh2 = p->Omega_m * h * h;
    double Obh2 = 0.0224; /* Planck 2018: Omega_b * h^2 = 0.0224 */

    /* EH98 fitting formula for r_d */
    double b1 = 0.313 * pow(Omh2, -0.419) * (1.0 + 0.607 * pow(Omh2, 0.674));
    double b2 = 0.238 * pow(Omh2, 0.223);
    double z_d = 1291.0 * pow(Omh2, 0.251) / (1.0 + 0.659 * pow(Omh2, 0.828))
                 * (1.0 + b1 * pow(Obh2, b2));

    /* Sound horizon integral */
    double c = COSMO_C_KMS;
    double r_d = 0.0;

    /* c_s(z) = c / sqrt(3*(1 + R(z)))
     * R(z) = 3*Obh2/(4*0.000024) * (1+z)^{-1}  [approximate]
     * Let's compute via trapezoidal integration from z_d to 10*z_d */
    double z_hi = z_d * 10.0;
    int n_steps = 500;
    double dlogz = (log(z_hi) - log(z_d)) / (double)n_steps;

    for (int i = 0; i < n_steps; i++) {
        double logz = log(z_d) + i * dlogz;
        double z = exp(logz);
        double Hz = cosmo_hubble_z(p, z);
        if (Hz <= 0.0) continue;

        /* R = 3*rho_b / (4*rho_gamma)
         * rho_b ∝ (1+z)^3, rho_gamma ∝ (1+z)^4
         * R(z) = R_0 / (1+z) where R_0 = 3*Omega_b/(4*Omega_gamma) */
        double R_0 = 3.0 * Obh2 / (4.0 * 2.473e-5);  /* Omega_gamma*h^2 = 2.473e-5 */
        double R_z = R_0 / (1.0 + z);
        double c_s = c / sqrt(3.0 * (1.0 + R_z));

        double dz = z * log(10.0) * dlogz;
        r_d += c_s / Hz * dz;
    }

    return r_d;
}

double lss_bao_dv(const CosmoParams *p, double z) {
    if (z <= 0.0 || !p) return 0.0;

    double D_M = cosmo_transverse_comoving_distance(p, z);
    double D_H = COSMO_C_KMS / cosmo_hubble_z(p, z);

    /* D_V(z) = [z * D_M^2(z) * D_H(z)]^{1/3}
     *
     * This is the "isotropized" distance that BAO surveys measure
     * when signal-to-noise is insufficient to separate transverse
     * and radial modes.
     *
     * Reference: Eisenstein+ (SDSS), ApJ 633, 560 (2005)
     */
    return pow(z * D_M * D_M * D_H, 1.0 / 3.0);
}

double lss_alcock_paczynski_F(const CosmoParams *p, double z) {
    if (z <= 0.0 || !p) return 0.0;

    double D_A = cosmo_angular_diameter_distance(p, z);
    double Hz = cosmo_hubble_z(p, z);

    /* F_AP = (1+z) * D_A(z) * H(z) / c
     * In true cosmology, F_AP = 1 for isotropic features.
     * Deviation → wrong assumed cosmology. */
    return (1.0 + z) * D_A * Hz / COSMO_C_KMS;
}

/* ============================================================================
 * L4: Redshift-Space Distortions (Kaiser Effect)
 * ============================================================================
 *
 * Peculiar velocities distort the observed galaxy distribution in
 * redshift space. On large scales (linear regime), galaxies appear
 * to stream toward overdensities, squashing structure along the
 * line of sight ("Kaiser effect", or "finger-of-God" elongation
 * on small scales within virialized halos).
 *
 * P_s(k, mu) = (b + f*mu^2)^2 * P_r(k) * exp(-k^2*mu^2*sigma_v^2)
 *
 * where the exponential term accounts for nonlinear FoG damping.
 *
 * Multipole expansion:
 *   P_l(k) = (2l+1)/2 * integral_{-1}^{+1} P_s(k, mu) * L_l(mu) dmu
 *
 * Monopole: P_0(k) = (b^2 + 2/3*b*f + 1/5*f^2) * P_r(k)
 * Quadrupole: P_2(k) = (4/3*b*f + 4/7*f^2) * P_r(k)
 * Hexadecapole: P_4(k) = (8/35*f^2) * P_r(k)
 */

double lss_rsd_power_multipole(const CosmoParams *p, double k,
                                double z, double bias, int ell)
{
    if (k <= 0.0 || !p) return 0.0;

    double P_r = lss_linear_power_spectrum(p, k, z);
    double f = cosmo_growth_rate_f(p, z);

    switch (ell) {
        case 0: /* Monopole */
            return (bias * bias + 2.0/3.0 * bias * f + 1.0/5.0 * f * f) * P_r;
        case 2: /* Quadrupole */
            return (4.0/3.0 * bias * f + 4.0/7.0 * f * f) * P_r;
        case 4: /* Hexadecapole */
            return (8.0/35.0 * f * f) * P_r;
        default:
            return 0.0;
    }
}

/* ============================================================================
 * L2: Galaxy Bias Models
 * ============================================================================
 */

double lss_galaxy_bias_linear(const CosmoParams *p, double M_min_solar, double z) {
    if (M_min_solar <= 0.0 || !p) return 1.0;

    /* Peak-background split bias (Mo & White 1996):
     *
     * b(M,z) = 1 + (nu^2 - 1)/delta_c
     *
     * where nu = delta_c / sigma(M,z) is the peak height,
     * delta_c = 1.686 (spherical collapse threshold).
     *
     * sigma(M) is the RMS mass fluctuation on scale R = (3M/4pi*rho_bar)^{1/3}.
     */

    double delta_c = 1.686;

    /* sigma(M,z): approximate as
     * sigma(M,z) = sigma_8 * (M/M_8)^{-alpha} * D(z)
     * where M_8 = 4pi/3 * rho_crit * Omega_m * (8/h)^3
     * and alpha ≈ (n_s+3)/6 */
    double h = cosmo_little_h(p);
    double rho_mean = cosmo_rho_crit(p) * p->Omega_m;
    double M_8 = 4.0 * M_PI / 3.0 * rho_mean * pow(8.0 / h, 3.0);
    double alpha = (p->n_s + 3.0) / 6.0;

    double sigma_M = p->sigma_8 * pow(M_min_solar / M_8, -alpha)
                      * cosmo_growth_factor_D(p, z);

    if (sigma_M <= 0.0) return 1.0;
    double nu = delta_c / sigma_M;

    return 1.0 + (nu * nu - 1.0) / delta_c;
}

double lss_galaxy_bias_scale_dependent(const CosmoParams *p,
                                        double k, double M_min_solar, double z)
{
    double b_lin = lss_galaxy_bias_linear(p, M_min_solar, z);

    /* Scale-dependent correction from higher-derivative bias:
     * b(k) = b_0 + b_1*k^2 + O(k^4)
     *
     * b_1 ~ -R_halo^2 * (b_0 - 1) (negative for large halos)
     *
     * where R_halo is the Lagrangian radius of the halo.
     */
    double h = cosmo_little_h(p);
    double rho_mean = cosmo_rho_crit(p) * p->Omega_m;
    double R_halo = pow(3.0 * M_min_solar / (4.0 * M_PI * rho_mean), 1.0/3.0);

    /* Convert to Mpc (rho_crit in kg/m^3, M in M_sun) */
    double R_halo_Mpc = R_halo * COSMO_MPC / COSMO_PC;  /* Approximate scaling */

    /* Scale-dependent correction */
    double b1 = -R_halo_Mpc * R_halo_Mpc * (b_lin - 1.0);

    return b_lin + b1 * k * k;
}

/* ============================================================================
 * L3: Limber Approximation
 * ============================================================================
 *
 * The Limber (1953) approximation relates the 3D power spectrum P(k,z)
 * to the 2D angular power spectrum C_l:
 *
 * C_l = integral dz (H(z)/c) * [W(z)/chi(z)]^2 * P(k=l/chi(z), z)
 *
 * Valid for l >> 1 where the spherical Bessel function j_l(kr) projects
 * power from a narrow shell near r ~ chi(z) and k ~ l/chi(z).
 *
 * For galaxy clustering with selection function dN/dz(z):
 *   W(z) = dN/dz * H(z)/c
 *
 * For weak lensing (source at z_s):
 *   W(z) = (3/2)*Omega_m*H0^2/c^2 * chi(z)*chi(z_s-z)/chi(z_s) * (1+z)
 */

/* Gaussian window function for testing */
typedef struct {
    double z0, sigma_z;
} GaussianWindow;

static double gaussian_window(double z, void *params) {
    GaussianWindow *gw = (GaussianWindow *)params;
    double dz = (z - gw->z0) / gw->sigma_z;
    return exp(-0.5 * dz * dz) / (gw->sigma_z * sqrt(2.0 * M_PI));
}

double lss_limber_Cl(const CosmoParams *p, int l,
                      double (*window)(double z, void *params),
                      void *window_params)
{
    if (l <= 0 || !p) return 0.0;

    /* Integrate over redshift */
    double z_min = 0.01;
    double z_max = 5.0;
    int n_z = 100;

    double Cl = 0.0;
    double dz = (z_max - z_min) / (double)n_z;

    for (int i = 0; i < n_z; i++) {
        double z = z_min + (i + 0.5) * dz;
        double chi = cosmo_comoving_distance(p, z);
        double Hz = cosmo_hubble_z(p, z);
        if (chi <= 0.0 || Hz <= 0.0) continue;

        double Wz = (window != NULL) ? window(z, window_params) : 1.0;
        double k = (double)l / chi;
        double Pk = lss_linear_power_spectrum(p, k, z);

        Cl += Hz / COSMO_C_KMS * Wz * Wz / (chi * chi) * Pk * dz;
    }

    return Cl;
}

/* ============================================================================
 * L6: Schechter Luminosity Function
 * ============================================================================
 *
 * phi(L) dL = phi_star * (L/L_star)^alpha * exp(-L/L_star) * dL/L_star
 *
 * In magnitude form:
 * phi(M) dM = 0.4*ln(10) * phi_star * [10^{0.4(M_star-M)}]^{alpha+1}
 *             * exp[-10^{0.4(M_star-M)}] dM
 *
 * Typical r-band values (SDSS):
 *   phi_star = 1.49e-2 h^3 Mpc^{-3}
 *   M_star = -20.44 + 5*log10(h)
 *   alpha = -1.05
 *
 * Reference: Schechter, ApJ 203, 297 (1976)
 */

double lss_schechter_lf(double L, double phi_star, double L_star, double alpha) {
    if (L <= 0.0 || L_star <= 0.0) return 0.0;

    double x = L / L_star;
    return phi_star * pow(x, alpha) * exp(-x) / L_star;
}

/**
 * Schechter LF integrated: number density above L_min.
 *
 * n(>L_min) = integral_{L_min}^{inf} phi(L) dL
 *            = phi_star * Gamma(alpha+1, L_min/L_star)
 *
 * where Gamma(s,x) is the upper incomplete gamma function.
 */
double lss_schechter_integrated(double L_min, double phi_star,
                                 double L_star, double alpha)
{
    if (L_min <= 0.0 || L_star <= 0.0) return 0.0;

    /* Upper incomplete gamma via series */
    double x = L_min / L_star;
    double s = alpha + 1.0;

    /* Use continued fraction for Gamma(s,x) */
    double a0 = 1.0;
    double b0 = x + 1.0 - s;
    double A1 = 1.0, B1 = b0;
    double A2, B2;

    /* Lentz-Thompson continued fraction */
    double tiny = 1e-30;
    double f = A1 / B1;
    double C = A1 / tiny;
    double D = 1.0 / B1;

    for (int n = 1; n < 100; n++) {
        double an = -(double)n * ((double)n - s);
        double bn = x + 2.0 * (double)n + 1.0 - s;

        D = bn + an * D;
        if (fabs(D) < tiny) D = tiny;
        C = bn + an / C;
        if (fabs(C) < tiny) C = tiny;
        D = 1.0 / D;

        double Delta = C * D;
        f *= Delta;

        if (fabs(Delta - 1.0) < 1e-12) break;
    }

    /* Gamma(s,x) = x^s * exp(-x) * f */
    double gamma_s_x = pow(x, s) * exp(-x) * f;

    return phi_star * gamma_s_x;
}

/* ============================================================================
 * L5: Halo Mass Function
 * ============================================================================
 *
 * Press-Schechter (1974): Fraction of mass in halos above M is
 * related to the fraction of the density field above the collapse
 * threshold delta_c.
 *
 * f(>M) = erfc( nu/sqrt(2) )
 *
 * where nu = delta_c / sigma(M).
 *
 * The mass function (Sheth-Tormen 1999, improved fit):
 * dn/dM = (rho_bar/M) * f(nu) * d ln sigma^{-1} / dM
 *
 * f_ST(nu) = A * sqrt(2*a/pi) * [1 + (a*nu^2)^{-p}] * nu * exp(-a*nu^2/2)
 *
 * A = 0.3222, a = 0.707, p = 0.3 (from simulations).
 */

double lss_halo_mass_function(const CosmoParams *p, double M_solar, double z) {
    if (M_solar <= 0.0 || !p) return 0.0;

    double delta_c = 1.686;
    double rho_bar = cosmo_rho_crit(p) * p->Omega_m;

    /* sigma(M): RMS fluctuation on mass scale M */
    double h = cosmo_little_h(p);
    double M_8 = 4.0 * M_PI / 3.0 * rho_bar * pow(8.0 / h, 3.0);
    double alpha = (p->n_s + 3.0) / 6.0;

    double sigma_M = p->sigma_8 * pow(M_solar / M_8, -alpha)
                      * cosmo_growth_factor_D(p, z);

    if (sigma_M <= 0.0) return 0.0;

    double nu = delta_c / sigma_M;

    /* Sheth-Tormen multiplicity function f(nu) */
    double A = 0.3222;
    double a = 0.707;
    double p_param = 0.3;

    double anu2 = a * nu * nu;
    double f_nu = A * sqrt(2.0 * anu2 / M_PI)
                  * (1.0 + pow(anu2, -p_param))
                  * nu * exp(-0.5 * anu2);

    /* d ln sigma^{-1} / dM = alpha / M */
    double dln_sigma_inv_dM = alpha / M_solar;

    /* Halos per unit mass per unit volume [M_sun^{-1} Mpc^{-3}] */
    return (rho_bar / (M_solar * M_solar)) * f_nu * dln_sigma_inv_dM * M_solar;
}
