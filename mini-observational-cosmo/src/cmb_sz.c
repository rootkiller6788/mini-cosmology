/* ============================================================================
 * cmb_sz.c - CMB and Sunyaev-Zel'dovich Effect Implementation
 * ============================================================================
 *
 * Implements: CMB temperature, blackbody spectrum, Sachs-Wolfe effect,
 * CMB power spectrum (simplified), acoustic peaks,
 * thermal and kinetic SZ effect, reionization optical depth.
 *
 * Knowledge Levels: L1-L7
 *
 * Reference: Dodelson & Schmidt (2020) Ch. 5-7
 *            Sunyaev & Zel'dovich (1980)
 *            Hu & Dodelson (2002)
 * ============================================================================ */

#include "cmb_sz.h"
#include "large_scale_structure.h"
#include <math.h>

/* Physical constants specific to CMB/SZ */
#define CMB_SIGMA_T_M2       6.65245874e-29  /* Thomson cross-section [m^2] */
#define CMB_M_E_KG           9.10938356e-31  /* Electron mass [kg] */
#define CMB_H_PLANCK         6.62607015e-34  /* Planck constant [J*s] */
#define CMB_HBAR             1.054571817e-34 /* Reduced Planck constant [J*s] */
#define CMB_K_B              1.380649e-23    /* Boltzmann constant [J/K] */

/* ============================================================================
 * L1: CMB Temperature and Blackbody
 * ============================================================================ */

double cmb_temperature_z(const CosmoParams *p, double z) {
    if (!p) return COSMO_T_CMB0 * (1.0 + z);
    return p->T_cmb * (1.0 + z);
}

double cmb_blackbody_intensity(double nu_Hz, double T_K) {
    if (T_K <= 0.0 || nu_Hz <= 0.0) return 0.0;

    double x = CMB_H_PLANCK * nu_Hz / (CMB_K_B * T_K);
    if (x > 700.0) return 0.0;  /* Exponential suppression */
    if (x < 1e-10) {
        /* Rayleigh-Jeans limit: B_nu = 2*kB*T*nu^2/c^2 */
        return 2.0 * CMB_K_B * T_K * nu_Hz * nu_Hz
               / (COSMO_C_SI * COSMO_C_SI);
    }

    double exp_x = exp(x);
    return 2.0 * CMB_H_PLANCK * nu_Hz * nu_Hz * nu_Hz
           / (COSMO_C_SI * COSMO_C_SI) / (exp_x - 1.0);
}

double cmb_photon_number_density(const CosmoParams *p, double z) {
    double T = cmb_temperature_z(p, z);
    /* n_gamma = 2*zeta(3)/pi^2 * (kB*T/(hbar*c))^3
     * zeta(3) = 1.2020569 (Apery's constant) */
    double factor = 2.0 * 1.2020569 / (M_PI * M_PI);
    double thermal_factor = CMB_K_B * T / (CMB_HBAR * COSMO_C_SI);
    return factor * thermal_factor * thermal_factor * thermal_factor;
}

double cmb_energy_density(const CosmoParams *p, double z) {
    double T = cmb_temperature_z(p, z);
    /* rho_gamma = a_rad * T^4
     * a_rad = pi^2*kB^4/(15*hbar^3*c^3) = 7.5657e-16 J/m^3/K^4 */
    double T4 = T * T * T * T;
    return COSMO_A_RAD * T4;
}

/* ============================================================================
 * L2: Sachs-Wolfe Effect
 * ============================================================================
 *
 * On large angular scales (l < 100, theta > 1 degree), CMB temperature
 * anisotropies are dominated by the Sachs-Wolfe effect:
 *
 * (Delta_T/T)_SW = (1/3)*Phi(eta_rec, x_rec)
 *
 * where Phi is the gravitational potential at last scattering.
 *
 * For a scale-invariant primordial spectrum (n_s=1):
 *   l*(l+1)*C_l / (2*pi) = A_s * (something) ≈ constant
 *
 * The SW plateau at low l was first detected by COBE/DMR (Smoot+ 1992).
 *
 * Reference: Sachs & Wolfe, ApJ 147, 73 (1967)
 *            Smoot et al. (COBE), ApJ 396, L1 (1992)
 */

double cmb_sachs_wolfe_amplitude(const CosmoParams *p, double l) {
    if (l <= 0.0) return 0.0;

    /* SW contribution to C_l^{TT} at low l:
     * C_l^{SW} = (2*pi/l/(l+1)) * (delta_H^2/25) * ...
     * where delta_H is the horizon-scale amplitude.
     *
     * delta_H^2 = A_s * 2.95e-9  (approximate conversion) */

    double A_s = 2.1e-9;
    if (p) {
        A_s = 2.1e-9 * (p->sigma_8 / 0.81) * (p->sigma_8 / 0.81);
    }

    /* C_l^{SW} = 2*pi*A_s / (l*(l+1)) * (H0/c)^4 * (approximate)
     * Actually: C_l^{SW} = pi*A_s*Omega_m^{1.54}/l/(l+1) * something
     *
     * Simplified: l*(l+1)*C_l/(2*pi) ≈ 1e-10 (COBE normalization) */

    double ll1 = l * (l + 1.0);
    return 6.0e-10 * A_s / (2.1e-9) / ll1;
}

/* ============================================================================
 * L3+L6: CMB Temperature Power Spectrum
 * ============================================================================
 *
 * The full C_l^{TT} spectrum contains:
 *   1. SW plateau at l < 100
 *   2. Acoustic peaks at l ~ 220, 540, 820, ...
 *   3. Silk damping at l > 2000
 *
 * Here we implement an approximate analytic formula that captures
 * the main features.
 *
 * C_l = A * l^{n_s-1} * exp(-l^2*sigma^2) * [1 + A_b*sin(l*s + phi)]^2 * T(l)
 *
 * where:
 *   A = overall normalization
 *   sigma = Silk damping scale (small, effective at high l)
 *   s = acoustic scale (determines peak spacing)
 *   A_b = baryon amplitude (determines odd/even peak asymmetry)
 *   T(l) = transfer function (SW+ISW+Doppler+...)
 */

double cmb_tt_power_spectrum(const CosmoParams *p, int l) {
    if (l <= 1) return 0.0;

    double ell = (double)l;

    /* Overall amplitude */
    double A_s = 2.1e-9;
    if (p) {
        A_s = 2.1e-9 * (p->sigma_8 / 0.81) * (p->sigma_8 / 0.81);
    }
    double C0 = 8.0e-11;  /* μK^2 at l=10 */

    /* Sachs-Wolfe plateau at low l */
    double sw = 1.0;

    /* Primordial tilt */
    double tilt = pow(ell / 100.0, p ? p->n_s - 1.0 : -0.035);

    /* Acoustic oscillations:
     * Peak at l_A = pi * D_A(z_rec) / r_s(z_rec) */
    double l_A = 220.0;  /* Acoustic scale for LCDM */
    if (p) {
        l_A = cmb_acoustic_peak_position(p, 1);
    }

    /* Damping envelope (Silk damping) */
    double l_damp = 1300.0;
    double damping = exp(-0.5 * (ell / l_damp) * (ell / l_damp));

    /* Baryon loading: enhances odd peaks, suppresses even peaks
     * Result: peak at l~220 is higher than l~540 */
    double Omega_b = 0.049;
    double R = Omega_b / (p ? p->Omega_m : 0.315);
    double baryon_mod = 1.0 + 0.5 * R * cos(2.0 * M_PI * ell / l_A);

    /* Acoustic wave amplitude */
    double acoustic = cos(M_PI * ell / l_A) * baryon_mod;

    /* Combined: C_l = C0 * (l/10)^{n_s-1} * (1 + acoustic)^2 * damping */
    double cl = C0 * tilt * sw * (1.0 + 0.3 * acoustic) * (1.0 + 0.3 * acoustic)
                * damping;

    /* Additional factors for realistic shape:
     * - Rise from l=2 to l~200 (SW → first peak)
     * - Falloff at very low l (cosmic variance) */
    if (ell < l_A) {
        cl *= pow(ell / l_A, 2.0);
    }

    return cl;
}

double cmb_acoustic_peak_position(const CosmoParams *p, int n_peak) {
    if (!p || n_peak < 1) return 0.0;

    /* l_n = n * l_A where l_A = pi * D_A(z_rec) / r_s(z_rec) */

    double z_rec = 1090.0;  /* Redshift of recombination */
    double D_A = cosmo_angular_diameter_distance(p, z_rec);
    double r_s = lss_sound_horizon_drag(p);
    if (r_s <= 0.0) r_s = 147.0;

    double l_A = M_PI * D_A / r_s;
    return (double)n_peak * l_A;
}

/* ============================================================================
 * L4: Sunyaev-Zel'dovich Effect
 * ============================================================================
 *
 * The thermal SZ effect is the inverse Compton scattering of CMB photons
 * by hot electrons in galaxy clusters. This distorts the CMB spectrum
 * in a characteristic way:
 *
 * Delta_I_nu = I_0 * y * g(x)
 *
 * where:
 *   g(x) = x^4*e^x/(e^x-1)^2 * [x/tanh(x/2) - 4]
 *   x = h*nu/(kB*T_cmb)
 *   I_0 = 2*(kB*T_cmb)^3/(h*c)^2
 *
 * The spectral distortion g(x) is:
 *   - Negative (decrement) for x < 3.83 (i.e., nu < 218 GHz at T_cmb=2.725K)
 *   - Positive (increment) for x > 3.83
 *   - Zero at x = 3.83 (218 GHz)
 *
 * This unique spectral signature makes SZ clusters identifiable
 * in multi-frequency CMB data regardless of redshift (unlike
 * X-ray surface brightness which dims as (1+z)^{-4}).
 *
 * Reference: Sunyaev & Zel'dovich, Comm. Ap. Sp. Phys. 4, 173 (1972)
 *            Birkinshaw, Phys. Rep. 310, 97 (1999)
 */

double cmb_sz_compton_y(double n_e_cm3, double T_e_keV,
                         double path_length_kpc)
{
    if (n_e_cm3 <= 0.0 || T_e_keV <= 0.0 || path_length_kpc <= 0.0) return 0.0;

    /* y = (kB*T_e/(m_e*c^2)) * sigma_T * n_e * L
     *
     * n_e in cm^{-3} → m^{-3}: multiply by 1e6
     * T_e in keV → J: multiply by 1.602176634e-16 J/keV (elementary charge * 1000)
     * L in kpc → m: multiply by 3.08567758e19
     */

    double n_e_m3 = n_e_cm3 * 1e6;
    double T_e_J = T_e_keV * 1.602176634e-16;  /* keV to Joules */
    double L_m = path_length_kpc * 3.08567758e19;  /* kpc to meters */

    double tau = CMB_SIGMA_T_M2 * n_e_m3 * L_m;  /* Optical depth */
    double theta_e = CMB_K_B * T_e_J / (CMB_M_E_KG * COSMO_C_SI * COSMO_C_SI);

    /* y = tau * theta_e */
    return tau * theta_e;
}

double cmb_sz_temperature_shift(double y_compton, double nu_GHz, double T_cmb_K) {
    if (T_cmb_K <= 0.0) return 0.0;

    double x = CMB_H_PLANCK * nu_GHz * 1e9 / (CMB_K_B * T_cmb_K);

    /* Spectral function g(x) = x/tanh(x/2) - 4 */
    double tanh_x2 = tanh(x / 2.0);
    if (fabs(tanh_x2) < 1e-15) return 0.0;
    double g_x = x / tanh_x2 - 4.0;

    /* Delta_T/T = y * g(x) */
    return y_compton * g_x;
}

double cmb_sz_y_integrated(double M_500_solar, double z, const CosmoParams *p) {
    if (M_500_solar <= 0.0) return 0.0;

    /* Y_500 ∝ M_500^{5/3} * E(z)^{2/3}
     *
     * Scaling relation from Planck SZ cluster counts:
     * Y_500 = Y_star * (M_500/6e14)^{5/3} * E(z)^{2/3} * (dA(z)/dA_ref)^2
     *
     * Y_star = 1.8e-4 Mpc^2 (Planck 2013)
     *
     * Reference: Planck Collab., A&A 571, A20 (2014)
     */

    double Y_star = 1.8e-4;  /* Mpc^2 */
    double M_pivot = 6e14;   /* M_sun */

    double Ez = 1.0;
    if (p) Ez = cosmo_ez(p, z);

    double Y = Y_star * pow(M_500_solar / M_pivot, 5.0/3.0)
               * pow(Ez, 2.0/3.0);

    /* Y is in Mpc^2 (projected SZ flux). Can be converted to
     * dimensionless y integrated over solid angle:
     * Y_500 = dA(z)^2 * y_integrated
     * → y_integrated = Y_500 / dA(z)^2 */

    return Y;
}

double cmb_sz_kinetic_temperature_shift(double v_peculiar_kms,
                                          double tau_optical)
{
    /* kSZ: Delta_T/T = -beta * tau
     * where beta = v_peculiar / c */
    double beta = v_peculiar_kms / COSMO_C_KMS;
    return -beta * tau_optical;
}

/* ============================================================================
 * L6: Reionization Optical Depth
 * ============================================================================
 *
 * After recombination (z~1090), the universe was neutral. Between
 * z~7-15, the first stars and galaxies reionized the IGM.
 *
 * The Thomson optical depth to CMB photons is:
 *
 * tau = sigma_T * c * integral_0^{z_reion} n_e(z) * dz / ((1+z)*H(z))
 *
 * For instantaneous reionization at z_re with helium fraction Y_He:
 *   n_e(z) = n_H(z) * (1 - Y_He/2) / (1 - Y_He) * (1+z)^3
 *   n_H(z=0) = Omega_b * rho_crit / m_p
 *
 * Planck 2018: tau = 0.054 ± 0.007, z_re = 7.7 ± 0.7
 */

double cmb_optical_depth_reionization(const CosmoParams *p,
                                       double z_reion, double f_esc)
{
    if (z_reion <= 0.0 || !p) return 0.0;

    /* Approximate formula:
     * tau ≈ 0.07 * (Omega_b*h/0.022) * (Omega_m*h^2/0.14)^{-1/2}
     *        * [(1+z_re)^{3/2} - 1]
     *
     * This comes from integrating n_e ~ Omega_b * (1+z)^3 with
     * H(z) ~ H0*sqrt(Omega_m*(1+z)^3) (matter-dominated).
     * f_esc modifies: tau → tau * f_esc (escape fraction). */

    double h = cosmo_little_h(p);
    double Omh2 = p->Omega_m * h * h;
    double Obh2 = 0.0224;  /* Planck 2018 */

    double tau_factor = 0.07 * (Obh2 / 0.022) / sqrt(Omh2 / 0.14);
    double z_term = pow(1.0 + z_reion, 1.5) - 1.0;

    (void)f_esc; /* Reserved for more detailed modeling */

    return tau_factor * z_term;
}

/* ============================================================================
 * L5: CMB Likelihood (simplified)
 * ============================================================================
 *
 * The CMB likelihood for parameter estimation:
 *
 * -2*ln(L) = sum_l (2l+1) * [ln(C_l^th/C_l^obs) + C_l^obs/C_l^th - 1]
 *
 * This approximate (Wishart) likelihood accounts for the fact that
 * each C_l is chi^2-distributed with (2l+1) degrees of freedom.
 *
 * Reference: Verde+ 2003, ApJS 148, 195
 */

/**
 * Compute -2*ln(likelihood) for CMB temperature power spectrum
 * given a theoretical model and observed data.
 *
 * @param p           Cosmological parameters for theory
 * @param l_min       Minimum multipole
 * @param l_max       Maximum multipole
 * @param cl_obs      Observed C_l (length = l_max - l_min + 1)
 * @param cl_obs_err  Error on observed C_l
 * @return -2*ln(Likelihood)
 */
double cmb_likelihood_chi2(const CosmoParams *p,
                            int l_min, int l_max,
                            const double *cl_obs,
                            const double *cl_obs_err)
{
    if (!p || !cl_obs || !cl_obs_err || l_min < 2 || l_max < l_min) return 0.0;

    double chi2 = 0.0;

    for (int l = l_min; l <= l_max; l++) {
        double cl_th = cmb_tt_power_spectrum(p, l);
        double cl_ob = cl_obs[l - l_min];
        double err = cl_obs_err[l - l_min];

        if (err <= 0.0 || cl_th <= 0.0) continue;

        /* Gaussian approximation for high l */
        double diff = (cl_ob - cl_th) / err;
        chi2 += diff * diff;
    }

    return chi2;
}
