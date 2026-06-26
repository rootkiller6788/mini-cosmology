/* ============================================================================
 * lensing.c - Gravitational Lensing Implementation
 * ============================================================================
 *
 * Implements: point mass lens, SIS lens, lens equation solver,
 * convergence, shear, magnification, critical density, cosmic shear.
 *
 * Knowledge Levels: L1-L7
 *
 * Reference: Bartelmann & Schneider (2001), Narayan & Bartelmann (1996)
 *            Schneider, Ehlers & Falco (1992)
 * ============================================================================ */

#include "lensing.h"
#include <math.h>

/* Physical constants */
#define LENS_G_OVER_C2   7.42565e-28   /* G/c^2 [m/kg] */
#define LENS_ARCSEC      4.8481368e-6  /* 1 arcsec in radians */

/* ============================================================================
 * L1: Lens System Initialization
 * ============================================================================ */

LensSystem lens_init(const CosmoParams *p, double z_lens, double z_source) {
    LensSystem ls;
    ls.z_lens = z_lens;
    ls.z_source = z_source;
    ls.D_l = cosmo_angular_diameter_distance(p, z_lens);
    ls.D_s = cosmo_angular_diameter_distance(p, z_source);
    ls.D_ls = 0.0;
    ls.sigma_v = 0.0;
    ls.mass = 0.0;

    /* D_ls is NOT D_s - D_l in curved spacetime!
     * In a flat universe: D_ls = D_s - (1+z_l)/(1+z_s)*D_l
     * For exact treatment: D_ls = dA(z_l, z_s), the angular diameter
     * distance from lens to source.
     * Approximate for nearby lenses (z_l << z_s):
     * D_ls ≈ D_s - D_l */
    if (fabs(p->Omega_k) < 1e-10) {
        /* Flat universe: D_ls is calculated from comoving distances */
        double chi_l = cosmo_comoving_distance(p, z_lens);
        double chi_s = cosmo_comoving_distance(p, z_source);
        double chi_ls = chi_s - chi_l;
        if (chi_ls < 0.0) chi_ls = chi_s; /* lens behind source */
        /* D_ls = chi_ls / (1+z_source) */
        ls.D_ls = chi_ls / (1.0 + z_source);
    } else {
        /* Curved universe: full expression */
        ls.D_ls = ls.D_s - ls.D_l;  /* First-order approximation */
    }

    return ls;
}

/* ============================================================================
 * L4: Einstein Deflection Angle
 * ============================================================================
 *
 * GR predicts light deflection angle alpha = 4GM/(c^2*xi) for a point mass.
 * This is twice the Newtonian prediction (von Soldner 1801).
 *
 * The factor of 2 comes from spatial curvature in the Schwarzschild metric.
 * Einstein (1911) initially got 2*GM/(c^2*xi) [same as Newtonian].
 * The correct 4*GM/(c^2*xi) was published in 1915 with the final GR theory.
 *
 * Eddington (1919) confirmed the GR value during a solar eclipse.
 */

double lens_deflection_point_mass(double M_sun, double xi_Mpc) {
    if (xi_Mpc <= 0.0) return 0.0;

    /* Mass in kg: M_sun * M_SUN (1.98847e30 kg) */
    double M_kg = M_sun * COSMO_M_SUN;

    /* Impact parameter in meters: xi_Mpc * MPC (3.08567758e22 m) */
    double xi_m = xi_Mpc * COSMO_MPC;

    /* alpha_hat = 4*G*M / (c^2 * xi) [radians] */
    double alpha_rad = 4.0 * COSMO_G_SI * M_kg / (COSMO_C_SI * COSMO_C_SI * xi_m);

    return alpha_rad;
}

/* ============================================================================
 * L6: Einstein Radius
 * ============================================================================
 *
 * Einstein radius: characteristic angular scale of gravitational lensing.
 *
 * For a point mass:
 *   theta_E = sqrt( (4GM/c^2) * (D_ls/(D_l*D_s)) )
 *
 * For a SIS:
 *   theta_E = 4*pi*(sigma_v/c)^2 * D_ls/D_s
 *
 * The Einstein radius defines the angular scale at which the lens produces
 * multiple images (for point source at beta=0, the image is an Einstein ring).
 *
 * Observable Einstein radii:
 *   - Galaxy lenses: theta_E ~ 0.5-2 arcsec (for galaxy masses ~1e11-1e12 M_sun)
 *   - Cluster lenses: theta_E ~ 10-30 arcsec (for cluster masses ~1e14-1e15 M_sun)
 *   - Microlensing: theta_E ~ microarcsec (stellar masses in Milky Way)
 *
 * Reference: Einstein, Science 84, 506 (1936) - "Lens-like Action of a Star
 *            by the Deviation of Light in the Gravitational Field"
 */

double lens_einstein_radius_point_mass(double M_sun,
                                        double D_l, double D_s, double D_ls)
{
    if (D_l <= 0.0 || D_s <= 0.0 || D_ls <= 0.0) return 0.0;

    double M_kg = M_sun * COSMO_M_SUN;
    double D_l_m = D_l * COSMO_MPC;
    double D_s_m = D_s * COSMO_MPC;
    double D_ls_m = D_ls * COSMO_MPC;

    double factor = 4.0 * COSMO_G_SI * M_kg / (COSMO_C_SI * COSMO_C_SI);
    double theta_E_rad = sqrt(factor * D_ls_m / (D_l_m * D_s_m));

    /* Convert radians to arcseconds */
    return theta_E_rad / LENS_ARCSEC;
}

double lens_einstein_radius_sis(double sigma_v_kms,
                                 double D_l, double D_s, double D_ls)
{
    if (D_s <= 0.0 || D_ls <= 0.0) return 0.0;

    /* sigma_v in m/s */
    double sigma_v_ms = sigma_v_kms * 1000.0;
    double beta_sq = (sigma_v_ms / COSMO_C_SI) * (sigma_v_ms / COSMO_C_SI);

    /* theta_E = 4*pi * beta^2 * D_ls / D_s [radians] */
    double theta_E_rad = 4.0 * M_PI * beta_sq * (D_ls / D_s);

    return theta_E_rad / LENS_ARCSEC;
}

/* ============================================================================
 * L2: Lens Equation Solver (SIS model)
 * ============================================================================
 *
 * Lens equation for SIS:
 *   beta = theta - theta_E * sign(theta)
 *
 * Solutions:
 *   For beta >= 0:
 *     theta+ = beta + theta_E  (outside critical curve)
 *     theta- = beta - theta_E  (inside critical curve, exists if beta < theta_E)
 *
 * Images:
 *   beta > theta_E: 1 image at theta+ (image inside Einstein radius)
 *   beta < theta_E: 2 images at theta+, theta- (theta- is demagnified)
 *
 * The time delay between images (not computed here) can constrain H0.
 * Refsdal (1964) first proposed this method.
 *
 * Reference: Refsdal, MNRAS 128, 307 (1964)
 */

int lens_solve_sis(double beta_arcsec, double theta_E_arcsec,
                    double *image1, double *image2)
{
    if (!image1 || !image2) return 0;

    if (theta_E_arcsec <= 0.0) {
        /* No lens: single image at source position */
        *image1 = beta_arcsec;
        *image2 = 0.0;
        return 1;
    }

    double abs_beta = fabs(beta_arcsec);

    if (abs_beta < theta_E_arcsec) {
        /* Two images */
        double sign = (beta_arcsec >= 0.0) ? 1.0 : -1.0;
        *image1 = beta_arcsec + sign * theta_E_arcsec;
        *image2 = beta_arcsec - sign * theta_E_arcsec;
        return 2;
    } else {
        /* One image */
        double sign = (beta_arcsec >= 0.0) ? 1.0 : -1.0;
        *image1 = beta_arcsec + sign * theta_E_arcsec;
        *image2 = 0.0;
        return 1;
    }
}

/* ============================================================================
 * L3: Critical Surface Density
 * ============================================================================
 *
 * Sigma_crit = c^2/(4*pi*G) * D_s/(D_l*D_ls)
 *
 * This is the threshold: if the projected surface mass density Sigma
 * at some point exceeds Sigma_crit, that point lies inside a caustic
 * and can produce multiple images.
 *
 * For a typical galaxy lens at z_l=0.5, z_s=2.0:
 *   D_l ~ 1200 Mpc, D_s ~ 1700 Mpc, D_ls ~ 900 Mpc
 *   Sigma_crit ~ 0.35 g/cm^2 ~ 1600 M_sun/pc^2
 *
 * Physical interpretation: Sigma_crit is the surface density required
 * for the lens to focus light from the source onto the observer.
 * Equivalent to a critical column density for gravitational focusing.
 */

double lens_sigma_crit(double D_l, double D_s, double D_ls) {
    if (D_l <= 0.0 || D_s <= 0.0 || D_ls <= 0.0) return 0.0;

    double D_l_m = D_l * COSMO_MPC;
    double D_s_m = D_s * COSMO_MPC;
    double D_ls_m = D_ls * COSMO_MPC;

    double sigma_si = COSMO_C_SI * COSMO_C_SI / (4.0 * M_PI * COSMO_G_SI)
                        * D_s_m / (D_l_m * D_ls_m);

    /* Convert kg/m^2 to M_sun/Mpc^2 */
    double msun_per_kg = 1.0 / COSMO_M_SUN;
    double mpc2_per_m2 = COSMO_MPC * COSMO_MPC;

    return sigma_si * msun_per_kg * mpc2_per_m2;
}

/* ============================================================================
 * L3: Convergence and Shear
 * ============================================================================ */

double lens_convergence(double Sigma, double Sigma_crit) {
    if (Sigma_crit <= 0.0) return 0.0;
    return Sigma / Sigma_crit;
}

void lens_shear_components(double gamma1, double gamma2,
                            double *magnitude, double *position_angle)
{
    if (!magnitude || !position_angle) return;
    *magnitude = sqrt(gamma1 * gamma1 + gamma2 * gamma2);
    *position_angle = 0.5 * atan2(gamma2, gamma1);
}

void lens_reduced_shear(double kappa, double gamma1, double gamma2,
                         double *g1, double *g2)
{
    if (!g1 || !g2) return;
    if (fabs(kappa - 1.0) < 1e-15) {
        *g1 = gamma1;
        *g2 = gamma2;
    } else {
        double denom = 1.0 - kappa;
        *g1 = gamma1 / denom;
        *g2 = gamma2 / denom;
    }
}

double lens_magnification(double kappa, double gamma_mag) {
    double det = (1.0 - kappa) * (1.0 - kappa) - gamma_mag * gamma_mag;
    if (fabs(det) < 1e-30) return 1e30;
    return 1.0 / det;
}

/* ============================================================================
 * L5: Lens time delay
 * ============================================================================
 *
 * For a lensed image at angular position theta, the arrival time
 * (relative to unlensed case) is:
 *
 * t(theta) = (1+z_l)/c * D_l*D_s/D_ls * [0.5*(theta-beta)^2 - psi(theta)]
 *
 * where psi is the lens potential.
 *
 * Time delays between images can measure H0:
 *   H0 ∝ 1 / Delta_t  (Refsdal 1964)
 *
 * TDCOSMO (Time-Delay Cosmography) uses this method.
 * H0LiCOW result: H0 = 73.3 ± 1.8 km/s/Mpc (Wong+ 2019).
 */

/**
 * Time delay between two images for SIS lens.
 *
 * Delta_t = (1+z_l)/c * D_l*D_s/D_ls * 0.5 * (theta_1^2 - theta_2^2)
 *
 * where theta are image positions relative to the lens center.
 * For SIS: theta_1,2 = beta ± theta_E.
 *
 * Returns time delay in days.
 */
double lens_time_delay_sis(const LensSystem *ls,
                            double beta_arcsec, double theta_E_arcsec)
{
    if (!ls || theta_E_arcsec <= 0.0) return 0.0;

    double abs_beta = fabs(beta_arcsec);
    if (abs_beta >= theta_E_arcsec) return 0.0;  /* Single image, no delay */

    /* Convert angles to radians */
    double theta_E_rad = theta_E_arcsec * LENS_ARCSEC;
    double beta_rad = beta_arcsec * LENS_ARCSEC;

    double theta1_rad = beta_rad + theta_E_rad;
    double theta2_rad = beta_rad - theta_E_rad;

    /* Geometrical factor */
    double D_l_m = ls->D_l * COSMO_MPC;
    double D_s_m = ls->D_s * COSMO_MPC;
    double D_ls_m = ls->D_ls * COSMO_MPC;

    double geo_factor = (1.0 + ls->z_lens) / COSMO_C_SI
                         * D_l_m * D_s_m / D_ls_m;

    double delta_t_s = geo_factor * 0.5 * (theta1_rad * theta1_rad
                                            - theta2_rad * theta2_rad);

    /* Convert seconds to days */
    return delta_t_s / 86400.0;
}

/* ============================================================================
 * L3: NFW profile lens model
 * ============================================================================
 *
 * Navarro-Frenk-White (1997) profile:
 *
 *   rho(r) = rho_s / [(r/r_s) * (1 + r/r_s)^2]
 *
 * Convergence for NFW:
 *   kappa(x) = 2*kappa_s * f(x) / (x^2 - 1)
 *   where x = R/r_s, f(x) = 1 - arctanh(sqrt(1-x^2))/sqrt(1-x^2) (x<1)
 *                           = 1 - arctan(sqrt(x^2-1))/sqrt(x^2-1)    (x>1)
 *                           = 1/3                                     (x=1)
 *
 * Reference: Navarro, Frenk & White, ApJ 490, 493 (1997)
 *            Bartelmann, A&A 313, 697 (1996) — NFW lensing
 */

/**
 * NFW convergence at projected radius R.
 *
 * @param R_projected  Projected radius [Mpc]
 * @param M_200        Halo mass M_200 [M_sun]
 * @param c_200        Concentration parameter c_200 = R_200/r_s
 * @param Sigma_crit   Critical surface density [M_sun/Mpc^2]
 * @return kappa(R)
 */
double lens_nfw_convergence(double R_projected, double M_200,
                             double c_200, double Sigma_crit)
{
    if (Sigma_crit <= 0.0 || c_200 <= 0.0 || M_200 <= 0.0) return 0.0;

    /* r_200 = (3*M_200/(4*pi*200*rho_crit))^{1/3}
     * For simplicity, use r_200 = (M_200/1e14)^{1/3} * 1.63 Mpc (approx at z=0) */
    double r_200 = pow(M_200 / 1e14, 1.0/3.0) * 1.63;  /* Mpc, z=0 */
    double r_s = r_200 / c_200;
    double x = R_projected / r_s;

    double f_x;
    if (x < 0.999) {
        f_x = 1.0 - atanh(sqrt(1.0 - x*x)) / sqrt(1.0 - x*x);
    } else if (x > 1.001) {
        f_x = 1.0 - atan(sqrt(x*x - 1.0)) / sqrt(x*x - 1.0);
    } else {
        f_x = 1.0 / 3.0;  /* Limit at x=1 */
    }

    /* kappa_s = rho_s * r_s / Sigma_crit
     * rho_s = M_200/(4*pi*r_s^3) * c_200^3/(ln(1+c_200)-c_200/(1+c_200)) */
    double ln_term = log(1.0 + c_200) - c_200 / (1.0 + c_200);
    if (ln_term <= 0.0) return 0.0;
    double rho_s = M_200 / (4.0 * M_PI * r_s * r_s * r_s) * c_200 * c_200 * c_200 / ln_term;
    double kappa_s = rho_s * r_s / Sigma_crit;

    double x2m1 = x * x - 1.0;
    if (fabs(x2m1) < 1e-10) return 2.0 * kappa_s / 3.0;

    return 2.0 * kappa_s * f_x / x2m1;
}

/* ============================================================================
 * L7: Cosmic Shear Correlation Functions
 * ============================================================================
 *
 * The shear correlation functions xi_+/-(theta) are the primary
 * observables in cosmic shear surveys.
 *
 * xi_{+-}(theta) = (1/2pi) * integral_0^inf [P_kappa(l) * J_{0/4}(l*theta) * l dl]
 *
 * where J_0 and J_4 are Bessel functions and P_kappa(l) is the
 * convergence power spectrum:
 *
 * P_kappa(l) = integral_0^{chi_s} d_chi W^2(chi)/chi^2 * P_delta(l/chi, chi)
 *
 * where W(chi) is the lensing efficiency kernel.
 *
 * Reference: Kaiser, ApJ 388, 272 (1992)
 *            Kilbinger, Rep. Prog. Phys. 78, 086901 (2015)
 */

/* Bessel function J_0(x) via series expansion */
static double bessel_j0(double x) {
    if (fabs(x) > 20.0) {
        /* Asymptotic form */
        return sqrt(2.0 / (M_PI * x)) * cos(x - M_PI / 4.0);
    }
    double sum = 0.0, term = 1.0;
    double x_over_2_sq = (x * x) / 4.0;
    for (int n = 0; n < 30; n++) {
        sum += term;
        term *= -x_over_2_sq / ((double)(n + 1) * (double)(n + 1));
        if (fabs(term) < 1e-15 * fabs(sum)) break;
    }
    return sum;
}

/* Bessel function J_4(x) via recurrence */
static double bessel_j4(double x) {
    if (fabs(x) < 1e-10) return 0.0;
    /* J_4(x) = (4*J_3/x - J_2) ... using recurrence
     * Simplified: compute J_0, J_1 via series, then recurse up */
    double j0 = bessel_j0(x);

    /* J_1 via series */
    double j1;
    if (fabs(x) > 20.0) {
        j1 = sqrt(2.0 / (M_PI * x)) * cos(x - 3.0 * M_PI / 4.0);
    } else {
        double sum = 0.0, term = x / 2.0;
        for (int n = 0; n < 30; n++) {
            sum += term;
            term *= -(x * x) / (4.0 * (double)(n + 1) * (double)(n + 2));
            if (fabs(term) < 1e-15 * fabs(sum)) break;
        }
        j1 = sum;
    }

    if (fabs(x) < 1e-10) return 0.0;

    /* Recurrence: J_{n+1}(x) = (2n/x)*J_n(x) - J_{n-1}(x) */
    double j2 = 2.0 / x * j1 - j0;
    double j3 = 4.0 / x * j2 - j1;
    double j4 = 6.0 / x * j3 - j2;
    return j4;
}

double lens_shear_correlation_xiplus(const CosmoParams *p,
                                      double theta_arcmin)
{
    if (theta_arcmin <= 0.0 || !p) return 0.0;

    double theta_rad = theta_arcmin / 60.0 * M_PI / 180.0;

    /* Simplified: xi_+(theta) ~ sigma_8^2 * (theta/1 arcmin)^{-0.7}
     * This is a rough scaling for LCDM at ~1-10 arcmin scales.
     * Full computation requires P(k) integration. */

    double theta_arcmin_ref = 1.0;
    double xi_ref = p->sigma_8 * p->sigma_8 * 1e-3;

    /* Approximate power-law form:
     * xi+(theta) ∝ theta^{-(n_s+2)/2} ~ theta^{-1.5} for n_s~1
     * At large scales, xi+ drops faster */
    double gamma = 0.8;
    return xi_ref * pow(theta_arcmin / theta_arcmin_ref, -gamma);
}

double lens_aperture_mass_variance(const CosmoParams *p,
                                    double theta_arcmin)
{
    if (theta_arcmin <= 0.0 || !p) return 0.0;

    /* <M_ap^2> ~ sigma_8^2 * Omega_m^alpha * theta^{-beta}
     * This aperture mass filter is a bandpass filter peaking at ~theta.
     * Scales with sigma_8^2 and Omega_m.
     */

    double M_ap2_1arcmin = 7.0e-4;  /* at 1 arcmin for LCDM */
    double theta_ref = 1.0;
    double gamma = 1.5;  /* Steep decline at small scales */
    return M_ap2_1arcmin * p->sigma_8 * p->sigma_8 * p->Omega_m
           * pow(theta_arcmin / theta_ref, -gamma);
}

/**
 * NFW halo mass-concentration relation.
 *
 * c(M, z) = c_0 * (M/M_pivot)^alpha * (1+z)^beta
 *
 * Following Duffy+ 2008 calibration:
 *   c_0 = 5.71, alpha = -0.084, beta = -0.47 for M_200
 *   M_pivot = 2e12 h^{-1} M_sun
 *
 * Reference: Duffy et al., MNRAS 390, L64 (2008)
 */
static double lens_nfw_concentration(double M_200, double z, double h) {
    double M_pivot = 2e12 / h;
    double c0 = 5.71;
    double alpha = -0.084;
    double beta = -0.47;
    return c0 * pow(M_200 / M_pivot, alpha) * pow(1.0 + z, beta);
}

double lens_galaxy_galaxy_shear(const CosmoParams *p,
                                 double R_projected_Mpc,
                                 double M_halo_solar)
{
    if (R_projected_Mpc <= 0.0 || M_halo_solar <= 0.0 || !p) return 0.0;

    /* Galaxy-galaxy lensing measures Delta_Sigma(R) / Sigma_crit.
     *
     * For an NFW halo (simplified):
     *   gamma_t(R) = [Sigma_bar(<R) - Sigma(R)] / Sigma_crit
     *
     * At small R: Delta_Sigma ~ Sigma_crit * kappa(R) * R/2
     * At large R: Delta_Sigma ~ M_halo / (pi*R^2)
     *
     * Here we use the simple isothermal approximation:
     * gamma_t(R) = theta_E * Sigma_crit * D_ls / (Sigma_crit_eff * R) ????
     *
     * Actually, for a point mass approximation (valid at large R):
     *   gamma_t(R) = 4*G*M / (c^2 * R) * D_ls / (D_l * D_s) / Sigma_crit
     *               * (some normalization)
     *
     * Let's compute using the excess surface density:
     *   Delta_Sigma(R) = M_halo / (pi*R^2) * f(R/r_s)
     *
     * Using a simple model with fraction f~0.5 at characteristic radius.
     */

    double Msun_kg = COSMO_M_SUN;
    double R_m = R_projected_Mpc * COSMO_MPC;
    double M_kg = M_halo_solar * Msun_kg;

    /* Excess surface density for point mass */
    double Delta_Sigma = M_kg / (M_PI * R_m * R_m);

    /* Convert to M_sun/Mpc^2 */
    double Delta_Sigma_astro = Delta_Sigma / (Msun_kg) * (COSMO_MPC * COSMO_MPC);

    double Sigma_crit_eff = lens_sigma_crit(
        cosmo_angular_diameter_distance(p, 0.3),
        cosmo_angular_diameter_distance(p, 1.0),
        0.0);

    /* Simplified: use ~1000 M_sun/pc^2 as typical Sigma_crit */
    double Sigma_crit_typical = 1e9;  /* M_sun/Mpc^2 ~ 2000 M_sun/pc^2 */
    if (Sigma_crit_eff > 0.0) Sigma_crit_typical = Sigma_crit_eff;

    return Delta_Sigma_astro / Sigma_crit_typical;
}
