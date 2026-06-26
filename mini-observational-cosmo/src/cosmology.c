/* ============================================================================
 * cosmology.c - Core Observational Cosmology Implementation
 * ============================================================================
 *
 * Implements: Friedmann background cosmology, distance measures,
 * growth of structure, numerical integration framework.
 *
 * Knowledge Levels:
 *   L1: CosmoParams, derived quantities (rho_crit, Hubble distance, h)
 *   L2: Distance duality, Etherington reciprocity
 *   L3: Adaptive quadrature, Simpson integration
 *   L4: Friedmann equation, density evolution
 *   L5: Distance integrals (comoving, luminosity, angular diameter)
 *   L6: Growth factor D(z), growth rate f(z), deceleration q(z)
 *
 * Reference: Dodelson & Schmidt (2020), Weinberg (2008), Hogg (1999)
 * ============================================================================ */

#include "cosmology.h"
#include <math.h>
#include <string.h>
#include <float.h>

/* ============================================================================
 * L1: Cosmological Parameter Sets
 * ============================================================================ */

CosmoParams cosmo_params_planck2018(void) {
    CosmoParams p;
    p.H0 = 67.4;
    p.Omega_m = 0.315;
    p.Omega_lambda = 0.685;
    /* Omega_r computed from T_cmb and N_eff:
     * Omega_r = (pi^2/15) * (kB*T_cmb)^4 / (hbar^3*c^5) * 8*pi*G / (3*H0^2)
     * = 4.1837e-5 * h^{-2} for T_cmb=2.725, N_eff=3.046
     * For Planck 2018: h=0.674 → Omega_r ~ 9.2e-5 */
    p.Omega_r = 9.23776e-5;
    p.Omega_k = 0.0;   /* flat prior */
    p.w = -1.0;         /* cosmological constant */
    p.T_cmb = 2.72548;
    p.N_eff = 3.046;
    p.sigma_8 = 0.811;
    p.n_s = 0.965;
    return p;
}

CosmoParams cosmo_params_wmap9(void) {
    CosmoParams p;
    p.H0 = 69.3;
    p.Omega_m = 0.287;
    p.Omega_lambda = 0.713;
    p.Omega_r = 8.6e-5;
    p.Omega_k = 0.0;
    p.w = -1.0;
    p.T_cmb = 2.725;
    p.N_eff = 3.04;
    p.sigma_8 = 0.82;
    p.n_s = 0.96;
    return p;
}

CosmoParams cosmo_params_edS(void) {
    CosmoParams p;
    p.H0 = 70.0;
    p.Omega_m = 1.0;
    p.Omega_lambda = 0.0;
    p.Omega_r = 0.0;
    p.Omega_k = 0.0;
    p.w = -1.0;
    p.T_cmb = 0.0;
    p.N_eff = 0.0;
    p.sigma_8 = 0.0;
    p.n_s = 0.0;
    return p;
}

void cosmo_params_print(const CosmoParams *p) {
    if (!p) return;
    printf("=== Cosmological Parameters ===\n");
    printf("  H0        = %.2f km/s/Mpc\n", p->H0);
    printf("  Omega_m   = %.6f\n", p->Omega_m);
    printf("  Omega_L   = %.6f\n", p->Omega_lambda);
    printf("  Omega_r   = %.6e\n", p->Omega_r);
    printf("  Omega_k   = %.6e\n", p->Omega_k);
    printf("  w         = %.6f\n", p->w);
    printf("  T_cmb     = %.6f K\n", p->T_cmb);
    printf("  N_eff     = %.6f\n", p->N_eff);
    printf("  sigma_8   = %.6f\n", p->sigma_8);
    printf("  n_s       = %.6f\n", p->n_s);
    printf("  age(Gyr)  = %.4f\n", cosmo_age_at_z(p, 0.0));
    printf("===============================\n");
}

/* ============================================================================
 * L1: Derived Cosmological Quantities
 * ============================================================================ */

double cosmo_rho_crit(const CosmoParams *p) {
    /* rho_crit = 3*H0^2/(8*pi*G)
     * H0 in km/s/Mpc → s^{-1}: multiply by h_100 = 3.24077929e-18
     * rho_crit [M_sun/Mpc^3] = 3*(H0*h_100)^2/(8*pi*G) * pc^5/(M_sun^2) */
    double H0_s = p->H0 * COSMO_H_100;  /* H0 in s^{-1} */
    return 3.0 * H0_s * H0_s / (8.0 * M_PI * COSMO_G_SI);
}

double cosmo_hubble_distance(const CosmoParams *p) {
    /* DH = c / H0 [Mpc] */
    return COSMO_C_KMS / p->H0;
}

double cosmo_hubble_time(const CosmoParams *p) {
    /* tH = 1 / H0 [Gyr]
     * H0 [km/s/Mpc] → H0 [s^{-1}] = H0 * 100 * h_100
     * But careful: 1/(H0*h_100) gives seconds */
    double H0_s = p->H0 * COSMO_H_100;
    return (1.0 / H0_s) / COSMO_GYR;
}

double cosmo_little_h(const CosmoParams *p) {
    return p->H0 / 100.0;
}

/* ============================================================================
 * L4: Friedmann Equation - E(z) and H(z)
 * ============================================================================ */

double cosmo_ez(const CosmoParams *p, double z) {
    double zp1 = 1.0 + z;
    double zp1_2 = zp1 * zp1;
    double zp1_3 = zp1_2 * zp1;
    double zp1_4 = zp1_2 * zp1_2;

    double term_r = p->Omega_r * zp1_4;
    double term_m = p->Omega_m * zp1_3;
    double term_k = p->Omega_k * zp1_2;
    double term_l = (p->w == -1.0) ? p->Omega_lambda :
        p->Omega_lambda * pow(zp1, 3.0 * (1.0 + p->w));

    double E2 = term_r + term_m + term_k + term_l;

    if (E2 <= 0.0) {
        /* Universe is collapsing or parameters are unphysical */
        return 0.0;
    }
    return sqrt(E2);
}

double cosmo_hubble_z(const CosmoParams *p, double z) {
    return p->H0 * cosmo_ez(p, z);
}

double cosmo_omega_mz(const CosmoParams *p, double z) {
    double zp1 = 1.0 + z;
    double Ez = cosmo_ez(p, z);
    if (Ez <= 0.0) return 0.0;
    return p->Omega_m * zp1 * zp1 * zp1 / (Ez * Ez);
}

double cosmo_omega_lambdaz(const CosmoParams *p, double z) {
    double Ez = cosmo_ez(p, z);
    if (Ez <= 0.0) return 0.0;
    double zp1 = 1.0 + z;
    double term_l = p->Omega_lambda * pow(zp1, 3.0 * (1.0 + p->w));
    return term_l / (Ez * Ez);
}

double cosmo_omega_kz(const CosmoParams *p, double z) {
    double zp1 = 1.0 + z;
    double Ez = cosmo_ez(p, z);
    if (Ez <= 0.0) return 0.0;
    return p->Omega_k * zp1 * zp1 / (Ez * Ez);
}

/* ============================================================================
 * L3: Numerical Integration Framework
 * ============================================================================ */

/* Integrand wrapper for cosmological distance integrals */
typedef struct {
    const CosmoParams *cosmo;
    int integrand_type;   /* 0: 1/E(z), 1: 1/(E(z)*(1+z)), 2: chi(z)/E(z) */
} CosmoIntegrand;

static double integrand_1_over_Ez(double z, void *params) {
    CosmoIntegrand *ci = (CosmoIntegrand *)params;
    double Ez = cosmo_ez(ci->cosmo, z);
    if (Ez <= 0.0) return 0.0;

    switch (ci->integrand_type) {
        case 0: return 1.0 / Ez;                       /* for comoving distance */
        case 1: return 1.0 / (Ez * (1.0 + z));         /* for lookback time */
        default: return 1.0 / Ez;
    }
}

double cosmo_integral_simpson38(
    double (*f)(double x, void *params),
    void *params, double a, double b, int n)
{
    if (n <= 0 || a >= b) return 0.0;
    if (n % 3 != 0) n = ((n / 3) + 1) * 3;  /* Ensure n is multiple of 3 */

    double h = (b - a) / (double)n;
    double sum = 0.0;

    /* Simpson's 3/8: (3h/8) * [f0 + fn + 3*sum(f_{3k-2}+f_{3k-1}) + 2*sum(f_{3k})] */
    sum += f(a, params) + f(b, params);

    for (int i = 1; i < n; i++) {
        double x = a + i * h;
        double fi = f(x, params);
        if (i % 3 == 0) {
            sum += 2.0 * fi;
        } else {
            sum += 3.0 * fi;
        }
    }

    return (3.0 * h / 8.0) * sum;
}

/* ============================================================================
 * L3: Gauss-Kronrod Adaptive Integration (G7-K15)
 * ============================================================================
 *
 * Gauss-Kronrod quadrature evaluates a 7-point Gauss rule and a 15-point
 * Kronrod extension simultaneously. The difference |G7 - K15| estimates
 * the quadrature error. If tolerance not met, subdivide interval.
 *
 * Reference: Kronrod (1965), Piessens et al. (1983) QUADPACK
 */

/* G7-K15 nodes and weights on [-1, 1] */
static const double gk15_nodes[8] = {
    0.0,
    0.20778495500789846760,
    0.40584515137739716690,
    0.58608723546769113030,
    0.74153118559939443986,
    0.86486442335976907279,
    0.94910791234275852453,
    0.99145537112081263920
};

static const double gk15_weights[8] = {
    0.20948214108472782899,
    0.20443294007529889241,
    0.19035057806478540991,
    0.16900472663926790283,
    0.14065325971552591874,
    0.10479001032225018384,
    0.06309209262997855329,
    0.02293532201052922496
};

/* K15 weights against G7: w_K - w_G */
static const double g7_weights[4] = {
    0.41795918367346938775,
    0.38183005050511894495,
    0.27970539148927666790,
    0.12948496616886969327
};

static double gauss_kronrod_15(
    double (*f)(double x, void *params), void *params,
    double a, double b,
    double *result_g7, double *result_k15)
{
    double mid = 0.5 * (b + a);
    double half_len = 0.5 * (b - a);

    *result_g7 = 0.0;
    *result_k15 = 0.0;

    /* Node 0 (center) */
    double f0 = f(mid, params);
    *result_k15 += gk15_weights[0] * f0;
    *result_g7 += g7_weights[0] * f0;

    /* Symmetric pairs */
    for (int i = 1; i < 8; i++) {
        double dx_plus = mid + half_len * gk15_nodes[i];
        double dx_minus = mid - half_len * gk15_nodes[i];
        double f_plus = f(dx_plus, params);
        double f_minus = f(dx_minus, params);
        double f_sum = f_plus + f_minus;

        *result_k15 += gk15_weights[i] * f_sum;

        if (i < 4) {
            *result_g7 += g7_weights[i] * f_sum;
        }

        /* For i >= 4, the Kronrod nodes are the "extra" nodes beyond G7.
         * The G7 weights for i=0,1,2,3 are the 7-point Gauss rule.
         * The K15 weights include both the Gauss and Kronrod contributions. */
    }

    *result_g7 *= half_len;
    *result_k15 *= half_len;
    return fabs(*result_k15 - *result_g7);
}

double cosmo_integral_adaptive(
    double (*f)(double x, void *params),
    void *params, double a, double b,
    double eps_rel, int max_depth)
{
    if (max_depth <= 0) max_depth = 30;
    if (a >= b) return 0.0;

    /* Stack-based recursion to avoid stack overflow */
    /* We implement a simple adaptive strategy: subdivide until tolerance met */
    typedef struct {
        double a, b, whole_k15, whole_g7;
        int depth;
    } Interval;

    Interval *stack = (Interval *)malloc((size_t)(max_depth + 1) * sizeof(Interval));
    if (!stack) return 0.0;

    double result = 0.0;
    /* Bootstrap with G7-K15 on full interval */
    {
        double g7, k15;
        gauss_kronrod_15(f, params, a, b, &g7, &k15);
        stack[0].a = a;
        stack[0].b = b;
        stack[0].whole_k15 = k15;
        stack[0].whole_g7 = g7;
        stack[0].depth = 0;
    }
    int top = 1;

    while (top > 0) {
        top--;
        Interval iv = stack[top];
        double mid = 0.5 * (iv.a + iv.b);
        double g7l, k15l, g7r, k15r;
        gauss_kronrod_15(f, params, iv.a, mid, &g7l, &k15l);
        gauss_kronrod_15(f, params, mid, iv.b, &g7r, &k15r);

        double error = fabs(k15l + k15r - iv.whole_k15);
        double scale = eps_rel * (fabs(k15l + k15r) + 1e-15);

        if (error <= scale || iv.depth >= max_depth) {
            /* Accept this interval */
            result += k15l + k15r;
        } else {
            /* Subdivide */
            if (iv.depth + 1 > max_depth) {
                result += k15l + k15r;
            } else {
                stack[top].a = mid;
                stack[top].b = iv.b;
                stack[top].whole_k15 = k15r;
                stack[top].whole_g7 = g7r;
                stack[top].depth = iv.depth + 1;
                top++;
                stack[top].a = iv.a;
                stack[top].b = mid;
                stack[top].whole_k15 = k15l;
                stack[top].whole_g7 = g7l;
                stack[top].depth = iv.depth + 1;
                top++;
            }
        }
    }

    free(stack);
    return result;
}

/* ============================================================================
 * L5: Distance Integrals
 * ============================================================================ */

double cosmo_comoving_distance(const CosmoParams *p, double z) {
    if (z <= 0.0) return 0.0;

    CosmoIntegrand ci;
    ci.cosmo = p;
    ci.integrand_type = 0;

    double integral = cosmo_integral_adaptive(
        integrand_1_over_Ez, &ci, 0.0, z, 1e-8, 25);

    /* chi(z) = (c/H0) * integral */
    return COSMO_C_KMS / p->H0 * integral;
}

/* Helper: transverse comoving distance dM(z) [Mpc] */
double cosmo_transverse_comoving_distance(const CosmoParams *p, double z) {
    double chi = cosmo_comoving_distance(p, z);
    double DH = cosmo_hubble_distance(p);

    if (fabs(p->Omega_k) < 1e-10) {
        /* Flat: dM = chi */
        return chi;
    } else {
        /* Curved:
         * sqrt_Ok = sqrt(|Omega_k|)
         * scaling = DH / sqrt_Ok
         * dM = scaling * S_k( chi * sqrt_Ok / DH )
         */
        double sqrt_Ok = sqrt(fabs(p->Omega_k));
        double scaled_chi = chi * sqrt_Ok / DH;
        return (DH / sqrt_Ok) * cosmo_sk_curvature(scaled_chi, p->Omega_k);
    }
}

double cosmo_luminosity_distance(const CosmoParams *p, double z) {
    if (z <= 0.0) return 0.0;
    double dM = cosmo_transverse_comoving_distance(p, z);
    /* Etherington reciprocity: dL = (1+z) * dM */
    return (1.0 + z) * dM;
}

double cosmo_angular_diameter_distance(const CosmoParams *p, double z) {
    if (z <= 0.0) return 0.0;
    double dM = cosmo_transverse_comoving_distance(p, z);
    /* dA = dM / (1+z) */
    return dM / (1.0 + z);
}

double cosmo_distance_modulus(const CosmoParams *p, double z) {
    double dL = cosmo_luminosity_distance(p, z);
    /* mu = 5 * log10(dL / 10pc) = 5 * log10(dL * 1e6 / 10)
     * = 5 * log10(dL [Mpc]) + 25 */
    return 5.0 * log10(dL) + 25.0;
}

double cosmo_comoving_volume_dVdzdOmega(const CosmoParams *p, double z) {
    double DH = cosmo_hubble_distance(p);
    double dM = cosmo_transverse_comoving_distance(p, z);
    double Ez = cosmo_ez(p, z);
    if (Ez <= 0.0) return 0.0;
    /* dV/(dz dOmega) = DH * dM^2 / E(z) */
    return DH * dM * dM / Ez;
}

double cosmo_lookback_time(const CosmoParams *p, double z) {
    if (z <= 0.0) return 0.0;

    CosmoIntegrand ci;
    ci.cosmo = p;
    ci.integrand_type = 1;

    double integral = cosmo_integral_adaptive(
        integrand_1_over_Ez, &ci, 0.0, z, 1e-8, 25);

    /* t_lookback [Gyr] = tH * integral */
    double tH = cosmo_hubble_time(p);
    return tH * integral;
}

double cosmo_age_at_z(const CosmoParams *p, double z) {
    double tH = cosmo_hubble_time(p);

    /* age(z) = tH * integral_z^inf dz'/[(1+z')*E(z')] */
    CosmoIntegrand ci;
    ci.cosmo = p;
    ci.integrand_type = 1;

    /* Integrate from z to large value (zmax~1100 covers CMB era, adds <0.001Gyr) */
    double zmax = 1100.0;
    double integral = cosmo_integral_adaptive(
        integrand_1_over_Ez, &ci, z, zmax, 1e-8, 25);

    return tH * integral;
}

CosmoDistance cosmo_all_distances(const CosmoParams *p, double z) {
    CosmoDistance d;
    memset(&d, 0, sizeof(CosmoDistance));

    if (z <= 0.0) {
        /* At z=0, all distances are zero except cosmic_time = age */
        d.comoving = 0.0;
        d.transverse_comoving = 0.0;
        d.angular_diameter = 0.0;
        d.luminosity = 0.0;
        d.distance_modulus = 0.0;
        d.lookback_time = 0.0;
        d.cosmic_time = cosmo_age_at_z(p, 0.0);
        d.comoving_volume_dV = 0.0;
        return d;
    }

    double chi = cosmo_comoving_distance(p, z);
    d.comoving = chi;
    d.transverse_comoving = cosmo_transverse_comoving_distance(p, z);
    d.angular_diameter = d.transverse_comoving / (1.0 + z);
    d.luminosity = (1.0 + z) * d.transverse_comoving;
    d.distance_modulus = 5.0 * log10(d.luminosity) + 25.0;
    d.lookback_time = cosmo_lookback_time(p, z);
    d.cosmic_time = cosmo_age_at_z(p, z);
    d.comoving_volume_dV = cosmo_comoving_volume_dVdzdOmega(p, z);

    return d;
}

/* ============================================================================
 * L6: Growth of Structure
 * ============================================================================ */

/**
 * Growth factor ODE system for D(a):
 *
 * Define y[0] = D(a), y[1] = dD/d(log a)
 *
 * Then:
 *   dy[0]/d(log a) = y[1]
 *   dy[1]/d(log a) = -(2 + d(log H)/d(log a)) * y[1] + (3*Om(a)/2) * y[0]
 *
 * where d(log H)/d(log a) = -(3/2) * (1 + w_eff(a))
 * and Om(a) = Om0 * a^{-3} / E^2(a)
 *
 * We solve from a_ini << 1 (matter-dominated, D ~ a) to a_target = 1/(1+z).
 *
 * Reference: Dodelson & Schmidt, Ch. 2, Eq. 2.69
 */

/* Helper: compute d(log H)/d(log a) */
static double dlogH_dloga(const CosmoParams *p, double a) {
    double a2 = a * a;
    double a3 = a2 * a;
    double a4 = a2 * a2;

    double denom = p->Omega_r / (a4) + p->Omega_m / a3
                 + p->Omega_k / a2 + p->Omega_lambda;
    if (denom <= 0.0) return 0.0;

    double numer = -2.0 * p->Omega_r / a4
                   - 1.5 * p->Omega_m / a3
                   - 1.0 * p->Omega_k / a2;

    if (p->w != -1.0) {
        double exponent = 3.0 * (1.0 + p->w);
        numer -= 0.5 * exponent * p->Omega_lambda * pow(a, -exponent);
    }

    return numer / denom;
}

/* Context for growth factor ODE RHS evaluation */
typedef struct {
    const CosmoParams *p;
} GrowthODEContext;

/* Growth factor ODE: g[0]=D(a), g[1]=dD/d(log a)
 * dg[0]/d(log a) = g[1]
 * dg[1]/d(log a) = -(2 + dlogH/dloga)*g[1] + (3*Om(a)/2)*g[0] */
static void growth_ode_rhs(const CosmoParams *p, const double g[2],
                            double a, double dg_dloga[2]) {
    double dH = dlogH_dloga(p, a);
    if (isnan(dH) || isinf(dH)) dH = 0.0;
    double z_from_a = 1.0 / a - 1.0;
    double Om_a = cosmo_omega_mz(p, z_from_a);
    dg_dloga[0] = g[1];
    dg_dloga[1] = -(2.0 + dH) * g[1] + 1.5 * Om_a * g[0];
}

/* Perform one RK4 step d/d(log_a) for 2-element system */
static void growth_rk4_step(const CosmoParams *p, double g[2],
                             double log_a, double dlog_a) {
    double a0 = exp(log_a);
    double k1[2], k2[2], k3[2], k4[2];
    double g_temp[2];

    growth_ode_rhs(p, g, a0, k1);

    double a_mid = exp(log_a + 0.5 * dlog_a);
    g_temp[0] = g[0] + 0.5 * dlog_a * k1[0];
    g_temp[1] = g[1] + 0.5 * dlog_a * k1[1];
    growth_ode_rhs(p, g_temp, a_mid, k2);

    g_temp[0] = g[0] + 0.5 * dlog_a * k2[0];
    g_temp[1] = g[1] + 0.5 * dlog_a * k2[1];
    growth_ode_rhs(p, g_temp, a_mid, k3);

    double a_next = exp(log_a + dlog_a);
    g_temp[0] = g[0] + dlog_a * k3[0];
    g_temp[1] = g[1] + dlog_a * k3[1];
    growth_ode_rhs(p, g_temp, a_next, k4);

    g[0] += dlog_a * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]) / 6.0;
    g[1] += dlog_a * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]) / 6.0;
}

/* Integrate growth factor ODE from a_ini to a_end, return D(a_end) */
static double growth_factor_integrate(const CosmoParams *p,
                                       double a_ini, double a_end,
                                       int n_steps) {
    double g[2];
    g[0] = a_ini;  /* D(a) ~ a in matter-domination */
    g[1] = a_ini;

    double log_a_ini = log(a_ini);
    double log_a_end = log(a_end);
    double dlog_a = (log_a_end - log_a_ini) / (double)n_steps;

    for (int i = 0; i < n_steps; i++) {
        double log_a = log_a_ini + i * dlog_a;
        growth_rk4_step(p, g, log_a, dlog_a);
    }
    return g[0];
}

double cosmo_growth_factor_D(const CosmoParams *p, double z) {
    if (z <= 0.0) return 1.0;

    double a_target = 1.0 / (1.0 + z);
    double a_ini = 1e-4;

    if (a_target <= a_ini) return 1.0;

    double D_a = growth_factor_integrate(p, a_ini, a_target, 1000);
    /* Normalize D(z=0) = 1 */
    double D_0 = growth_factor_integrate(p, a_ini, 1.0, 1000);
    if (D_0 > 0.0) return D_a / D_0;
    return D_a / a_target;
}

double cosmo_growth_factor_D_at_a(const CosmoParams *p, double a) {
    if (a >= 1.0) return 1.0;
    if (a <= 0.0) return 0.0;

    double a_ini = 1e-4;
    if (a <= a_ini) return a;

    return growth_factor_integrate(p, a_ini, a, 1000);
}

double cosmo_growth_rate_f(const CosmoParams *p, double z) {
    /* f(z) = d ln D / d ln a = d(log D)/d(log a)
     *
     * Approximate via finite difference:
     * f(z) ≈ [D(z-Δz) - D(z+Δz)] / (2*Δz) * (1+z) / D(z)
     *
     * Or more precisely, using the gamma-approximation:
     * f(z) ≈ Omega_m(z)^0.55 (Lahav+1991, Linder 2005)
     */
    double Om_z = cosmo_omega_mz(p, z);
    return pow(Om_z, 0.55);
}

double cosmo_growth_index_gamma(const CosmoParams *p, double z, double gamma) {
    double Om_z = cosmo_omega_mz(p, z);
    return pow(Om_z, gamma);
}

/* Top-hat window function in Fourier space */
static double window_tophat_k(double k, double R) {
    double x = k * R;
    if (x < 1e-8) return 1.0 - x * x / 10.0;  /* Taylor expansion for small x */
    return 3.0 * (sin(x) - x * cos(x)) / (x * x * x);
}

/**
 * Transfer function: BBKS (Bardeen, Bond, Kaiser, Szalay 1986)
 *
 * T(k) = ln(1+2.34q)/(2.34q) * [1 + 3.89q + (16.1q)^2 + (5.46q)^3 + (6.71q)^4]^{-1/4}
 *
 * where q = k/(Gamma * h Mpc^{-1}), Gamma = Omega_m * h * exp(-Omega_b*(1+sqrt(2h)/Omega_m))
 */
static double transfer_function_bbks(double k, double Gamma, double h) {
    double q = k / (Gamma * h);
    if (q < 1e-10) return 1.0;

    double num = log(1.0 + 2.34 * q) / (2.34 * q);
    double denom = 1.0 + 3.89 * q + pow(16.1 * q, 2.0)
                   + pow(5.46 * q, 3.0) + pow(6.71 * q, 4.0);
    return num * pow(denom, -0.25);
}

/**
 * Primordial power spectrum: P_prim(k) = A_s * (k/k_pivot)^{n_s - 1}
 */
static double power_spectrum_primordial(double k, const CosmoParams *p) {
    double k_pivot = 0.05;  /* Planck pivot scale [Mpc^{-1}] */
    return p->sigma_8 > 0.0 ?
        (2.0 * M_PI * M_PI) * pow(k, p->n_s - 1.0) :
        0.0;
}

double cosmo_sigma_R(const CosmoParams *p, double R_mpch, double z) {
    (void)R_mpch;
    (void)z;
    if (p->sigma_8 <= 0.0) return 0.0;

    /* sigma(R,z) = sigma_8 * D(z) * f(R) / f(8 Mpc/h)
     *
     * For a scale-free primordial spectrum with n_s ~ 1,
     * sigma(R) ~ sigma_8 * (R / 8Mpc/h)^{-(n_s+3)/2} approximately.
     *
     * This is a simplified treatment. Full computation requires
     * P(k) integration over the transfer function.
     */

    double D_z = cosmo_growth_factor_D(p, z);
    double gamma_eff = (p->n_s + 3.0) / 2.0;
    double r_ref = 8.0 / cosmo_little_h(p);  /* 8 Mpc/h in Mpc */

    /* sigma(R) / sigma(R_ref) = (R / R_ref)^{-(n_s+3)/2} * (T(k~1/R)/T(k~1/R_ref)) */
    double ratio = pow(R_mpch / r_ref, -gamma_eff);

    return p->sigma_8 * D_z * ratio;
}

/* ============================================================================
 * L6: Deceleration Parameter and Acceleration Transition
 * ============================================================================ */

double cosmo_deceleration_parameter(const CosmoParams *p, double z) {
    double Om_z = cosmo_omega_mz(p, z);
    double OL_z = cosmo_omega_lambdaz(p, z);
    double Ok_z = cosmo_omega_kz(p, z);

    /* q(z) = Om(z)/2 + Or(z) - OL(z)
     *
     * Derivation:
     * a_ddot/a = -4*pi*G/3 * (rho + 3p/c^2)
     * For matter: p=0 → term = Om/2
     * For radiation: p=rho/3 → term = Or
     * For Lambda: p=-rho → term = -OL
     * For curvature: no contribution
     */
    double Or_z = 1.0 - Om_z - OL_z - Ok_z;
    if (Or_z < 0.0) Or_z = 0.0;

    return 0.5 * Om_z + Or_z - OL_z;
}

double cosmo_acceleration_transition_z(const CosmoParams *p) {
    /* Find z_acc where q(z_acc) = 0 via bisection.
     * For LCDM, q(z) = Om(z)/2 - OL(z) [ignoring radiation].
     * Transition occurs at:
     *   Om0*(1+z_acc)^3 / (2*E^2(z_acc)) = OL / E^2(z_acc)
     * → Om0*(1+z_acc)^3 = 2*OL
     * → z_acc = (2*OL/Om0)^{1/3} - 1  (approximate, ignoring radiation) */

    /* First get approximate solution */
    double z_acc_approx = 0.0;
    if (p->Omega_m > 0.0 && p->Omega_lambda > 0.0) {
        z_acc_approx = pow(2.0 * p->Omega_lambda / p->Omega_m, 1.0/3.0) - 1.0;
    }

    /* Refine via bisection */
    double z_lo = z_acc_approx - 0.5;
    double z_hi = z_acc_approx + 0.5;
    if (z_lo < 0.0) z_lo = 0.0;

    for (int i = 0; i < 50; i++) {
        double z_mid = 0.5 * (z_lo + z_hi);
        double q_mid = cosmo_deceleration_parameter(p, z_mid);

        if (fabs(q_mid) < 1e-10) return z_mid;

        if (q_mid > 0.0) {
            z_lo = z_mid;  /* q > 0 means deceleration, go to earlier times (higher z) */
        } else {
            z_hi = z_mid;  /* q < 0 means acceleration, go to later times (lower z) */
        }
    }

    return 0.5 * (z_lo + z_hi);
}

/* ============================================================================
 * L1: Curvature Geometry
 * ============================================================================ */

double cosmo_sk_curvature(double chi, double Omega_k) {
    if (fabs(Omega_k) < 1e-10) {
        return chi;
    } else if (Omega_k > 0.0) {
        /* Closed universe: S_k(chi) = sin(chi) */
        return sin(chi);
    } else {
        /* Open universe: S_k(chi) = sinh(chi) */
        return sinh(chi);
    }
}
