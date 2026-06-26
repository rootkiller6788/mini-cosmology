#ifndef OBSERVATIONAL_COSMO_H
#define OBSERVATIONAL_COSMO_H

#include <math.h>
#include <stdlib.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * Core Observational Cosmology - mini-observational-cosmo
 *
 * Knowledge coverage: L1-L6 Complete, L7-L9 Partial+
 *
 * Reference texts:
 *   - Dodelson & Schmidt, "Modern Cosmology" (2020)        [D&S]
 *   - Weinberg, "Cosmology" (2008)                          [W]
 *   - Hogg, "Distance measures in cosmology" (1999)         [Hogg]
 *   - Peebles, "Principles of Physical Cosmology" (1993)    [P]
 *   - Peacock, "Cosmological Physics" (1999)                [Peacock]
 *   - Planck Collaboration, A&A 641, A6 (2020)              [Planck]
 *
 * Course mapping:
 *   MIT 8.942 - Cosmology (Tegmark/Hogg/Wang)
 *   Caltech Ph 217 - Cosmology and Galaxy Formation
 *   Princeton PHY 525 - Extragalactic Astronomy & Cosmology
 *   Cambridge Part III - Cosmology
 *   Oxford - Advanced Cosmology
 * ============================================================================ */

/* Physical constants in SI/cgs/astro units */
#define COSMO_C_SI           2.99792458e8      /* Speed of light [m/s] */
#define COSMO_C_KMS          2.99792458e5      /* Speed of light [km/s] */
#define COSMO_G_SI           6.67430e-11       /* Gravitational constant [m^3/kg/s^2] */
#define COSMO_M_SUN          1.98847e30        /* Solar mass [kg] */
#define COSMO_PC             3.08567758e16     /* Parsec [m] */
#define COSMO_MPC            3.08567758e22     /* Megaparsec [m] */
#define COSMO_GYR            3.15576e16        /* Gigayear [s] */
#define COSMO_SIGMA_T        6.65245874e-29    /* Thomson cross-section [m^2] */
#define COSMO_M_E            9.10938356e-31    /* Electron mass [kg] */
#define COSMO_M_P            1.67262192e-27    /* Proton mass [kg] */
#define COSMO_K_B            1.380649e-23      /* Boltzmann constant [J/K] */
#define COSMO_H_100          3.24077929e-18    /* 100 km/s/Mpc in [s^{-1}] */
#define COSMO_A_RAD          7.5657e-16        /* Radiation constant [J/m^3/K^4] */
#define COSMO_T_CMB0         2.72548           /* CMB temperature today [K] */
#define COSMO_H0_PLANCK18    67.4              /* Planck 2018 H0 [km/s/Mpc] */
#define COSMO_OMEGA_M_P18    0.315             /* Planck 2018 Omega_m */
#define COSMO_OMEGA_L_P18    0.685             /* Planck 2018 Omega_Lambda */

/* --- L1: Core Definitions - Cosmological Parameters --- */

/**
 * Cosmological parameters (flat LCDM + extensions)
 *
 * Core definitions (L1): Hubble constant, density parameters, dark energy EoS,
 * primordial power spectrum. These 10 parameters fully specify the background
 * cosmology + linear perturbations in the standard model.
 */
typedef struct {
    double H0;             /**< Hubble constant [km/s/Mpc] */
    double Omega_m;        /**< Matter density parameter Om = rhom/rhocrit */
    double Omega_lambda;   /**< Dark energy density parameter OL */
    double Omega_r;        /**< Radiation density parameter Or */
    double Omega_k;        /**< Curvature parameter Ok = 1 - sum Omegai */
    double w;              /**< Dark energy equation of state p/rho = w */
    double T_cmb;          /**< CMB temperature today [K] */
    double N_eff;          /**< Effective number of relativistic species */
    double sigma_8;        /**< RMS matter fluctuation in 8 Mpc/h spheres */
    double n_s;            /**< Scalar spectral index (n_s=1 means scale-free) */
} CosmoParams;

/** Planck 2018 best-fit cosmological parameters (flat LCDM) */
CosmoParams cosmo_params_planck2018(void);

/** WMAP 9-year best-fit parameters */
CosmoParams cosmo_params_wmap9(void);

/** Einstein-de Sitter (Om=1, OL=0) parameters for reference */
CosmoParams cosmo_params_edS(void);

/** Print parameter values to stdout for inspection */
void cosmo_params_print(const CosmoParams *p);

/* --- L1: Derived cosmological quantities --- */

/** Critical density rhocrit = 3*H0^2/(8*pi*G) [kg/m^3] */
double cosmo_rho_crit(const CosmoParams *p);

/** Hubble distance c/H0 [Mpc] */
double cosmo_hubble_distance(const CosmoParams *p);

/** Hubble time 1/H0 [Gyr] */
double cosmo_hubble_time(const CosmoParams *p);

/** Dimensionless Hubble parameter h = H0/100 */
double cosmo_little_h(const CosmoParams *p);

/* --- L2: Core Concepts - Distance Measures --- */

/**
 * Complete distance measure result for a given redshift.
 *
 * L2 concept: In curved spacetime, distance is not uniquely defined.
 * Different distance measures correspond to different observational probes:
 *   - Luminosity distance: from standard candles (SNe Ia)
 *   - Angular diameter distance: from standard rulers (BAO, sound horizon)
 *   - Comoving distance: fundamental theoretical distance
 */
typedef struct {
    double comoving;            /**< chi(z): comoving line-of-sight distance [Mpc] */
    double transverse_comoving; /**< dM(z): transverse comoving distance [Mpc] */
    double angular_diameter;    /**< dA(z) [Mpc] */
    double luminosity;          /**< dL(z) [Mpc] */
    double distance_modulus;    /**< mu(z) [mag] = 5*log10(dL/10pc) */
    double lookback_time;       /**< t_lookback [Gyr] */
    double cosmic_time;         /**< t(z) age of universe at redshift z [Gyr] */
    double comoving_volume_dV;  /**< dV/(dz dOmega) [Mpc^3/sr] */
} CosmoDistance;

/* --- L4: Fundamental Laws - Friedmann Equations --- */

/**
 * Hubble parameter E(z) = H(z)/H0 (dimensionless)
 *
 * L4: Friedmann equation - the expansion rate of the universe is
 * determined by its energy content.
 *
 *    E^2(z) = Or*(1+z)^4 + Om*(1+z)^3 + Ok*(1+z)^2 + OL*(1+z)^{3(1+w)}
 *
 * Reference: Friedmann (1922), Lemaitre (1927)
 */
double cosmo_ez(const CosmoParams *p, double z);

/**
 * Hubble parameter H(z) [km/s/Mpc]
 *
 * H(z) = H0 * E(z)
 */
double cosmo_hubble_z(const CosmoParams *p, double z);

/**
 * Density parameter Om(z) at redshift z
 *
 * L4: Energy densities evolve with redshift due to cosmic expansion.
 *     Om(z) = Om0*(1+z)^3 / E^2(z)
 */
double cosmo_omega_mz(const CosmoParams *p, double z);

/**
 * Density parameter OL(z) at redshift z
 */
double cosmo_omega_lambdaz(const CosmoParams *p, double z);

/**
 * Density parameter Ok(z) at redshift z
 */
double cosmo_omega_kz(const CosmoParams *p, double z);

/* --- L3: Mathematical Structures - Numerical Integration --- */

/**
 * Simpson''s 3/8 rule for numerical integration (1D)
 *
 * L3: Numerical quadrature - the mathematical bridge between differential
 * equations and observable quantities. 4th-order accurate.
 *
 * Reference: Abramowitz & Stegun section 25.4
 */
double cosmo_integral_simpson38(
    double (*f)(double x, void *params),
    void *params, double a, double b, int n);

/**
 * Adaptive Gauss-Kronrod integration (G7-K15 pair)
 *
 * More accurate than fixed Simpson for cosmological integrands
 * that vary over many e-folds in redshift.
 *
 * Error tolerance: relative < 1e-8 per integration region.
 */
double cosmo_integral_adaptive(
    double (*f)(double x, void *params),
    void *params, double a, double b,
    double eps_rel, int max_depth);

/* --- L5: Computational Methods - Distance Integrals --- */

/**
 * Comoving distance chi(z) = c * integral_0^z dz'/H(z') [Mpc]
 *
 * L5: The core integral of observational cosmology. Computed via adaptive
 * Gauss-Kronrod quadrature with automatic error control.
 */
double cosmo_comoving_distance(const CosmoParams *p, double z);

/**
 * Luminosity distance dL(z) = (1+z) * dM(z) [Mpc]
 *
 * L2 concept: Distance inferred from source brightness assuming
 * inverse-square law in Euclidean space.
 *
 * Etherington reciprocity (1933): dL = (1+z)^2 * dA
 */
double cosmo_luminosity_distance(const CosmoParams *p, double z);

/**
 * Angular diameter distance dA(z) [Mpc]
 *
 * L2 concept: Distance inferred from apparent angular size of an object
 * of known physical size. In expanding universe, dA(z) peaks at z~1.6
 * for LCDM - objects beyond appear LARGER, not smaller.
 */
double cosmo_angular_diameter_distance(const CosmoParams *p, double z);

/**
 * Distance modulus mu(z) = 5*log10(dL/10pc) [mag]
 *
 * L4-L5: The fundamental observable in the cosmic distance ladder.
 * Standard candles (SNe Ia) provide mu(z), constraining cosmological params.
 */
double cosmo_distance_modulus(const CosmoParams *p, double z);

/**
 * Comoving volume element dV/(dz dOmega) [Mpc^3/sr]
 *
 * Used to compute number counts: N(z,Delta_z) = integral dV/dz/dOmega * n(z) * Delta_Omega * Delta_z
 */
double cosmo_comoving_volume_dVdzdOmega(const CosmoParams *p, double z);

/**
 * Lookback time to redshift z [Gyr]
 *
 * t_lookback(z) = (1/H0) * integral_0^z dz'/[(1+z')*E(z')]
 */
double cosmo_lookback_time(const CosmoParams *p, double z);

/**
 * Age of universe at redshift z [Gyr]
 *
 * t(z) = t0 - t_lookback(z), where t0 is the present age.
 */
double cosmo_age_at_z(const CosmoParams *p, double z);

/**
 * Compute all distances for a given redshift in one call.
 * Returns filled CosmoDistance struct.
 */
CosmoDistance cosmo_all_distances(const CosmoParams *p, double z);

/* --- L6: Canonical Systems - Growth of Structure --- */

/**
 * Linear growth factor D(z), normalized to D(z=0)=1
 *
 * L6: The growth factor describes how density perturbations grow
 * via gravitational instability in an expanding universe.
 *
 * Solves the ODE: D'' + (2 + H'/H) D' - (3*Om/2*a^2) D = 0
 * where prime denotes d/d(ln a).
 *
 * Reference: Heath (1977), Peebles (1980)
 */
double cosmo_growth_factor_D(const CosmoParams *p, double z);

/**
 * Growth rate f(z) = d ln D / d ln a = -(1+z) d ln D / dz
 *
 * L6: The logarithmic derivative of the growth factor. Observable via
 * redshift-space distortions (RSD).
 * Well-approximated by f(z) = Om(z)^{0.55} (Lahav+ 1991, Linder 2005).
 */
double cosmo_growth_rate_f(const CosmoParams *p, double z);

/**
 * gamma-parameter test: f(z) = Om(z)^gamma
 * gamma = 0.55 for GR; gamma = 0.68 for some modified gravity theories.
 */
double cosmo_growth_index_gamma(const CosmoParams *p, double z, double gamma);

/**
 * RMS matter density fluctuation sigma(R, z) for top-hat sphere of radius R [Mpc/h]
 *
 * L6: sigma(R,z) = sigma_8 * D(z) * (integral P(k)*W^2(kR)*k^2 dk)^{1/2}
 *     / [same at R=8Mpc/h, z=0]
 */
double cosmo_sigma_R(const CosmoParams *p, double R_mpch, double z);

/**
 * Deceleration parameter q(z)
 *
 * q(z) = -a_ddot*a/a_dot^2 = Om(z)/2 - OL(z)  (flat LCDM, w=-1)
 *
 * q(z) > 0: decelerating; q(z) < 0: accelerating.
 * Present-day q0 = -0.55 indicates accelerating expansion.
 */
double cosmo_deceleration_parameter(const CosmoParams *p, double z);

/**
 * Transition redshift z_acc where q(z_acc)=0
 * i.e., where the universe transitions from deceleration to acceleration.
 */
double cosmo_acceleration_transition_z(const CosmoParams *p);

/**
 * Transverse comoving distance dM(z) [Mpc].
 *
 * For flat universe: dM(z) = chi(z)
 * For curved: dM(z) = (c/H0)/sqrt(|Ok|) * S_k(sqrt(|Ok|)*H0*chi/c)
 *
 * Used for angular diameter and luminosity distances in non-flat cosmologies.
 * This is the proper motion distance — the distance inferred from
 * the apparent transverse separation of two objects at the same redshift.
 */
double cosmo_transverse_comoving_distance(const CosmoParams *p, double z);

/* --- L1: Curvature - Open/Closed/Flat Universe Geometry --- */

/**
 * Function S_k(chi) for curved space:
 *   S_k(chi) = sin(chi)   if k > 0 (closed)
 *   S_k(chi) = chi        if k = 0 (flat)
 *   S_k(chi) = sinh(chi)  if k < 0 (open)
 *
 * Input chi is in units of curvature radius R0 = c/(H0*sqrt(|Ok|)).
 */
double cosmo_sk_curvature(double chi, double Omega_k);

#endif /* OBSERVATIONAL_COSMO_H */
