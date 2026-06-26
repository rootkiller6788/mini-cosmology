/**
 * @file distances.h
 * @brief Cosmological distance measures - the cosmic distance ladder.
 *
 * Reference: Hogg, arXiv:astro-ph/9905116 (Distance Measures in Cosmology)
 *            Dodelson & Schmidt (2020), Ch. 2, 10
 *            Weinberg (2008), Ch. 1
 *
 * Knowledge Map:
 *   L1 - Definitions: comoving, angular diameter, luminosity distances
 *   L2 - Core Concepts: distance ladder, standard candles/rulers
 *   L3 - Math Struct: distance integrals, Etherington reciprocity
 *   L4 - Fundamental Laws: FLRW null geodesics -> distance-redshift
 *   L5 - Methods: numerical quadrature for distance integrals
 *   L6 - Canonical: distance moduli for LCDM, EdS
 *   L7 - Applications: SNIa Hubble diagram, BAO distance constraints
 */

#ifndef DISTANCES_H
#define DISTANCES_H

#include "friedmann.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ========================================================================
 * SECTION 1 - Distance Measure Types
 * ======================================================================== */

/**
 * @enum CosmologyDistanceType
 * @brief Enumeration of standard cosmological distance measures.
 *
 * Each distance is appropriate for a different observable:
 *   COMOVING_LOS  -> radial BAO (line-of-sight)
 *   TRANSVERSE_COMOVING -> tangential BAO, CMB
 *   ANGULAR_DIAMETER -> standard rulers, cluster sizes
 *   LUMINOSITY    -> standard candles, SNe Ia
 *   PROPER_MOTION -> proper motion measurements (rare)
 *   LIGHT_TRAVEL  -> light-travel time distance
 *   PARALLAX      -> parallax distance (nearby only)
 */
typedef enum {
    COSMOLOGY_DISTANCE_COMOVING_LOS,
    COSMOLOGY_DISTANCE_TRANSVERSE_COMOVING,
    COSMOLOGY_DISTANCE_ANGULAR_DIAMETER,
    COSMOLOGY_DISTANCE_LUMINOSITY,
    COSMOLOGY_DISTANCE_PROPER_MOTION,
    COSMOLOGY_DISTANCE_LIGHT_TRAVEL,
    COSMOLOGY_DISTANCE_PARALLAX,
    COSMOLOGY_DISTANCE_COUNT
} CosmologyDistanceType;

/**
 * @enum CosmologyQuadratureMethod
 * @brief Numerical integration methods for distance integrals.
 */
typedef enum {
    COSMOLOGY_QUADRATURE_SIMPSON,
    COSMOLOGY_QUADRATURE_ROMBERG,
    COSMOLOGY_QUADRATURE_GAUSS_LEGENDRE,
    COSMOLOGY_QUADRATURE_ADAPTIVE_SIMPSON
} CosmologyQuadratureMethod;

/* ========================================================================
 * SECTION 2 - Distance Data Structures
 * ======================================================================== */

/**
 * @struct DistanceIntegrandParams
 * @brief Parameters passed to distance integrand functions.
 *
 * Encapsulates all information needed to evaluate 1/E(z)
 * or related integrands for distance calculations.
 */
typedef struct {
    const FriedmannParams *cosmo;   /* Cosmological parameters */
    double z_min;                   /* Lower integration bound */
    double z_max;                   /* Upper integration bound */
    int n_points;                   /* Number of quadrature points */
    CosmologyQuadratureMethod method; /* Integration method */
    double tolerance;               /* Tolerance for adaptive methods */
} DistanceIntegrandParams;

/**
 * @struct DistanceResult
 * @brief Complete set of distance measures at a given redshift.
 *
 * This structure provides all distances in one call, avoiding
 * redundant re-integration when multiple distances are needed
 * for the same redshift.
 */
typedef struct {
    double redshift;
    double comoving_dist;       /* chi [Mpc] */
    double transv_comoving;    /* D_M [Mpc] */
    double ang_diam_dist;      /* D_A [Mpc] */
    double lum_dist;           /* D_L [Mpc] */
    double dist_modulus;       /* mu = 5*log10(D_L/pc)-5 */
    double lookback_time;      /* t_L [Gyr] */
    double hubble_dist;        /* d_H = c/H0 [Mpc] */
    double proper_dist;        /* d_proper = a*chi [Mpc] */
    double comoving_vol_el;    /* dV/(dz dOmega) [Mpc^3/sr] */
    double light_travel_dist;  /* d_lt = c*(t0 - t_z) [Mpc] */
} DistanceResult;

/**
 * @struct DistanceLadder
 * @brief Distance ladder calibration data.
 *
 * Distances at multiple rungs of the cosmic distance ladder,
 * from parallax (Gaia) through Cepheids to SNe Ia and CMB.
 */
typedef struct {
    double z_ladder[5];          /* Redshifts of ladder rungs */
    double D_L_ladder[5];        /* Luminosity distance at each rung [Mpc] */
    double D_L_error[5];         /* 1-sigma error [Mpc] */
    double D_A_ladder[5];        /* Angular diameter distance [Mpc] */
    double D_A_error[5];         /* 1-sigma error [Mpc] */
    int n_rungs;                 /* Number of calibrated rungs */
    double H0_calibrated;        /* H0 inferred from the ladder [km/s/Mpc] */
    double H0_error;             /* 1-sigma error on H0 */
    const char *calibration_source; /* e.g., "SH0ES 2019", "TRGB", "Miras" */
} DistanceLadder;

/* ========================================================================
 * SECTION 3 - Core Distance Functions (L1 Definitions)
 * ======================================================================== */

/**
 * @brief Hubble distance: d_H = c / H0 [Mpc].
 *
 * The Hubble distance sets the overall distance scale.
 * For H0 = 70 km/s/Mpc: d_H ~ 4283 Mpc ~ 14.0 Gly.
 */
double cosmology_hubble_distance(const FriedmannParams *params);

/**
 * @brief Line-of-sight comoving distance:
 *   chi(z) = d_H * integral_0^z dz' / E(z')
 *
 * This is the fundamental distance integral.  All other distances
 * are derived from chi(z) using geometric relations.
 *
 * The integral is evaluated using the specified quadrature method.
 *
 * @param params   Cosmological parameters
 * @param z        Redshift
 * @param method   Quadrature method
 * @param n_steps  Number of integration steps
 * @return         Comoving distance [Mpc]
 */
double cosmology_comoving_distance(const FriedmannParams *params,
                                    double z,
                                    CosmologyQuadratureMethod method,
                                    int n_steps);

/**
 * @brief Transverse comoving distance D_M(z):
 *
 * For flat (Omega_k = 0): D_M = chi
 * For closed (Omega_k > 0): D_M = d_H/sqrt(|Omega_k|) * sinh(sqrt(|Omega_k|)*chi/d_H)
 * For open (Omega_k < 0): D_M = d_H/sqrt(|Omega_k|) * sin(sqrt(|Omega_k|)*chi/d_H)
 *
 * D_M is the comoving distance perpendicular to the line of sight,
 * used for objects at the same redshift but different angular positions.
 */
double cosmology_transverse_comoving_distance(const FriedmannParams *params,
                                               double comoving_dist);

/**
 * @brief Angular diameter distance:
 *   D_A(z) = D_M(z) / (1+z)
 *
 * The angular diameter distance relates an object's physical transverse
 * size l to its observed angular size theta:
 *   theta = l / D_A
 *
 * For standard rulers (objects of known physical size), measuring theta
 * gives D_A directly.  The CMB acoustic scale and BAO feature are the
 * most important standard rulers in cosmology.
 *
 * Key property: D_A(z) has a maximum at z ~ 1.6 in LCDM, after which
 * more distant objects appear LARGER in angular size (because the universe
 * was smaller when the light was emitted).
 */
double cosmology_angular_diameter_distance(const FriedmannParams *params,
                                            double comoving_dist, double z);

/**
 * @brief Luminosity distance:
 *   D_L(z) = (1+z) * D_M(z) = (1+z)^2 * D_A(z)
 *
 * The luminosity distance relates an object's intrinsic luminosity L
 * to its observed flux F:
 *   F = L / (4*pi*D_L^2)
 *
 * For standard candles (objects of known intrinsic luminosity),
 * measuring F gives D_L directly.  Type Ia supernovae are the most
 * important standard candles in cosmology.
 *
 * The extra factor of (1+z) compared to D_A comes from:
 *   1 factor of (1+z) from photon energy redshift
 *   1 factor of (1+z) from time dilation of photon arrival rate
 */
double cosmology_luminosity_distance(const FriedmannParams *params,
                                      double comoving_dist, double z);

/**
 * @brief Distance modulus:
 *   mu(z) = 5 * log10(D_L(z) / [10 pc]) = 5*log10(D_L/Mpc) + 25
 *
 * The distance modulus is the difference between apparent magnitude m
 * and absolute magnitude M:
 *   m - M = mu = 5*log10(D_L/10pc)
 *
 * For D_L in Mpc: mu = 5*log10(D_L) + 25
 *
 * This is the key observable in the supernova Hubble diagram.
 * For LCDM at z=1: D_L ~ 6600 Mpc, mu ~ 44.1.
 */
double cosmology_distance_modulus(double lum_dist_mpc);

/**
 * @brief Luminosity distance from distance modulus (inverse):
 *   D_L = 10^{(mu - 25)/5}  [Mpc]
 */
double cosmology_lum_dist_from_modulus(double mu);

/**
 * @brief Compute ALL distance measures at redshift z in one call.
 *
 * This is the recommended function for most use cases.  It fills
 * a DistanceResult struct with all standard distances, avoiding
 * redundant integrations.
 *
 * @param params   Cosmological parameters
 * @param z        Redshift
 * @param result   Output struct (pre-allocated)
 * @param n_steps  Number of integration steps (>= 100 recommended)
 * @return         0 on success
 */
int cosmology_compute_all_distances(const FriedmannParams *params,
                                     double z,
                                     DistanceResult *result,
                                     int n_steps);

/* ========================================================================
 * SECTION 4 - Lookback Time & Age (L4 Fundamental Laws)
 * ======================================================================== */

/**
 * @brief Lookback time to redshift z:
 *   t_L(z) = t_H * integral_0^z dz' / [(1+z') * E(z')]
 *
 * where t_H = 1/H0 is the Hubble time.
 *
 * This is the difference between the current age of the universe
 * and the age at redshift z:
 *   t_L(z) = t_0 - t(z)
 *
 * For z=0: t_L = 0 (looking at nearby objects = seeing them now)
 * For z=inf: t_L = t_0 (looking at the Big Bang)
 *
 * @param params   Cosmological parameters
 * @param z        Redshift
 * @param n_steps  Integration steps
 * @return         Lookback time [Gyr]
 */
double cosmology_lookback_time(const FriedmannParams *params,
                                double z, int n_steps);

/**
 * @brief Age of the universe at redshift z:
 *   t(z) = t_0 - t_L(z)
 *
 * At z=0: t(0) = t_0 (current age)
 * For LCDM (Planck 2018): t_0 ~ 13.8 Gyr
 *
 * At high z: t(z) -> 0 (approaching the Big Bang)
 */
double cosmology_age_universe_at_z(const FriedmannParams *params,
                                    double z, int n_steps);

/**
 * @brief Current age of the universe (z=0).
 *
 * This is a convenience wrapper around cosmology_age_universe_at_z.
 *
 * For Planck 2018 LCDM: ~13.79 Gyr
 * For EdS with H0=70: ~9.33 Gyr (too young for globular clusters!)
 */
double cosmology_age_universe_now(const FriedmannParams *params, int n_steps);

/**
 * @brief Age-redshift relation: compute z given cosmic time t.
 *
 * Inverse of t(z): find z such that t(z) = t_target.
 * Uses root finding (bisection method).
 *
 * @param params    Cosmological parameters
 * @param t_target  Target cosmic time [Gyr]
 * @param n_steps   Integration steps for each evaluation
 * @return          Redshift z at cosmic time t_target
 */
double cosmology_redshift_at_time(const FriedmannParams *params,
                                   double t_target, int n_steps);

/* ========================================================================
 * SECTION 5 - Comoving Volume & Number Counts (L7 Applications)
 * ======================================================================== */

/**
 * @brief Comoving volume element:
 *   dV/(dz dOmega) = d_H * (1+z)^2 * D_A^2 / E(z)
 *
 * Units: Mpc^3 / sr / unit redshift
 *
 * This is the differential comoving volume per steradian per unit
 * redshift.  Integrating over solid angle gives the volume of a
 * spherical shell at redshift z.
 */
double cosmology_comoving_volume_element(const FriedmannParams *params,
                                          double z);

/**
 * @brief Comoving volume out to redshift z over full sky:
 *   V_c(z) = 4*pi * integral_0^z [dV/(dz'dOmega)] dz'
 *
 * This is the total comoving volume within a sphere of redshift z.
 *
 * For LCDM at z=3: V_c ~ 170 Gpc^3
 * At z=10: V_c ~ 500 Gpc^3
 */
double cosmology_comoving_volume(const FriedmannParams *params,
                                  double z, int n_steps);

/**
 * @brief Comoving volume in a redshift bin [z1, z2] over sky fraction f_sky:
 *   V(z1, z2) = f_sky * integral_{z1}^{z2} [dV/(dz dOmega)] dz * 4*pi
 *
 * This is used for computing expected number counts in galaxy surveys
 * (DES, LSST, Euclid) given a redshift distribution dN/dz.
 */
double cosmology_comoving_volume_bin(const FriedmannParams *params,
                                      double z1, double z2,
                                      double f_sky, int n_steps);

/**
 * @brief Expected number of objects in a redshift bin:
 *   N(z1, z2) = V(z1, z2) * n_0
 *
 * where n_0 is the comoving number density of objects.
 *
 * @param params   Cosmology
 * @param z1, z2   Redshift bin
 * @param f_sky    Sky fraction
 * @param n_comoving Comoving number density [Mpc^{-3}]
 * @param n_steps  Integration steps
 * @return         Expected number of objects
 */
double cosmology_number_count(const FriedmannParams *params,
                               double z1, double z2,
                               double f_sky, double n_comoving,
                               int n_steps);

/* ========================================================================
 * SECTION 6 - Flux, Luminosity & Magnitudes (L4 + L7)
 * ======================================================================== */

/**
 * @brief Observed flux from a source of luminosity L at redshift z:
 *   F = L / (4*pi*D_L^2)
 *
 * This includes all cosmological dimming effects (redshift, time dilation).
 *
 * @param L_si   Intrinsic luminosity [W]
 * @param D_L    Luminosity distance [m] (SI, not Mpc)
 * @return       Observed flux [W/m^2]
 */
double cosmology_observed_flux(double L_si, double D_L_si);

/**
 * @brief Intrinsic luminosity from observed flux:
 *   L = 4*pi*D_L^2 * F
 */
double cosmology_intrinsic_luminosity(double F_si, double D_L_si);

/**
 * @brief K-correction for galaxy photometry.
 *
 * The K-correction accounts for the fact that at redshift z,
 * we observe a different rest-frame bandpass than the emitted one.
 *
 * Simplified approximation: K(z) = -2.5 * (alpha + 1) * log10(1+z)
 * where alpha is the spectral index (F_nu ~ nu^alpha).
 *
 * For a typical galaxy: alpha ~ -0.5, so K(z=1) ~ -1.25 mag.
 */
double cosmology_k_correction_approximate(double z, double alpha);

/**
 * @brief Absolute magnitude from apparent magnitude and distance modulus:
 *   M = m - mu
 *
 * @param m  Apparent magnitude
 * @param mu Distance modulus
 * @return   Absolute magnitude
 */
double cosmology_absolute_magnitude(double m, double mu);

/**
 * @brief Apparent magnitude from absolute magnitude and distance modulus:
 *   m = M + mu
 */
double cosmology_apparent_magnitude(double M, double mu);

/* ========================================================================
 * SECTION 7 - Distance Relations & Theorems (L3 Math)
 * ======================================================================== */

/**
 * @brief Etherington reciprocity relation (1933):
 *   D_L = (1+z)^2 * D_A
 *
 * This is a fundamental theorem in any metric theory of gravity
 * where photon number is conserved and geodesics are unique.
 * It does NOT assume general relativity specifically, making
 * it a powerful test of the underlying geometric structure.
 *
 * Violation of this relation would indicate:
 *   1. Non-metric gravity (e.g., torsion)
 *   2. Photon non-conservation (e.g., axion-photon mixing)
 *   3. Non-Riemannian geometry
 *
 * @param D_A  Angular diameter distance [Mpc]
 * @param z    Redshift
 * @return     Luminosity distance D_L [Mpc]
 */
double cosmology_etherington_distance(double D_A, double z);

/**
 * @brief Distance duality parameter eta(z):
 *   D_L = eta(z) * (1+z)^2 * D_A
 *
 * In standard cosmology: eta(z) = 1 for all z.
 * Observational constraints on eta(z) test fundamental physics.
 *
 * Current constraints (e.g., from galaxy cluster SZ + X-ray):
 *   eta(z=0.3) = 1.01 +/- 0.07 (consistent with unity)
 */
double cosmology_distance_duality_test(double D_L, double D_A, double z);

/**
 * @brief Angular size of an object of physical size l at redshift z:
 *   theta = l / D_A(z)
 *
 * Returns angular size in arcseconds.
 *
 * @param l_physical  Physical size [kpc]
 * @param D_A_mpc     Angular diameter distance [Mpc]
 * @return            Angular size [arcsec]
 */
double cosmology_angular_size(double l_physical_kpc, double D_A_mpc);

/**
 * @brief Physical size from angular size (inverse of above):
 *   l = theta * D_A(z)
 *
 * @param theta_arcsec Angular size [arcsec]
 * @param D_A_mpc      Angular diameter distance [Mpc]
 * @return             Physical size [kpc]
 */
double cosmology_physical_size(double theta_arcsec, double D_A_mpc);

/* ========================================================================
 * SECTION 8 - Distance Ladder Calibration
 * ======================================================================== */

/**
 * @brief Initialize a distance ladder with SH0ES 2019 calibration.
 *
 * Cepheid-based calibration (Riess et al. 2019):
 *   H0 = 74.03 +/- 1.42 km/s/Mpc
 */
void cosmology_distance_ladder_sh0es(DistanceLadder *ladder);

/**
 * @brief Initialize a distance ladder with Planck 2018 calibration.
 *
 * CMB-based (inverse distance ladder):
 *   H0 = 67.4 +/- 0.5 km/s/Mpc
 */
void cosmology_distance_ladder_planck(DistanceLadder *ladder);

/**
 * @brief Calibrate H0 from a distance ladder.
 *
 * Fits H0 by minimizing chi^2 between model D_L(z; H0, Om, OL)
 * and the measured ladder distances.
 *
 * @param ladder   Distance ladder with measurements
 * @param Om_fixed Fixed Omega_m (from external data, e.g., CMB or clusters)
 * @return         0 on success
 */
int cosmology_calibrate_h0_from_ladder(DistanceLadder *ladder,
                                        double Om_fixed);

/**
 * @brief Compute the chi^2 for a cosmological model against distance
 *        ladder data.
 *
 * @param params  Cosmological model parameters
 * @param ladder  Distance ladder data
 * @return        chi^2 value
 */
double cosmology_distance_ladder_chi2(const FriedmannParams *params,
                                       const DistanceLadder *ladder);

#ifdef __cplusplus
}
#endif

#endif /* DISTANCES_H */