/**
 * @file cmb_power.h
 * @brief CMB angular power spectrum C_l, spherical harmonics, Legendre
 * Refs: Dodelson & Schmidt Ch.9, Hu & Dodelson (2002), MIT 8.942
 * Knowledge: L1(Cl,Dl) L3(Legendre,Ylm,Sph.Bessel) L5(Cl estimation)
 */
#ifndef CMB_POWER_H
#define CMB_POWER_H
#include <stddef.h>

/* ===== L1: Angular Power Spectrum ===== */
/** C_l^{XY}: <a_lm^X a_{l'm'}^{Y*}> = C_l^{XY} delta_{ll'} delta_{mm'}
 *  D_l = l(l+1)*C_l/(2*pi) (dimensionless, flat at low l from SW) */
typedef struct {
    size_t l_min, l_max;
    double *C_TT, *C_EE, *C_TE, *C_BB;
    double *D_TT, *D_EE, *D_TE, *D_BB;
} AngularPowerSpectrum;

/** Spherical harmonic normalization helper */
typedef struct {
    int l, m;
    double norm;
    int is_real;
} SphericalHarmonic;

/* ===== Legendre Polynomials (L3) ===== */

/** P_l(x) recurrence: (l+1)P_{l+1}=(2l+1)xP_l - lP_{l-1}. O(l) */
double legendre_p(int l, double x);

/** P_l^m(x) associated Legendre: (-1)^m (1-x^2)^{m/2} d^m/dx^m P_l(x) */
double legendre_p_assoc(int l, int m, double x);

/* ===== Spherical Bessel (L3) ===== */

/** j_l(x) forward recurrence. O(l). */
double spherical_bessel_j(int l, double x);

/** y_l(x) spherical Bessel 2nd kind */
double spherical_bessel_y(int l, double x);

/* ===== Cl <-> Dl ===== */

double cl_to_dl(int l, double Cl);
double dl_to_cl(int l, double Dl);

/** Cosmic variance: dCl/Cl = sqrt(2/(2l+1)) */
double cosmic_variance(int l);

/** With noise+beam: dCl/Cl = sqrt(2/(2l+1))*(1+N_l/(C_l B_l^2)) */
double cosmic_variance_with_noise(int l, double Cl, double Nl, double Bl);

/* ===== L5: Analytic C_l (flat LCDM) ===== */

/** Simplified C_l^TT: SW plateau + acoustic peaks + damping envelope
 *  C_l ~ A_s * [SW + peaks * damping] / l(l+1)
 *  Good approximation for l >= 2, qualitative at all l */
void cmb_cmb_tt_analytic(double *cl, int l_max, double A_s, double n_s,
                          double l_eq, double l_d, double l_A);

int  cmb_aps_init(AngularPowerSpectrum *aps, size_t l_min, size_t l_max);
void cmb_aps_free(AngularPowerSpectrum *aps);
void cmb_aps_fill_Dl(AngularPowerSpectrum *aps);

/* ===== Spherical Harmonics ===== */

/** Real spherical harmonic Y_{lm}(theta,phi) for CMB maps */
double spherical_harmonic_real(int l, int m, double theta, double phi);

/** Complex Y_{lm}(theta,phi). Output in *re,*im */
void spherical_harmonic_complex(int l, int m, double theta, double phi,
                                 double *re, double *im);

/** Normalization factor for Y_{lm} */
double ylm_norm(int l, int m);

/** Factorial (int) */
double factorial_int(int n);

/* ===== Gaussian Random CMB Sky ===== */

/** Generate a_{lm} coefficients: a_{l0}~N(0,Cl), a_{lm}~N(0,Cl/2)+iN(0,Cl/2)
 *  Uses Box-Muller transform. a_{l,-m}=(-1)^m a_{lm}^* for reality. */
void cmb_generate_alm(double *alm_real, double *alm_imag,
                       const double *Cl, int l_max, unsigned int seed);

/** Synthesize map: T(theta,phi)=sum_{l,m} a_{lm} Y_{lm}(theta,phi) */
void cmb_synthesize_map(double *T_map, size_t n_pix,
                         const double *theta, const double *phi,
                         const double *alm_real, const double *alm_imag,
                         int l_max);

/* ===== Beam & Bandpower ===== */

/** Gaussian beam: B_l = exp(-l(l+1)*sigma_b^2/2), sigma_b=FWHM/sqrt(8*ln2) */
double cmb_beam_window(int l, double fwhm_rad);

/** Two-point correlation: C(theta)=(1/4pi)*sum_l (2l+1) Cl Pl(cos(theta)) */
double cmb_correlation_function(double theta, const double *Cl, int l_max);

/** Top-hat bandpower: bandpower = sum_{l_lo}^{l_hi} Cl / (l_hi-l_lo+1) */
double cmb_bandpower(int l_lo, int l_hi, const double *Cl, int l_max);

/* ===== CMB Gravitational Lensing (L8) ===== */

/**
 * Lensing deflection power spectrum C_l^{dd}:
 * C_l^{dd} = integral dz (W^kappa(z))^2 P_m(k=l/chi(z), z) / chi^2(z)
 *
 * Uses Limber approximation. The lensing potential phi(n) remaps the CMB:
 * T_lensed(n) = T_unlensed(n + grad phi(n))
 * This smooths acoustic peaks and generates B-modes from E-modes.
 *
 * W^kappa(z) = (3/2) Omega_m H0^2 (1+z) chi(z) (chi_s - chi) / (c^2 chi_s)
 * with chi_s = chi(z_rec).
 */
double cmb_lensing_kernel(double z, double Omega_m, double H0, double chi_s);

/** Compute lensing deflection power spectrum C_l^{dd} using Limber + trapezoidal.
 *  Requires pre-computed matter P(k,z) table. n_z integration points. */
int cmb_lensing_deflection_spectrum(double *Cldd, int l_max,
    const double *z_grid, const double *chi_z, const double **Pk_z,
    const double *k_grid, size_t n_k, size_t n_z,
    double Omega_m, double H0, double chi_star);

/** Lensed C_l^{TT}: C_l^{lensed} = C_l + convolution with C_l^{dd}.
 *  Approximate: C_l^lensed = C_l + dC_l where
 *  dC_l = sum_{L} C_L^{dd} * [(l-L)(l-L+1) C_{|l-L|} - l(l+1) C_l] */
double cmb_lensed_cl_approx(int l, const double *Cl, const double *Cldd, int l_max);

/** Lensed BB from E-modes:
 *  C_l^{BB,lensed} = 0.5 * sum_{L,l'} C_L^{dd} C_{l'}^{EE} * F(l,l',L)
 *  This is the primary B-mode foreground for tensor-mode detection. */
double cmb_lensed_bb_approx(int l, const double *Cl_EE, const double *Cldd, int l_max);

/** Sigma_8 fit from C_l normalization:
 *  sigma_8 ~ sigma_8_fid * sqrt(C_l^{obs}(l~10) / C_l^{fid}(l~10)) */
double cmb_sigma8_from_cl(double Cl_low, double Cl_low_fid, double sigma8_fid);

#endif /* CMB_POWER_H */
