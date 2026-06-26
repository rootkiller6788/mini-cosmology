/**
 * @file cmb_primordial.h
 * @brief Primordial power spectrum: scalar, tensor, inflationary parameters
 * Refs: Planck 2018, Dodelson & Schmidt Ch.7, Baumann (2009) TASI
 * Knowledge: L1(Pk,ns,r) L2(inflation) L4(primordial perturbations)
 *            L7(matter power spectrum) L8(sigma_8, growth factor)
 */
#ifndef CMB_PRIMORDIAL_H
#define CMB_PRIMORDIAL_H
#include <stddef.h>

/** Scalar primordial power spectrum parameters */
typedef struct {
    double A_s;           /* amplitude at k_pivot */
    double n_s;           /* scalar spectral index */
    double alpha_s;       /* running dn_s/dlnk */
    double beta_s;        /* running of running */
    double k_pivot;       /* pivot scale [Mpc^{-1}] */
} PrimordialScalarPS;

/** Tensor primordial power spectrum parameters */
typedef struct {
    double A_t;           /* tensor amplitude */
    double n_t;           /* tensor spectral index */
    double r;             /* tensor-to-scalar ratio r=A_t/A_s */
    int    consistency;   /* 1 if consistency n_t=-r/8 holds */
} PrimordialTensorPS;

/** Full primordial power spectrum */
typedef struct {
    PrimordialScalarPS scalar;
    PrimordialTensorPS tensor;
    int has_tensors;
} PrimordialPS;

/* ===== Scalar Power Spectrum (L1,L4) ===== */

/** P_s(k) = A_s * (k/k_pivot)^{n_s - 1}
 *  Delta_s^2(k) = (k^3/2pi^2) * P_s(k)    (dimensionless primordial) */
double cmb_primordial_scalar_Pk(double k, double A_s, double n_s, double k_pivot);

/** With running: P_s(k)=A_s*(k/k_pivot)^{n_s-1+0.5*alpha_s*ln(k/k_pivot)} */
double cmb_primordial_scalar_Pk_running(double k, double A_s, double n_s,
                                         double alpha_s, double k_pivot);

/** Dimensionless scalar: Delta_s^2(k) */
double cmb_dimensionless_scalar(double k, double A_s, double n_s, double k_pivot);

/** Spectral index at scale k: n_s(k)=n_s(k_pivot)+alpha_s*ln(k/k_pivot) */
double cmb_spectral_index_at_k(double k, double n_s_pivot, double alpha_s,
                                double k_pivot);

/* ===== Tensor Power Spectrum (L8) ===== */

/** P_t(k) = A_t * (k/k_pivot)^{n_t}. Ratio r = A_t/A_s */
double cmb_primordial_tensor_Pk(double k, double A_t, double n_t, double k_pivot);

/** Consistency: n_t = -r/8 (single-field slow-roll inflation) */
double cmb_tensor_spectral_index_from_r(double r);

/** A_t from r: A_t = r * A_s */
double cmb_tensor_amplitude_from_r(double r, double A_s);

/* ===== Initialization ===== */

void cmb_primordial_init_planck2018(PrimordialPS *ps);

void cmb_primordial_init(PrimordialPS *ps, double A_s, double n_s,
                          double k_pivot, double r, int has_tensors);

/* ===== Slow-Roll Inflation (L8) ===== */

/** epsilon = r/16 (slow-roll parameter) */
double cmb_slowroll_epsilon_from_r(double r);

/** eta from n_s: n_s-1 = 2*eta - 6*epsilon */
double cmb_slowroll_eta(double n_s, double epsilon);

/** Inflation energy scale V^{1/4} ~ (3pi^2 A_s r / 2)^{1/4} * M_pl [GeV] */
double cmb_inflation_energy_scale(double A_s, double r);

/** e-folds from pivot: N ~ 57 + 0.25*ln(r/0.07) */
double cmb_efolds_from_r(double r);

/* ===== Matter Power Spectrum (L7) ===== */

/** Matter power today: P_m(k) = (2pi^2/k^3)*(4/9)*(k/H0)^4*T^2(k)*Delta_s^2(k) */
double cmb_matter_power(double k, double A_s, double n_s, double k_pivot,
                         double T_k, double H0);

/** Growth factor D(z) in flat LCDM (Heath 1977 integral approximation) */
double cmb_growth_factor(double z, double Omega_m, double Omega_Lambda);

/** P_m(k,z) = D^2(z) * P_m(k,0) */
double cmb_matter_power_at_z(double k, double z, double A_s, double n_s,
                              double k_pivot, double T_k, double H0,
                              double Omega_m, double Omega_Lambda);

/** sigma_R: RMS matter fluctuation in sphere radius R [Mpc/h] */
double cmb_sigma_r(double R, const double *k, const double *Pk, size_t n_k);

/** sigma_8: RMS at 8 Mpc/h scale (cosmological parameter) */
double cmb_sigma8(const double *k, const double *Pk, size_t n_k, double h);

#endif /* CMB_PRIMORDIAL_H */
