#include "friedmann.h"
#include "cosmology_params.h"
#include "distances.h"
#include "universe_model.h"
#include <math.h>
#include <string.h>

/* BAO scale measurement from galaxy surveys */
double cosmology_bao_alpha_parallel(const FriedmannParams *p, double z, double r_s_fid, double r_s_true) {
    /* BAO alpha_parallel = [H(z)*r_s(z_d)]_true / [H(z)*r_s(z_d)]_fid
       Measures the Hubble parameter relative to the sound horizon. */
    if (!p || r_s_fid <= 0.0 || r_s_true <= 0.0) return 1.0;
    double H_z = friedmann_hubble(p, z);
    return (H_z * r_s_true) / (H_z * r_s_fid);
}

double cosmology_bao_alpha_perp(const FriedmannParams *p, double z, double r_s_fid, double r_s_true) {
    /* BAO alpha_perp = [D_A(z)/r_s(z_d)]_fid / [D_A(z)/r_s(z_d)]_true
       Measures the angular diameter distance relative to the sound horizon. */
    if (!p || r_s_fid <= 0.0 || r_s_true <= 0.0) return 1.0;
    double chi = cosmology_comoving_distance(p, z, COSMOLOGY_QUADRATURE_SIMPSON, 500);
    double D_A = cosmology_angular_diameter_distance(p, chi, z);
    return (D_A / r_s_fid) / (D_A / r_s_true);
}

/* Alcock-Paczynski test: ratio of transverse to radial BAO */
double cosmology_ap_ratio(const FriedmannParams *p, double z) {
    /* AP ratio F(z) = (1+z)*D_A(z)*H(z)/c
       Tests whether the assumed cosmology is self-consistent. */
    if (!p) return 1.0;
    double chi = cosmology_comoving_distance(p, z, COSMOLOGY_QUADRATURE_SIMPSON, 500);
    double D_A = cosmology_angular_diameter_distance(p, chi, z);
    double H_z = friedmann_hubble(p, z);
    return (1.0 + z) * D_A * H_z / (FRIEDMANN_C_SI / 1000.0);
}

/* Hubble parameter from cosmic chronometers */
double cosmology_cosmic_chronometer_H(const FriedmannParams *p, double z, double dz, double dt) {
    /* H(z) = -1/(1+z) * dz/dt ~ -1/(1+z) * Delta_z/Delta_t
       Cosmic chronometers measure dt from differential age evolution
       of passively evolving galaxies. */
    if (dz <= 0.0 || dt <= 0.0) return 0.0;
    return -1.0 / (1.0 + z) * dz / dt;
}

/* Weak lensing convergence power spectrum normalization */
double cosmology_lensing_kappa_cosmic_variance(double l, double f_sky) {
    /* Cosmic variance limited error on C_l^kk:
       Delta C_l / C_l = sqrt(2/((2l+1)*f_sky)) */
    if (l <= 0.0 || f_sky <= 0.0) return 0.0;
    return sqrt(2.0 / ((2.0*l + 1.0) * f_sky));
}

/* Galaxy bias: linear bias model */
double cosmology_galaxy_bias_linear(double delta_g, double delta_m) {
    /* b = delta_g / delta_m (linear bias)
       For LCDM at z=0: b ~ 1.0-2.0 for typical galaxies. */
    if (fabs(delta_m) < 1e-15) return 1.0;
    return delta_g / delta_m;
}

/* Redshift-space distortion parameter beta */
double cosmology_rsd_beta(const FriedmannParams *p, double a, double b, int n) {
    /* beta = f(a) / b where f is the growth rate and b is the galaxy bias.
       RSD measurements constrain f*sigma_8 through the beta*sigma_8_g combination. */
    if (b <= 0.0) return 0.0;
    double f = universe_growth_rate(p, a, n);
    return f / b;
}

/* Fisher matrix element for a cosmological parameter pair */
double cosmology_fisher_element(double dmu_dp1, double dmu_dp2, double sigma_mu) {
    /* F_ij = sum (dmu/dp_i * dmu/dp_j) / sigma_mu^2
       Fisher matrix formalism for forecasting parameter constraints. */
    if (sigma_mu <= 0.0) return 0.0;
    return dmu_dp1 * dmu_dp2 / (sigma_mu * sigma_mu);
}

/* Figure of Merit (FoM) for dark energy: 1/sqrt(det(Cov(w0,wa))) */
double cosmology_dark_energy_fom(double sigma_w0, double sigma_wa, double rho_w0wa) {
    /* FoM = 1 / (sigma_w0 * sigma_wa * sqrt(1-rho^2))
       DETF (Dark Energy Task Force) figure of merit. */
    double denom = sigma_w0 * sigma_wa * sqrt(1.0 - rho_w0wa * rho_w0wa);
    if (denom <= 0.0) return 0.0;
    return 1.0 / denom;
}

/* Magnification bias correction for lensing */
double cosmology_magnification_bias(double s, double alpha) {
    /* Magnification bias: delta_obs = delta_true + (5s-2)*kappa
       where s = dlog10(N(<m))/dm is the slope of the number counts. */
    return 5.0 * s - 2.0;
}

/* Limber approximation for angular power spectrum */
double cosmology_limber_integral_kernel(double chi, double W_A, double W_B, double a) {
    /* C_l^AB = integral dchi/chi^2 * W_A(chi)*W_B(chi) * P(k=l/chi, z(chi))
       Limber approximation (valid for l >> 1). */
    if (chi <= 0.0) return 0.0;
    return W_A * W_B / (chi * chi);
}

/* Photometric redshift scatter */
double cosmology_photoz_scatter(double z_true, double sigma_z0) {
    /* Photo-z error model: sigma_z = sigma_z0 * (1+z)
       Typical: sigma_z0 ~ 0.02-0.05 for optical surveys. */
    return sigma_z0 * (1.0 + z_true);
}

/* Neutrino mass constraint from large-scale structure */
double cosmology_neutrino_mass_suppression(double M_nu_eV, double omega_m) {
    /* Free-streaming scale for massive neutrinos:
       k_fs ~ 0.8 * (m_nu/1eV) * H(z)/(1+z)^2
       Massive neutrinos suppress power on scales k > k_fs.
       The suppression in sigma_8 due to neutrino mass is approximately:
       Delta_sigma_8 / sigma_8 ~ -0.04 * (M_nu / 0.1eV) */
    if (omega_m <= 0.0) return 0.0;
    return 1.0 - 0.04 * (M_nu_eV / 0.1);
}

/* Modified gravity mu parameter (deviation from GR) */
double cosmology_mg_mu_parameter(double Geff, double G) {
    /* mu = Geff/G in the Poisson equation:
       k^2*Psi = -4*pi*G*mu(a,k)*a^2*rho*delta
       In GR: mu = 1. */
    if (G <= 0.0) return 1.0;
    return Geff / G;
}

/* Modified gravity Sigma parameter (light deflection) */
double cosmology_mg_sigma_parameter(double mu, double eta_mg) {
    /* Sigma = mu*(1+eta)/2 parametrises the Weyl potential
       affecting light propagation. In GR: Sigma = 1. */
    return mu * (1.0 + eta_mg) / 2.0;
}

/* ISW (Integrated Sachs-Wolfe) effect amplitude */
double cosmology_isw_amplitude(const FriedmannParams *p, double z1, double z2, int n) {
    /* ISW effect arises from time-varying gravitational potentials
       in non-EdS cosmologies. Significant when OL > 0. */
    if (!p) return 0.0;
    if (z2 <= z1) return 0.0;
    double dz = (z2 - z1) / (double)n;
    double integ = 0.0;
    int i;
    for (i = 0; i < n; i++) {
        double z = z1 + (i + 0.5) * dz;
        double a = 1.0 / (1.0 + z);
        double D = universe_growth_factor(p, a, 100);
        double f = universe_growth_rate(p, a, 100);
        double dphidt = (1.0 - f) * D;
        integ += dphidt * dz;
    }
    return integ;
}

/* Peak-background split halo bias */
double cosmology_halo_bias_peak_background(double nu, double delta_c) {
    /* b(nu) = 1 + (nu^2 - 1)/delta_c
       where nu = delta_c/sigma(M) is the peak height. */
    if (delta_c <= 0.0) return 1.0;
    return 1.0 + (nu*nu - 1.0) / delta_c;
}

/* Mass-observable relation for cluster cosmology */
double cosmology_mass_observable_scaling(double M, double M_pivot, double A, double alpha) {
    /* M_obs = A * (M/M_pivot)^alpha
       Standard power-law scaling relation for SZ, X-ray, or optical richness. */
    if (M_pivot <= 0.0) return 0.0;
    return A * pow(M / M_pivot, alpha);
}

/* Signal-to-noise ratio for a cluster detection */
double cosmology_cluster_snr(double signal, double noise_rms) {
    if (noise_rms <= 0.0) return 0.0;
    return signal / noise_rms;
}

/* Eddington bias correction for cluster mass function */
double cosmology_eddington_bias_correction(double sigma_lnM, double alpha_MF) {
    /* n_obs(M) = n_true(M) * exp(0.5*(alpha_MF*sigma_lnM)^2)
       where alpha_MF = -d ln n / d ln M is the slope of the mass function. */
    double arg = 0.5 * alpha_MF * alpha_MF * sigma_lnM * sigma_lnM;
    return exp(arg);
}

/* k-correction for galaxy SED */
double cosmology_k_correction_sed(double z, double alpha_nu, double beta) {
    /* K(z) = -2.5*(alpha_nu+1)*log10(1+z) + beta*z
       Extended k-correction with color term beta. */
    return -2.5 * (alpha_nu + 1.0) * log10(1.0 + z) + beta * z;
}

/* Evolution correction for galaxy luminosities */
double cosmology_evolution_correction(double z, double Q) {
    /* L(z) = L(0) * (1+z)^Q
       Q ~ 3 for passive evolution, Q ~ 1 for star-forming galaxies. */
    return pow(1.0 + z, Q);
}

/* Lyman-alpha forest effective optical depth */
double cosmology_lyman_alpha_tau_eff(double z, double tau0, double gamma) {
    /* tau_eff(z) = tau0 * (1+z)^gamma
       Observed: tau0 ~ 0.002, gamma ~ 3.7 for z ~ 2-4. */
    return tau0 * pow(1.0 + z, gamma);
}

/* Gunn-Peterson optical depth */
double cosmology_gunn_peterson_tau(double z, double n_HI, double H_z) {
    /* tau_GP = n_HI * sigma_alpha * c / H(z)
       Complete Gunn-Peterson trough when tau >> 1. */
    double sigma_alpha = 4.48e-22;  /* m^2, Ly-alpha cross-section */
    if (H_z <= 0.0) return 0.0;
    return n_HI * sigma_alpha * FRIEDMANN_C_SI / (H_z * 1000.0 / FRIEDMANN_MPC_TO_M);
}

/* 21cm brightness temperature */
double cosmology_21cm_brightness_temp(double z, double x_HI, double T_s, const FriedmannParams *p) {
    /* T_21 = 27 * x_HI * (1+delta) * (1 - T_cmb/T_s) * sqrt((1+z)/10) mK
       where T_s is the spin temperature and x_HI is the neutral fraction. */
    if (!p) return 0.0;
    double T_cmb = friedmann_cmb_temperature(p, z);
    double factor = 1.0 - T_cmb / T_s;
    return 27.0 * x_HI * factor * sqrt((1.0 + z) / 10.0);
}