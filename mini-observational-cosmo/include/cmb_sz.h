#ifndef CMB_SZ_H
#define CMB_SZ_H

#include "cosmology.h"

/* ============================================================================
 * Cosmic Microwave Background & Sunyaev-Zel'dovich Effect
 * ============================================================================
 *
 * L1: CMB temperature, blackbody spectrum
 * L2: CMB primary anisotropies (Sachs-Wolfe, acoustic peaks)
 * L3: Spherical harmonics, C_l power spectrum
 * L4: Sunyaev-Zel'dovich effect (thermal & kinetic)
 * L5: CMB parameter estimation
 * L6: Sound horizon, Silk damping, recombination
 * L7: SZ cluster surveys (Planck, SPT, ACT)
 *
 * Reference: Dodelson & Schmidt (2020) Ch. 5-7
 *            Sunyaev & Zel'dovich, ARAA 18, 537 (1980)
 *            Hu & Dodelson, ARAA 40, 171 (2002)
 * ============================================================================ */

/* --- L1: CMB Temperature --- */

/**
 * CMB temperature at redshift z.
 *
 * T_cmb(z) = T_cmb0 * (1+z)
 *
 * L1: The CMB is a near-perfect blackbody at T ~ 2.725 K today.
 * COBE/FIRAS measured deviations < 50 ppm from blackbody (Mather+ 1994).
 */
double cmb_temperature_z(const CosmoParams *p, double z);

/**
 * CMB blackbody specific intensity B_nu(nu, T).
 *
 * B_nu = (2*h*nu^3/c^2) / (exp(h*nu/(kB*T)) - 1) [Jy/sr]
 *
 * L1: Planck spectrum. The CMB is the most perfect blackbody
 * ever observed in nature.
 */
double cmb_blackbody_intensity(double nu_Hz, double T_K);

/**
 * CMB photon number density at redshift z.
 *
 * n_gamma = (2*zeta(3)/pi^2) * (kB*T/(hbar*c))^3
 *
 * At z=0: n_gamma ~ 410 photons/cm^3
 */
double cmb_photon_number_density(const CosmoParams *p, double z);

/**
 * CMB energy density at redshift z.
 *
 * rho_gamma = a_rad * T^4 [J/m^3]
 * where a_rad = pi^2*kB^4/(15*hbar^3*c^3)
 */
double cmb_energy_density(const CosmoParams *p, double z);

/* --- L2: CMB Primary Anisotropies --- */

/**
 * Sachs-Wolfe effect (ISW for time-varying potentials).
 *
 * Delta_T/T = -(1/3)*Phi(decoupling) for adiabatic perturbations.
 *
 * L2: Gravitational redshift from photons climbing out of potential
 * wells at last scattering. Dominant at large angular scales (l < 100).
 *
 * Reference: Sachs & Wolfe, ApJ 147, 73 (1967)
 */
double cmb_sachs_wolfe_amplitude(const CosmoParams *p, double l);

/**
 * CMB temperature power spectrum C_l^{TT} (simplified formula).
 *
 * C_l^{TT} ∝ integral dk/k * [Theta_l(k)]^2 * P_prim(k)
 *
 * L3: The angular power spectrum is the spherical harmonic transform
 * of the 2-point correlation function of CMB temperature.
 *
 * l ~ 200: acoustic scale (distance sound traveled before recombination
 *           divided by angular diameter distance to last scattering)
 */
double cmb_tt_power_spectrum(const CosmoParams *p, int l);

/**
 * Acoustic peak positions (approximate).
 *
 * l_n = n * pi * D_A(z_rec) / r_s(z_rec)
 *
 * where r_s is the sound horizon and D_A is the angular diameter distance.
 * First peak at l_1 ~ 220 for LCDM.
 *
 * L6: The acoustic peaks are the harmonic series of sound waves
 * in the pre-recombination plasma. Peak positions measure the
 * geometry of the universe.
 */
double cmb_acoustic_peak_position(const CosmoParams *p, int n_peak);

/* --- L4: Sunyaev-Zel'dovich Effect --- */

/**
 * Thermal SZ effect: Compton y-parameter.
 *
 * y = (kB*sigma_T/(m_e*c^2)) * integral n_e * T_e dl
 *
 * L4: Hot electrons in galaxy clusters inverse-Compton scatter
 * CMB photons to higher energies, distorting the CMB spectrum.
 *
 * Delta_T/T_0 = y * [x*coth(x/2) - 4] where x = h*nu/(kB*T_cmb)
 *
 * Reference: Sunyaev & Zel'dovich, Comm. Ap. Sp. Phys. 4, 173 (1972)
 */
double cmb_sz_compton_y(double n_e_cm3, double T_e_keV,
                         double path_length_kpc);

/**
 * Thermal SZ temperature decrement/increment at frequency nu.
 *
 * At nu < 218 GHz: decrement (CMB appears cooler behind cluster)
 * At nu > 218 GHz: increment
 * At nu = 218 GHz: zero crossing
 */
double cmb_sz_temperature_shift(double y_compton, double nu_GHz, double T_cmb_K);

/**
 * Integrated SZ Y-parameter within a spherical overdensity radius.
 *
 * Y_500 = (sigma_T/(m_e*c^2)) * integral_0^{R_500} P_e(r) * 4*pi*r^2 dr
 *
 * Y_500 scales with cluster mass: Y_500 ∝ M_500^{5/3} * E(z)^{2/3}
 *
 * L7: SZ cluster counts constrain sigma_8 and Omega_m.
 *
 * Reference: Planck Collaboration, A&A 571, A20 (2014)
 */
double cmb_sz_y_integrated(double M_500_solar, double z, const CosmoParams *p);

/**
 * Kinetic SZ effect: Doppler shift from cluster bulk motion.
 *
 * Delta_T/T = -(v_p/c) * tau
 *
 * where v_p is the peculiar velocity along the line of sight,
 * tau = sigma_T * integral n_e dl is the optical depth.
 *
 * L4: kSZ is typically an order of magnitude smaller than tSZ
 * but has a different spectral signature (pure blackbody shift).
 */
double cmb_sz_kinetic_temperature_shift(double v_peculiar_kms,
                                          double tau_optical);

/**
 * CMB optical depth to reionization.
 *
 * tau = integral_{0}^{z_reion} sigma_T * n_e(z) * c*dz/((1+z)*H(z))
 *
 * L6: Planck 2018: tau = 0.054 ± 0.007.
 * Reionization occurred at z_re ~ 7.7 ± 0.7.
 */
double cmb_optical_depth_reionization(const CosmoParams *p,
                                       double z_reion, double f_esc);

#endif /* CMB_SZ_H */
