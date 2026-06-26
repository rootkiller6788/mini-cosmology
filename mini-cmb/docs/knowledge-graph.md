# Knowledge Graph ? mini-cmb

## L1: Definitions

| # | Knowledge Point | Implementation | Status |
|---|----------------|----------------|--------|
| 1 | CMB monopole temperature T0 = 2.7255 K | `cmb_core.h` CMB_T0, CMBTemperature | Complete |
| 2 | CMB blackbody spectral radiance I_nu | `cmb_core.c` cmb_spectral_radiance() | Complete |
| 3 | Brightness temperature T_b | `cmb_core.c` cmb_brightness_temperature() | Complete |
| 4 | Spectral energy density u_nu | `cmb_core.c` cmb_energy_density_per_freq() | Complete |
| 5 | Photon number density n_gamma | `cmb_core.c` cmb_photon_number_density() | Complete |
| 6 | Entropy density s_gamma | `cmb_core.c` cmb_entropy_density() | Complete |
| 7 | CMB dipole (kinematic) | `cmb_core.h` CMBDipole, cmb_dipole_init() | Complete |
| 8 | Angular power spectrum C_l | `cmb_power.h` AngularPowerSpectrum | Complete |
| 9 | D_l = l(l+1)C_l/(2pi) | `cmb_power.c` cl_to_dl(), dl_to_cl() | Complete |
| 10 | Cosmic variance dCl/Cl | `cmb_power.c` cosmic_variance() | Complete |
| 11 | Primordial scalar amplitude A_s | `cmb_primordial.h` PrimordialScalarPS | Complete |
| 12 | Scalar spectral index n_s | `cmb_primordial.h` cmb_primordial_scalar_Pk() | Complete |
| 13 | Tensor-to-scalar ratio r | `cmb_primordial.h` PrimordialTensorPS | Complete |
| 14 | Hubble constant H0 | `cmb_cosmology.h` CosmologicalParams | Complete |
| 15 | Density parameters Omega_i | `cmb_cosmology.h` CosmologicalParams | Complete |
| 16 | Comoving distance chi(z) | `cmb_cosmology.c` cmb_comoving_distance() | Complete |
| 17 | Angular diameter distance D_A | `cmb_cosmology.c` cmb_angular_diameter_distance() | Complete |
| 18 | Luminosity distance D_L | `cmb_cosmology.c` cmb_luminosity_distance() | Complete |
| 19 | Distance modulus mu | `cmb_cosmology.c` cmb_distance_modulus() | Complete |
| 20 | Sound horizon r_s | `cmb_transfer.c` cmb_sound_horizon_init() | Complete |
| 21 | Silk damping scale l_D | `cmb_transfer.c` cmb_silk_damping_init() | Complete |
| 22 | Redshift of recombination z_rec | `cmb_transfer.c` cmb_z_recombination() | Complete |
| 23 | Baryon-photon ratio R | `cmb_transfer.c` cmb_baryon_photon_ratio() | Complete |
| 24 | Temperature evolution T(z)=T0(1+z) | `cmb_core.c` cmb_temperature_at_redshift() | Complete |
| 25 | E-mode polarization C_l^{EE} | `cmb_polarization.h` PolarizationSpectra | Complete |
| 26 | B-mode polarization C_l^{BB} | `cmb_polarization.c` cmb_polarization_bb_tensor_analytic() | Complete |
| 27 | TE cross-spectrum C_l^{TE} | `cmb_polarization.c` cmb_polarization_te_analytic() | Complete |
| 28 | Lensing deflection C_l^{dd} | `cmb_power.c` cmb_lensing_deflection_spectrum() | Complete |
| 29 | Reionization optical depth tau | `cmb_polarization.c` cmb_reionization_ee_add() | Complete |

## L2: Core Concepts

| # | Knowledge Point | Implementation | Status |
|---|----------------|----------------|--------|
| 1 | Hot Big Bang relic radiation | `cmb_core.c` ? full blackbody spectrum | Complete |
| 2 | Surface of last scattering | `cmb_transfer.c` cmb_visibility_init() | Complete |
| 3 | Acoustic oscillations in photon-baryon plasma | `cmb_power.c` cmb_cmb_tt_analytic() peaks | Complete |
| 4 | Diffusion damping (Silk damping) | `cmb_transfer.c` cmb_damping_envelope() | Complete |
| 5 | Sachs-Wolfe effect | `cmb_power.c` analytic model at low l | Complete |
| 6 | Doppler peaks | `cmb_power.c` acoustic peak structure | Complete |
| 7 | Sunyaev-Zel'dovich effect (thermal) | `cmb_core.c` cmb_sz_y_parameter(), g(x) | Complete |
| 8 | Kinetic SZ effect | `cmb_core.c` cmb_ksz_amplitude() | Complete |
| 9 | Reionization | `cmb_core.h` CMB_TAU_REION, CMB_Z_REION | Complete |
| 10 | Baryon acoustic oscillations (BAO) | `cmb_transfer.c` Eisenstein-Hu transfer | Complete |
| 11 | Inflationary origin of fluctuations | `cmb_primordial.c` ? slow-roll parameters | Complete |
| 12 | Statistical isotropy of CMB | `cmb_power.c` ? a_lm statistics | Complete |
| 13 | CMB polarization (E/B decomposition) | `cmb_polarization.c` ? EE/TE/BB spectra | Complete |
| 14 | CMB gravitational lensing by LSS | `cmb_power.c` ? lensing kernel + convolution | Complete |
| 15 | Reionization imprint on polarization | `cmb_polarization.c` ? reionization bump | Complete |

## L3: Mathematical Structures

| # | Knowledge Point | Implementation | Status |
|---|----------------|----------------|--------|
| 1 | Legendre polynomials P_l(x) | `cmb_power.c` legendre_p() ? recurrence | Complete |
| 2 | Associated Legendre P_l^m(x) | `cmb_power.c` legendre_p_assoc() | Complete |
| 3 | Spherical Bessel j_l(x) | `cmb_power.c` spherical_bessel_j() | Complete |
| 4 | Spherical Bessel y_l(x) | `cmb_power.c` spherical_bessel_y() | Complete |
| 5 | Spherical harmonics Y_lm | `cmb_power.c` spherical_harmonic_real/complex() | Complete |
| 6 | Gaussian random field on S^2 | `cmb_power.c` cmb_generate_alm(), cmb_synthesize_map() | Complete |
| 7 | Fourier transforms on sphere | Through alm synthesis | Complete |
| 8 | Transfer functions T(k), Delta_l(k) | `cmb_transfer.h` CMBTransfer | Complete |
| 9 | Line-of-sight integration | `cmb_transfer.c` cmb_line_of_sight_integral() | Complete |
| 10 | Limber approximation for lensing | `cmb_power.c` cmb_lensing_deflection_spectrum() | Complete |

## L4: Fundamental Laws

| # | Knowledge Point | Implementation | Status |
|---|----------------|----------------|--------|
| 1 | Planck law (blackbody) | `cmb_core.c` cmb_spectral_radiance() | Complete |
| 2 | Stefan-Boltzmann law | `cmb_core.c` cmb_total_energy_density() | Complete |
| 3 | Wien displacement law | `cmb_core.c` cmb_wien_peak_wavelength/freq() | Complete |
| 4 | Rayleigh-Jeans limit | `cmb_core.c` cmb_rayleigh_jeans_limit() | Complete |
| 5 | Wien tail | `cmb_core.c` cmb_wien_tail_limit() | Complete |
| 6 | Friedmann equations | `cmb_cosmology.c` cmb_hubble_z() | Complete |
| 7 | Boltzmann equation (photon transfer) | `cmb_transfer.c` ? source function | Complete |
| 8 | Thomson scattering | `cmb_core.h` CMB_SIGMA_T, optical depth | Complete |
| 9 | Primordial power spectrum from inflation | `cmb_primordial.c` ? P_s(k), P_t(k) | Complete |
| 10 | Inflation consistency n_t = -r/8 | `cmb_primordial.c` cmb_tensor_spectral_index_from_r() | Complete |
| 11 | Poisson equation for structure | `cmb_primordial.c` cmb_matter_power() | Complete |
| 12 | Thomson scattering polarization generation | `cmb_polarization.c` cmb_polarization_ee_analytic() | Complete |
| 13 | Tensor B-mode from primordial GW | `cmb_polarization.c` cmb_polarization_bb_tensor_analytic() | Complete |
| 14 | TE adiabatic-isocurvature discriminant | `cmb_polarization.c` cmb_polarization_te_analytic() | Complete |

## L5: Computational Methods

| # | Knowledge Point | Implementation | Status |
|---|----------------|----------------|--------|
| 1 | Simpson numerical integration | `cmb_cosmology.c` ? all distance/time integrals | Complete |
| 2 | Legendre recurrence (stable) | `cmb_power.c` legendre_p() | Complete |
| 3 | Spherical Bessel recurrence | `cmb_power.c` spherical_bessel_j() | Complete |
| 4 | Box-Muller Gaussian RNG | `cmb_power.c` box_muller() | Complete |
| 5 | Analytic C_l model | `cmb_power.c` cmb_cmb_tt_analytic() | Complete |
| 6 | Line-of-sight integration | `cmb_transfer.c` cmb_line_of_sight_integral() | Complete |
| 7 | BBKS transfer function | `cmb_transfer.c` cmb_transfer_bbks() | Complete |
| 8 | Eisenstein-Hu transfer | `cmb_transfer.c` cmb_transfer_eisenstein_hu() | Complete |
| 9 | Growth factor fitting formula | `cmb_primordial.c` cmb_growth_factor() | Complete |
| 10 | sigma_R integration | `cmb_primordial.c` cmb_sigma_r() | Complete |
| 11 | Analytic EE polarization spectrum | `cmb_polarization.c` cmb_polarization_ee_analytic() | Complete |
| 12 | Analytic BB tensor spectrum | `cmb_polarization.c` cmb_polarization_bb_tensor_analytic() | Complete |
| 13 | Lensed C_l convolution | `cmb_power.c` cmb_lensed_cl_approx() | Complete |
| 14 | Chi-squared r likelihood | `cmb_polarization.c` cmb_tensor_chi2() | Complete |

## L6: Canonical Systems

| # | Knowledge Point | Implementation | Status |
|---|----------------|----------------|--------|
| 1 | Standard LCDM cosmology | `cmb_cosmology.c` cmb_cosmology_init_planck2018() | Complete |
| 2 | CMB power spectrum (full) | `cmb_power.c` ? analytic model with peaks | Complete |
| 3 | Acoustic peak series (l ~ 220, 540, 820...) | `cmb_power.c` example_power_spectrum.c | Complete |
| 4 | Damping tail (l > 1000) | `cmb_transfer.c` cmb_damping_envelope() | Complete |
| 5 | SW plateau (l < 100) | `cmb_power.c` analytic model | Complete |
| 6 | Recombination epoch | `cmb_transfer.c` cmb_z_recombination() | Complete |
| 7 | Matter power spectrum | `cmb_primordial.c` cmb_matter_power() | Complete |
| 8 | BAO in matter power spectrum | `cmb_transfer.c` Eisenstein-Hu T(k) | Complete |
| 9 | sigma_8 parameter | `cmb_primordial.c` cmb_sigma8() | Complete |
| 10 | Age of universe | `cmb_cosmology.c` cmb_age_today() | Complete |
| 11 | Polarization power spectra (EE/TE/BB) | `cmb_polarization.c` | Complete |
| 12 | Reionization bump physics | `cmb_polarization.c` cmb_reionization_ee_add() | Complete |

## L7: Applications

| # | Knowledge Point | Implementation | Status |
|---|----------------|----------------|--------|
| 1 | CMB map synthesis (Gaussian random field) | `cmb_power.c` cmb_generate_alm(), synthesize_map() | Complete |
| 2 | Matter power spectrum at arbitrary z | `cmb_primordial.c` cmb_matter_power_at_z() | Complete |
| 3 | Distance modulus (Hubble diagram) | `cmb_cosmology.c` cmb_distance_modulus() | Complete |
| 4 | CMB blackbody analysis example | `examples/example_cmb_blackbody.c` | Complete |
| 5 | Power spectrum analysis example | `examples/example_power_spectrum.c` | Complete |
| 6 | Cosmological distance example | `examples/example_cosmology.c` | Complete |
| 7 | Primordial spectrum example | `examples/example_primordial.c` | Complete |
| 8 | tau estimation from low-l EE | `cmb_polarization.c` cmb_tau_from_ee_lowl() | Complete |
| 9 | r best-fit from BB likelihood | `cmb_polarization.c` cmb_r_bestfit() | Complete |
| 10 | Lensed BB foreground estimation | `cmb_power.c` cmb_lensed_bb_approx() | Complete |
| 11 | sigma_8 from C_l normalization | `cmb_power.c` cmb_sigma8_from_cl() | Complete |

## L8: Advanced Topics

| # | Knowledge Point | Implementation | Status |
|---|----------------|----------------|--------|
| 1 | Primordial gravitational waves (tensor modes) | `cmb_primordial.c` cmb_primordial_tensor_Pk() | Complete |
| 2 | Slow-roll inflation parameters | `cmb_primordial.c` cmb_slowroll_epsilon/eta() | Complete |
| 3 | Inflation energy scale | `cmb_primordial.c` cmb_inflation_energy_scale() | Complete |
| 4 | Consistency relation n_t = -r/8 | `cmb_primordial.c` cmb_tensor_spectral_index_from_r() | Complete |
| 5 | Spectral index running | `cmb_primordial.c` cmb_primordial_scalar_Pk_running() | Complete |
| 6 | CMB gravitational lensing | `cmb_power.c` cmb_lensing_kernel/deflection_spectrum() | Complete |
| 7 | B-mode polarization from tensors | `cmb_polarization.c` cmb_polarization_bb_tensor_analytic() | Complete |
| 8 | Lensed B-mode foreground (delensing) | `cmb_power.c` cmb_lensed_bb_approx() | Complete |

## L9: Research Frontiers

| # | Knowledge Point | Implementation | Status |
|---|----------------|----------------|--------|
| 1 | CMB spectral distortions (mu/y) | Documented (SZ y-parameter implemented) | Partial |
| 2 | CMB-S4 / LiteBIRD science goals | Documented | Partial |
| 3 | sigma_8 tension | `cmb_primordial.c` ? sigma_8 with comment | Partial |
| 4 | Hubble tension (H0 ~ 67 vs 73) | `cmb_cosmology.c` ? H0 parameter | Partial |
| 5 | Primordial B-modes | `cmb_polarization.c` cmb_polarization_bb_tensor_analytic() | Partial |
| 6 | Delensing for r ~ 10^{-3} sensitivity | `cmb_power.c` cmb_lensed_bb_approx() | Partial |
| 7 | CMB-S4 forecasting (sigma_r ~ 0.0005) | `cmb_polarization.c` cmb_tensor_chi2() framework | Partial |
