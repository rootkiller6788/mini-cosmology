# Course Alignment - mini-observational-cosmo

## Nine-School Curriculum Mapping

### MIT 8.942 - Cosmology
| Topic | Implementation |
|-------|---------------|
| Friedmann equation, E(z) | `cosmo_ez()`, `cosmo_hubble_z()` |
| Distance measures (Hogg 1999) | `cosmo_comoving/luminosity/angular_diameter_distance()` |
| Growth of structure | `cosmo_growth_factor_D()`, `cosmo_growth_rate_f()` |
| CMB anisotropies | `cmb_tt_power_spectrum()`, `cmb_acoustic_peak_position()` |
| Weak lensing | `lens_shear_correlation_xiplus()` |
| BAO | `lss_bao_dv()` |

### Stanford PHYSICS 230 - General Relativity
| Topic | Implementation |
|-------|---------------|
| Gravitational lensing | `lens_einstein_radius_*()`, `lens_solve_sis()` |
| Etherington reciprocity | `dm_etherington_test()` + Lean theorem |
| Lens equation, caustics | `lens_magnification()`, `lens_reduced_shear()` |

### Berkeley PHYS 231 - GR
| Topic | Implementation |
|-------|---------------|
| Friedmann models | `cosmo_params_planck2018/edS()` |
| Curvature geometries | `cosmo_sk_curvature()`, `UniverseGeometry` |
| Horizons | `dm_particle_horizon()`, `dm_event_horizon()` |

### Caltech Ph 217 - Cosmology and Galaxy Formation
| Topic | Implementation |
|-------|---------------|
| Galaxy bias | `lss_galaxy_bias_linear()` |
| Halo model, HOD | `lss_halo_mass_function()` |
| Schechter LF | `lss_schechter_lf()` |
| Galaxy formation efficiency | Documented |

### Princeton PHY 525 - Extragalactic Astronomy
| Topic | Implementation |
|-------|---------------|
| Distance ladder | `dm_parallax_distance()`, `dm_cepheid_*()`, `dm_snia_*()` |
| Hubble diagram, H0 | `dm_fit_h0_from_hubble_diagram()` |
| Tully-Fisher | `dm_tully_fisher_absolute_magnitude()` |
| K-correction | `dm_k_correction()` |

### Cambridge Part III - Cosmology
| Topic | Implementation |
|-------|---------------|
| CMB physics | `cmb_blackbody_intensity()`, `cmb_temperature_z()` |
| SZ effect (thermal + kinetic) | `cmb_sz_compton_y()`, `cmb_sz_kinetic_temperature_shift()` |
| Reionization | `cmb_optical_depth_reionization()` |
| Parameter estimation | `pe_mcmc_metropolis_hastings()`, `pe_fisher_matrix()` |

### Oxford - Advanced Cosmology
| Topic | Implementation |
|-------|---------------|
| Dark energy models | `CosmoParams.w`, `DarkEnergyEoS` in Lean |
| Modified gravity | `cosmo_growth_index_gamma()`, `GravityModel` in Lean |
| Survey forecasting | `pe_snia_survey_yield()`, `pe_bao_forecast_error()` |

### ETH 402-0891 - GR and Cosmology
| Topic | Implementation |
|-------|---------------|
| Conformal time | `dm_conformal_time()` |
| Event/particle horizons | `dm_particle_horizon()`, `dm_event_horizon()` |
| Acceleration transition | `cosmo_acceleration_transition_z()` |
| Deceleration parameter | `cosmo_deceleration_parameter()` |

### Tokyo - Observational Cosmology
| Topic | Implementation |
|-------|---------------|
| Power spectrum P(k) | `lss_linear_power_spectrum()` |
| Transfer function (BBKS/EH) | `lss_transfer_function_bbks/e_h()` |
| RSD multipoles | `lss_rsd_power_multipole()` |
| AP test | `lss_alcock_paczynski_F()` |
| Limber approximation | `lss_limber_Cl()` |

## Reference Textbooks

| Textbook | Author(s) | Coverage |
|----------|-----------|----------|
| Modern Cosmology | Dodelson & Schmidt (2020) | Ch. 1-13 (full) |
| Cosmology | Weinberg (2008) | Ch. 1-8 |
| Cosmological Physics | Peacock (1999) | Ch. 4-18 |
| Cosmological Inflation and LSS | Liddle & Lyth (2000) | Ch. 3-11 |
| Principles of Physical Cosmology | Peebles (1993) | Ch. 5-13 |
