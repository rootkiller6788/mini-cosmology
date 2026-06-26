# Knowledge Graph - mini-observational-cosmo

## L1: Definitions

| # | Concept | C Implementation | Lean Formalization |
|---|---------|-----------------|-------------------|
| 1 | Cosmological Parameters (H0, Om, OL, w, ns, s8) | `CosmoParams` struct in `cosmology.h` | `FlatLCDMParameters` |
| 2 | Hubble constant H0 [km/s/Mpc] | `cosmo_params_planck2018()` | `planck2018` record |
| 3 | Density parameters Ωm, ΩΛ, Ωr, Ωk | `CosmoParams` fields | `DensityParameter` type |
| 4 | Critical density ρcrit | `cosmo_rho_crit()` | - |
| 5 | Hubble distance/time | `cosmo_hubble_distance/time()` | - |
| 6 | Dimensionless h = H0/100 | `cosmo_little_h()` | - |
| 7 | Redshift z | `CosmoDistance` struct | `Redshift` type |
| 8 | CMB temperature T0 | `COSMO_T_CMB0` constant | - |
| 9 | Speed of light c | `COSMO_C_SI` / `COSMO_C_KMS` | - |
| 10 | Physical constants (G, Msun, Mpc, etc.) | macro constants | - |
| 11 | Distance types (comoving, luminosity, angular) | `CosmoDistance` struct | `DistanceType` inductive |
| 12 | Universe geometry (open/flat/closed) | `cosmo_sk_curvature()` | `UniverseGeometry` inductive |
| 13 | Distance ladder rungs | `distance_measures.h` | `DistanceLadderRung` inductive |
| 14 | Lens system geometry | `LensSystem` struct | - |
| 15 | MCMC chain state | `PE_MCMCChain` struct | - |
| 16 | Schechter LF parameters | `lss_schechter_lf()` | `SchechterLF` structure |
| 17 | Halo mass function | `lss_halo_mass_function()` | - |
| 18 | Growth index γ | `cosmo_growth_index_gamma()` | `growth_index_gamma_GR` |
| 19 | Dark energy EoS (w0, wa) | `CosmoParams.w` | `DarkEnergyEoS` structure |

## L2: Core Concepts

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Distance duality (Etherington) | `dm_etherington_test()`, `EtheringtonRelation` in Lean |
| 2 | Hubble diagram | `dm_hubble_diagram()`, `cosmo_distance_modulus()` |
| 3 | Standard candles (Cepheids, SNe Ia) | `dm_cepheid_*()`, `dm_snia_distance_modulus()` |
| 4 | Standard rulers (BAO) | `lss_bao_dv()`, `bao_sound_horizon` |
| 5 | Gravitational lensing (strong + weak) | `lens_einstein_radius_*()`, `lens_solve_sis()` |
| 6 | Galaxy bias | `lss_galaxy_bias_linear()`, `galaxy_bias` in Lean |
| 7 | K-correction | `dm_k_correction()` |
| 8 | Redshift-space distortions (Kaiser) | `lss_rsd_power_multipole()` |
| 9 | Sunyaev-Zel'dovich effect | `cmb_sz_compton_y()`, `cmb_sz_temperature_shift()` |
| 10 | Alcock-Paczynski test | `lss_alcock_paczynski_F()` |
| 11 | Convergence and shear | `lens_convergence()`, `lens_shear_components()` |

## L3: Mathematical Structures

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Gaussian quadrature (G7-K15) | `gauss_kronrod_15()` |
| 2 | Simpson integration | `cosmo_integral_simpson38()` |
| 3 | Adaptive quadrature | `cosmo_integral_adaptive()` |
| 4 | Fisher information matrix | `pe_fisher_matrix()` |
| 5 | Gauss-Jordan matrix inversion | inside `pe_fisher_matrix()` |
| 6 | Limber approximation | `lss_limber_Cl()` |
| 7 | Bessel functions (J0, J4) | `bessel_j0()`, `bessel_j4()` |
| 8 | Spherical harmonics (C_l) | `cmb_tt_power_spectrum()` |
| 9 | Lens potential (NFW convergence) | `lens_nfw_convergence()` |
| 10 | Continued fraction (incomplete gamma) | inside `lss_schechter_integrated()` |
| 11 | Top-hat window function | `window_tophat_k()` |

## L4: Fundamental Laws

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Friedmann equation E(z) | `cosmo_ez()`, `friedmann_E2` in Lean |
| 2 | Density evolution Ω(z) | `cosmo_omega_mz/lambdaz/kz()` |
| 3 | Etherington reciprocity | `dm_etherington_test()` + Lean theorem |
| 4 | Einstein deflection (GR) | `lens_deflection_point_mass()` |
| 5 | Growth factor ODE | `growth_ode_rhs()`, `growth_factor_integrate()` |
| 6 | Kaiser RSD formula | `lss_rsd_power_multipole()` |
| 7 | Sachs-Wolfe effect | `cmb_sachs_wolfe_amplitude()` |
| 8 | SZ spectral function g(x) | `cmb_sz_temperature_shift()` |
| 9 | Transfer function (BBKS) | `lss_transfer_function_bbks()` |
| 10 | Odd image number theorem (Burke 1981) | `LensImageCount` inductive in Lean |
| 11 | Acceleration condition q0 < 0 | `planck_accelerating_nat` theorem in Lean |

## L5: Computational Methods

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Adaptive Gauss-Kronrod quadrature | `cosmo_integral_adaptive()` |
| 2 | RK4 ODE integrator | `growth_rk4_step()` |
| 3 | MCMC Metropolis-Hastings | `pe_mcmc_metropolis_hastings()` |
| 4 | Gelman-Rubin convergence | `pe_gelman_rubin()` |
| 5 | Confidence intervals (sorting) | `pe_confidence_intervals()` |
| 6 | Linear regression (least squares) | `pe_linear_fit()` |
| 7 | Bisection root finding | `cosmo_acceleration_transition_z()` |
| 8 | Box-Muller Gaussian random | `rand_gaussian()` |
| 9 | LCG pseudo-random generator | `lcg_uniform()` |
| 10 | Schechter LF integration | `lss_schechter_integrated()` |

## L6: Canonical Systems

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Hubble diagram μ(z) | `cosmo_distance_modulus()`, Example 1 |
| 2 | Growth factor D(z) | `cosmo_growth_factor_D()` |
| 3 | Growth rate f(z) | `cosmo_growth_rate_f()` |
| 4 | Deceleration parameter q(z) | `cosmo_deceleration_parameter()` |
| 5 | Acceleration transition z_acc | `cosmo_acceleration_transition_z()` |
| 6 | Einstein ring/radius | `lens_einstein_radius_*()` |
| 7 | Lens equation (multiple images) | `lens_solve_sis()`, Example 2 |
| 8 | Schechter luminosity function | `lss_schechter_lf()` |
| 9 | BAO standard ruler | `lss_bao_dv()` |
| 10 | CMB acoustic peaks | `cmb_acoustic_peak_position()` |
| 11 | Halo mass function (Sheth-Tormen) | `lss_halo_mass_function()` |
| 12 | Correlation function xi(r) | `lss_correlation_function()` |

## L7: Applications

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Standard sirens (GW170817) | `dm_standard_siren_distance()` |
| 2 | SZ cluster surveys | `cmb_sz_y_integrated()`, `cmb_sz_compton_y()` |
| 3 | SN Ia survey forecasting | `pe_snia_survey_yield()` |
| 4 | BAO survey forecasting (DESI) | `pe_bao_forecast_error()` |
| 5 | Hubble tension quantification | `hubble_tension_x10` in Lean, Example 3 |
| 6 | Galaxy-galaxy lensing | `lens_galaxy_galaxy_shear()` |
| 7 | Cosmic shear correlation | `lens_shear_correlation_xiplus()` |
| 8 | MCMC parameter estimation | Example 3 (full SN Ia MCMC) |
| 9 | Fisher matrix forecasts (DETF FoM) | `pe_fisher_matrix()`, `pe_detf_fom()` |

## L8: Advanced Topics

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Modified gravity growth index γ | `cosmo_growth_index_gamma()`, Lean types |
| 2 | NFW profile lens model | `lens_nfw_convergence()` |
| 3 | Scale-dependent bias | `lss_galaxy_bias_scale_dependent()` |
| 4 | Eisenstein-Hu transfer function | `lss_transfer_function_eh()` |
| 5 | Phantom dark energy | `is_phantom`, `lcdm_not_phantom` in Lean |

## L9: Research Frontiers

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Hubble tension (early vs late universe) | Documented in Lean + Example 3 |
| 2 | Dark energy CPL parameterization (w0, wa) | `CosmoParams.w`, `DarkEnergyEoS` in Lean |
| 3 | Standard sirens (multi-messenger cosmology) | `dm_standard_siren_distance()` |
| 4 | S8 tension (sigma8-Omegam degeneracy) | Documented in `knowledge-graph.md` |
