# Knowledge Graph — mini-large-scale-structure

## L1: Definitions (Complete ✅)

| Concept | C Implementation |
|---------|-----------------|
| Cosmological Parameters | CosmologicalParameters struct in lss_core.h |
| Hubble Expansion Rate E(a) | lss_efunc() |
| Matter Power Spectrum P(k) | lss_power_spectrum() |
| Transfer Function T(k) | lss_transfer_BBKS(), lss_transfer_EH98() |
| Growth Factor D(a) | lss_growth_factor_D() |
| Mass Variance sigma(M) | lss_sigma_M() |
| Correlation Function xi(r) | lss_correlation_xi() |
| Halo Mass Function dn/dM | lss_mass_function_PS(), lss_mass_function_ST() |
| Halo Bias b(M) | lss_bias_PS(), lss_bias_ST() |
| Redshift-Space Distortion | lss_rsd_power_spectrum() |
| Spectral Moments sigma_j | lss_spectral_moment() |
| Peak Number Density N_pk(nu) | lss_peak_density() |
| Sound Horizon r_drag | lss_sound_horizon_drag() |
| Comoving Distance chi(z) | lss_comoving_distance() |
| Critical Overdensity delta_c | delta_crit() |
| First-Crossing Distribution f(S) | lss_first_crossing_const() |

## L2: Core Concepts (Complete ✅)

| Concept | Implementation |
|---------|---------------|
| Linear Perturbation Theory | Growth factor ODE, D(a) computation |
| Hierarchical Structure Formation | sigma(M) decreasing with M |
| Press-Schechter Formalism | lss_mass_function_PS() with excursion set |
| Peak-Background Split | lss_bias_PS() derivation |
| Kaiser Effect | lss_rsd_power_spectrum() and multipoles |
| Gaussian Random Fields | Spectral moments, peak statistics |
| Halo Model | HOD framework (lss_hod_Ncen, lss_hod_Nsat) |
| Spherical Collapse | delta_c = 1.686, lss_virial_overdensity() |

## L3: Mathematical Structures (Complete ✅)

| Structure | Implementation |
|-----------|---------------|
| Fourier Transform P(k) ↔ xi(r) | lss_correlation_xi() |
| Gaussian Random Field Statistics | Spectral moments sigma_0, sigma_1, sigma_2 |
| Excursion Set Theory | First-crossing distributions |
| Top-Hat Filtering | lss_tophat_window() |
| BBKS Peak Theory | lss_peak_density(), lss_bbks_Rstar() |
| Limber Equation | lss_angular_correlation() |
| Friedmann Background | lss_efunc(), Omega_m(a) evolution |
| NFW Profile | lss_nfw_rho_s(), concentration-mass |

## L4: Fundamental Laws (Complete ✅)

| Law/Theorem | Implementation |
|-------------|---------------|
| Friedmann Equation | lss_efunc() |
| Linear Growth Equation | lss_growth_factor_D() (Heath integral) |
| Press-Schechter Theorem | lss_mass_function_PS() |
| Kaiser RSD Formula | lss_rsd_monopole(), lss_rsd_quadrupole() |
| Spherical Collapse delta_c | delta_crit(), lss_virial_overdensity() |
| BBKS Peak Density Formula | lss_peak_density(), lss_peak_density_asymptotic() |
| Perturbative Skewness S3 | lss_skewness_S3() = 34/7 + gamma_1 |
| Perturbative Kurtosis S4 | lss_kurtosis_S4() |

## L5: Computational Methods (Complete ✅)

| Method | Implementation |
|--------|---------------|
| Simpson Integration (fixed) | lss_integrate_simpson_fixed() |
| Simpson Integration (adaptive) | lss_integrate_simpson_adaptive() |
| Romberg Integration | lss_integrate_romberg() |
| Log-Spaced Integration | lss_integrate_log_simpson() |
| Cubic Spline Interpolation | lss_spline_init(), lss_spline_eval() |
| Bisection Root-Finding | lss_root_bisection() |
| RK4 ODE Integration | lss_rk4_step(), lss_rk4_adaptive() |
| Special Functions (erf, erfc, I0) | lss_erf(), lss_erfc(), lss_bessel_i0() |

## L6: Canonical Systems (Complete ✅)

| System | Example |
|--------|---------|
| LCDM Power Spectrum | example_power_spectrum.c |
| Press-Schechter Mass Function | example_halo_mass_function.c |
| RSD Multipoles | example_rsd_bao.c |
| BAO Standard Ruler | example_rsd_bao.c |
| Peak Number Density | example_lss_statistics.c |
| Two-Point Correlation | lss_correlation_xi() |
| Spherical Collapse | delta_c, virial overdensity |

## L7: Applications (Partial+ ✅ — 6 applications)

| Application | Implementation |
|-------------|---------------|
| Cosmological Parameter Dependence | All functions parameterized by CosmologicalParameters |
| Galaxy Clustering (HOD) | lss_effective_bias(), lss_hod_Ncen(), lss_hod_Nsat() |
| BAO Distance Constraints | lss_bao_measurement_full(), BAOMeasurement |
| Cluster Counts | example_halo_mass_function.c: n(>M) integral |
| Redshift Survey Mock | RSD multipoles with nonlinear damping |
| AP Geometric Test | lss_alcock_paczynski_F(), lss_ap_distortion() |
| Angular Clustering | lss_angular_correlation() |

## L8: Advanced Topics (Partial+ ✅ — 6 topics)

| Topic | Implementation |
|-------|---------------|
| Nonlinear RSD (Gaussian dispersion) | lss_rsd_dispersion_model() |
| Nonlinear RSD (Lorentzian) | lss_rsd_lorentzian_model() |
| Excursion Set with Moving Barrier | lss_first_crossing_moving() |
| Ellipsoidal Collapse (Sheth-Tormen) | lss_mass_function_ST(), lss_bias_ST() |
| Lognormal Density Model | lss_lognormal_sigma() |
| Growth Index (Modified Gravity) | lss_growth_index(), lss_growth_factor_gamma() |
| Tinker+ N-body Mass Function | lss_mass_function_Tinker() |
| Tinker+ N-body Bias | lss_bias_Tinker() |

## L9: Research Frontiers (Partial ✅ — documented)

| Topic | Status |
|-------|--------|
| Beyond-LCDM Cosmology | Parameterized via w, gamma (growth index) |
| Neutrino Mass Effects | Transfer function with massive neutrinos |
| Primordial Non-Gaussianity | lss_skewness_S3(), lss_kurtosis_S4() |
| Modified Gravity | Growth index gamma parameterization |
