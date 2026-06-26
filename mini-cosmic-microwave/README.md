# mini-cosmic-microwave — CMB 细节物理

> 参考 MIT 8.942 / Dodelson & Schmidt (2020) / Sunyaev-Zeldovich

## Module Status: COMPLETE ✅

- **include/ + src/ 总行数**: 3003 lines ≥ 3000 ✅
- **编译**: `make all` passes, `make test` passes (8/8 tests) ✅
- **L1-L6**: Complete
- **L7**: Partial (3 applications: CMB spectrum, SZ effect, recombination history)
- **L8**: Partial (4 advanced topics: relativistic SZ, delensing, quadratic estimators, birefringence)
- **L9**: Partial (documented in knowledge-graph.md)

## Knowledge Coverage Summary

| Level | Name | Status | Key Implementations |
|-------|------|--------|---------------------|
| L1 | Definitions | Complete | 20+ structs across 7 headers |
| L2 | Core Concepts | Complete | BB radiation, SZ effect, recombination, anisotropy, polarization, lensing |
| L3 | Math Structures | Complete | Planck fn, spherical harmonics, Legendre polys, power spectrum |
| L4 | Fundamental Laws | Complete | Planck, Stefan-Boltzmann, Wien, Saha, Kompaneets, Thomson |
| L5 | Computational Methods | Complete | Adaptive Simpson, LM fitting, Limber integration, peak finding |
| L6 | Canonical Systems | Complete | CMB T0, acoustic peaks, Silk damping, tSZ null, lensing deflection |
| L7 | Applications | Partial | 3 end-to-end examples |
| L8 | Advanced Topics | Partial | Relativistic SZ, delensing, quadratic estimators |
| L9 | Research Frontiers | Partial | Documented: primordial B-modes, 21cm, next-gen experiments |

## Core Definitions

### Data Structures (L1)
- `CMBBlackbody` — Photon gas thermodynamic state (T, u, n, s, P)
- `CMBThermodynamicHistory` — Thermal evolution T(z) = T0*(1+z)
- `CMBAngularPowerSpectrum` — C_l^TT spectrum with acoustic peaks
- `CMBSZCluster` / `CMBSZSignal` — Galaxy cluster SZ parameters
- `CMBRecombinationHistory` — Ionization fraction X_e(z)
- `CMBStokesParameters` / `CMBEPolarization` / `CMBBPolarization` — Polarization
- `CMBLensingPotential` / `CMBLensingConvergence` — Gravitational lensing

### Core Functions (L3-L6)

| Function | Description | Level |
|----------|-------------|-------|
| `cmb_spectral_radiance_nu()` | Planck B_nu spectrum | L3 |
| `cmb_energy_density()` | Stefan-Boltzmann u = aT^4 | L4 |
| `cmb_photon_number_density()` | Photon density n_gamma | L4 |
| `cmb_wien_peak_frequency()` | Wien displacement nu_max | L4 |
| `cmb_spectral_distortion_func()` | g(x) for tSZ/Compton-y | L3 |
| `cmb_band_averaged_radiance()` | Bandpass-integrated Planck | L5 |
| `cmb_adaptive_simpson()` | Adaptive numerical quadrature | L5 |
| `cmb_blackbody_init()` | CMB state at T0=2.7255K | L6 |
| `cmb_thermal_history()` | Full thermodynamic history | L6 |
| `cmb_sz_thermal_delta_T()` | tSZ temperature signal | L6 |
| `cmb_sz_kinetic_delta_T()` | kSZ temperature signal | L6 |
| `cmb_legendre_polynomial()` | Legendre polynomials P_l(x) | L3 |
| `cmb_spherical_harmonic()` | Y_lm spherical harmonics | L3 |
| `cmb_power_spectrum_TT()` | C_l^TT computation | L6 |
| `cmb_sound_horizon_at_recombination()` | Sound horizon r_s | L4 |
| `cmb_peebles_recombination()` | Peebles recombination | L4 |
| `cmb_saha_equation()` | Saha ionization equation | L4 |
| `cmb_C_l_EE_compute()` | EE polarization spectrum | L6 |
| `cmb_C_l_BB_primordial()` | Primordial B-mode spectrum | L6 |
| `cmb_thomson_cross_section()` | Thomson sigma_T | L4 |
| `cmb_lensing_potential_spectrum()` | C_l^{phi phi} spectrum | L6 |
| `cmb_lensing_deflection_rms()` | RMS deflection angle | L6 |

## File Structure

```
mini-cosmic-microwave/
├── Makefile              # make all / make test / make examples
├── README.md             # This file (COMPLETE)
├── include/
│   ├── cmb_blackbody.h   # Planck law, thermodynamics (153 lines)
│   ├── cmb_anisotropy.h  # Temperature fluctuations (131 lines)
│   ├── cmb_sz_effect.h   # Sunyaev-Zeldovich effect (81 lines)
│   ├── cmb_recombination.h # Recombination history (89 lines)
│   ├── cmb_polarization.h # E/B modes (82 lines)
│   ├── cmb_scattering.h  # Thomson/Compton scattering (72 lines)
│   └── cmb_lensing.h     # CMB lensing (76 lines)
├── src/
│   ├── cmb_blackbody.c   # Blackbody implementation (413 lines)
│   ├── cmb_anisotropy.c  # Anisotropy implementation (430 lines)
│   ├── cmb_sz_effect.c   # SZ effect implementation (276 lines)
│   ├── cmb_recombination.c # Recombination implementation (285 lines)
│   ├── cmb_polarization.c # Polarization implementation (304 lines)
│   ├── cmb_scattering.c  # Scattering implementation (224 lines)
│   └── cmb_lensing.c     # Lensing implementation (385 lines)
├── tests/
│   └── test_blackbody.c  # 8 physics asserts (all pass)
├── examples/
│   ├── example_cmb_spectrum.c    # CMB blackbody spectrum demo
│   ├── example_sz_effect.c       # SZ effect frequency scan
│   └── example_recombination.c  # Recombination history demo
├── docs/
│   ├── knowledge-graph.md  # L1-L9 knowledge coverage map
│   ├── coverage-report.md  # Coverage assessment (COMPLETE)
│   ├── gap-report.md       # Remaining gaps/priorities
│   ├── course-alignment.md # 9-school course mapping
│   └── course-tree.md      # Prerequisites and dependencies
├── demos/                  # Visualization directory
└── benches/                # Performance benchmarks
```

## 参考教材

- Dodelson & Schmidt (2020) "Modern Cosmology" — primary reference
- Peebles "Principles of Physical Cosmology" — CMB theory
- Sunyaev & Zeldovich (1970, 1972, 1980) — SZ effect
- Hu & Dodelson (2002) ARAA — CMB anisotropy review
- Planck Collaboration (2018, 2020) — observational constraints
- COBE-FIRAS (Mather+1994, Fixsen+1996) — CMB blackbody spectrum

## 九校课程对标

| 学校 | 课程 | 相关主题 |
|------|------|---------|
| MIT | 8.942 Cosmology | CMB theory, anisotropy |
| Stanford | PHYSICS 360 | CMB data analysis |
| Berkeley | PHYS 231 | GR + Cosmology |
| Caltech | Ph 205 | CMB physics |
| Princeton | PHY 535 | CMB theory |
| Cambridge | Part III Cosmology | CMB + SZ effect |
| Oxford | CMT Graduate | CMB analysis |
| ETH | 402-0891 | CMB lensing |
| 东京大学 | 宇宙论 | CMB foregrounds |
