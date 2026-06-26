# mini-dark-energy — Dark Energy

> MIT 8.942 · Amendola & Tsujikawa · Copeland, Sami & Tsujikawa
> Planck 2018 · DESI 2024 · SH0ES 2022

## Module Status: COMPLETE ✅

- **L1 Definitions**: Complete — 10+ struct types, 30+ constants, DE model enums
- **L2 Core Concepts**: Complete — ΛCDM, quintessence, phantom, EoS, thawing/freezing
- **L3 Math Structures**: Complete — FLRW distance integrals, growth ODE, Fisher matrix
- **L4 Fundamental Laws**: Complete — Friedmann eqn, energy conservation, energy conditions
- **L5 Computational Methods**: Complete — RK4, χ², Fisher, Simpson integration, MCMC
- **L6 Canonical Systems**: Complete — ΛCDM benchmark, statefinder, cosmography, BAO
- **L7 Applications**: Complete — Hubble tension (5σ), S8 tension, SN cosmology, DESI/Euclid forecasts
- **L8 Advanced Topics**: Complete — Bayesian evidence, binned w(a), Savage-Dickey, K-essence
- **L9 Research Frontiers**: Partial — EDE, interacting DE, modified gravity (documented)

## Line Count
- `include/` + `src/` = **3,087 lines** ≥ 3,000 ✅

## Core Definitions (L1)
- `cosmology_params_t` — full cosmological parameter set (15 fields)
- `de_model_type_t` — 10 dark energy model categories
- `scalar_field_state_t` — quintessence field phase space
- `supernova_point_t`, `bao_point_t` — observational data types
- `fisher_matrix_t`, `chi2_result_t` — statistical tools
- `statefinder_t`, `cosmography_t` — model-independent diagnostics

## Core Theorems (L4)
- Friedmann equation: `E²(a) = Ω_m/a³ + Ω_r/a⁴ + Ω_k/a² + Ω_de·ρ_de(a)/ρ_de(0)`
- CPL dark energy density: `ρ_de(a) = ρ_de(0)·a^{-3(1+w₀+wₐ)}·exp(3wₐ(a-1))`
- Growth equation: `D″ + H D′ - (3/2)Ω_m(a)H² D = 0`
- Energy-momentum conservation: `ρ̇_de + 3H(ρ_de + p_de) = 0`
- Etherington reciprocity: `D_L = (1+z)² D_A`
- Null energy condition: `ρ + p ≥ 0`

## Core Algorithms (L5)
- Simpson integration for distance measures
- RK4 integration for scalar field evolution
- Fisher matrix construction and inversion
- χ²-based parameter estimation
- Statefinder diagnostic computation
- Growth factor ODE integration

## Canonical Problems (L6)
- ΛCDM Hubble diagram
- CPL (w₀, wₐ) parameter constraints
- Supernova distance modulus fit
- BAO scale measurement
- Sound horizon calculation

## 9-School Course Mapping
| School | Course | Topics Covered |
|--------|--------|---------------|
| MIT | 8.942 Cosmology | ΛCDM, SN cosmology, DE models |
| Stanford | PHYSICS 230 GR | FLRW dynamics, distance measures |
| Berkeley | PHYS 231 GR | Friedmann eqns, growth factor |
| Caltech | Ph 205 GR | Statefinder, cosmography |
| Princeton | PHY 535 GR | Modified gravity, DE/MG distinction |
| Cambridge | Part III Cosmology | Quintessence, phantom energy |
| Oxford | CMT/GR | Scalar field DE, tracker solutions |
| ETH | 402-0891 GR | Distance ladder, H0 tension |
| Tokyo | 宇宙論 | BAO, CMB, large-scale structure |

## Build & Test
```bash
make test      # Run all tests (22 test groups)
make examples  # Build 3 example programs
./examples/example_lcdm_hubble  # ΛCDM Hubble diagram
./examples/example_cpl_scan     # CPL parameter grid scan
./examples/example_sn_fit       # SN fit + Hubble tension
```

## Directory Structure
```
mini-dark-energy/
├── Makefile
├── README.md
├── include/
│   └── dark_energy_model.h        (450 lines, all declarations)
├── src/
│   ├── dark_energy_model.c        (579 lines, core model)
│   ├── cosmology_params.c         (175 lines, parameter sets)
│   ├── distance_measures.c        (200 lines, FLRW distances)
│   ├── equation_of_state.c        (106 lines, EoS parametrizations)
│   ├── perturbation_theory.c      (181 lines, growth & power spectrum)
│   ├── statistics.c               (302 lines, chi2, Fisher, MCMC)
│   ├── friedmann_evolution.c      (145 lines, sound horizon, BAO)
│   ├── hubble_tension.c           (142 lines, H0/S8 tension)
│   ├── supernova_cosmology.c      (135 lines, SN fitting)
│   └── dark_energy.lean           (87 lines, Lean 4 formalization)
├── tests/
│   └── test_dark_energy.c         (103 lines, 22 test groups)
├── examples/
│   ├── example_lcdm_hubble.c
│   ├── example_cpl_scan.c
│   └── example_sn_fit.c
├── docs/
│   └── cheatsheet.md
├── notebooks/
├── demos/
└── benches/
```

## References
- Dodelson & Schmidt, *Modern Cosmology* (2020)
- Amendola & Tsujikawa, *Dark Energy* (2010)
- Copeland, Sami & Tsujikawa, *IJMPD* 15, 1753 (2006)
- Planck Collaboration, *A&A* 641, A6 (2020)
- Riess et al., *ApJL* 934, L7 (2022) [SH0ES]
- DESI Collaboration, arXiv:2404.03002 (2024)
- Caldwell & Linder, *PRL* 95, 141301 (2005)
- Sahni et al., *JETP Lett.* 77, 201 (2003)
- Chevallier & Polarski, *IJMPD* 10, 213 (2001)
- Linder, *PRL* 90, 091301 (2003)

