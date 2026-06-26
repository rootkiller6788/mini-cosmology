# mini-inflation — Cosmic Inflation Physics

> References: Baumann "Inflation and String Theory" (2015), Liddle & Lyth (2000),
> Dodelson & Schmidt "Modern Cosmology" (2020), Planck 2018 (A&A 641, A10)

## Module Status: COMPLETE ✅

- **L1-L8: Complete**
- **L9: Partial** (eternal inflation, Gauss-Bonnet, squeezing; 4/6 topics)
- **include/ + src/: 4,491 lines** (≥3,000 ✓)
- **Tests: 65 passed, 0 failed**
- **Examples: 4 end-to-end runnable**

---

## Knowledge Coverage Summary

| Level | Name | Status | Key Items |
|-------|------|--------|-----------|
| **L1** | Definitions | ✅ Complete | 12 structs/typedefs (CosmoConstants, InflationState, InflatonPotential, PowerSpectrum, CMBConstraints) |
| **L2** | Core Concepts | ✅ Complete | Slow-roll ε/η, e-folds, horizon problem, P_R/P_T, n_s, r, consistency relation |
| **L3** | Math Structures | ✅ Complete | Mukhanov-Sasaki, Bunch-Davies, Hankel index, Hamilton-Jacobi, phase attractor |
| **L4** | Fundamental Laws | ✅ Complete | Friedmann I/II, Klein-Gordon, acceleration condition, HJ formalism |
| **L5** | Computational | ✅ Complete | RK4, Simpson's rule, bisection, Newton's method, Euler-Maruyama |
| **L6** | Canonical Systems | ✅ Complete | 10 potentials: quadratic, quartic, Starobinsky, hilltop, natural, α-attractor, DBI, monodromy, Higgs, GB |
| **L7** | Applications | ✅ Complete | Planck 2018, BK18, CMB-S4, n_s-r plane, GW predictions, reheating-CMB |
| **L8** | Advanced Topics | ✅ Complete | DBI, non-Gaussianity (local/equilateral/orthogonal), preheating, isocurvature, stochastic inflation |
| **L9** | Research Frontiers | ⚠️ Partial | Eternal inflation, GB coupling, quantum-to-classical, squeezing entropy |

**Score: 17/18**

---

## Core Definitions (L1)

| Struct | Description |
|--------|-------------|
| `CosmoConstants` | Planck 2018 cosmological parameters |
| `InflationState` | Complete inflaton background state (φ, φ̇, H, a, ε, η, N, ρ, p, w) |
| `InflatonPotential` | Potential function family with V, V', V'', V''' |
| `PowerSpectrum` | Primordial scalar + tensor power spectrum parameters |
| `CMBConstraints` | Observational bounds from Planck/BK/CMB-S4 |
| `PotentialType` | Enum of 13 supported inflation models |

## Core Theorems & Formulas (L4)

| Theorem | Formula | Code |
|---------|---------|------|
| Slow-roll ε | ε_V = (M_pl²/2)(V'/V)² | `slow_roll_epsilon()` |
| Slow-roll η | η_V = M_pl² V''/V | `slow_roll_eta()` |
| Spectral index | n_s - 1 = -6ε + 2η | `spectral_index_ns()` |
| Tensor ratio | r = 16ε | `tensor_to_scalar_ratio()` |
| Consistency | r = -8 n_T | `consistency_relation_residual()` |
| E-folds (SR) | N = (1/M_pl²) ∫ V/V' dφ | `e_folds_slow_roll()` |
| Friedmann I | H² = ρ/(3M_pl²) | `friedmann_hubble()` |
| Klein-Gordon | φ̈ + 3Hφ̇ + V' = 0 | `klein_gordon_acceleration()` |
| Scalar amplitude | P_R = V/(24π²M_pl⁴ε) | `scalar_amplitude()` |
| Tensor amplitude | P_T = 2V/(3π²M_pl⁴) | `tensor_amplitude()` |
| Running | α_s = -16εη + 24ε² + 2ξ² | `running_spectral_index()` |
| Maldacena f_NL | f_NL^local = 5(1-n_s)/12 | `fNL_local()` |

## Core Algorithms (L5)

| Algorithm | Function | Method |
|-----------|----------|--------|
| Inflaton background evolution | `inflaton_rk4_step()` | RK4 (4th order) |
| E-fold integral | `e_folds_slow_roll()` | Composite Simpson |
| End-of-inflation field | `end_of_inflation_field()` | Bisection |
| Full background integration | `integrate_inflation_to_end()` | Adaptive RK4 |
| N_* from n_s | `infer_N_star_from_ns()` | Newton's method |
| n_s-r trajectory | `compute_ns_r_trajectory()` | Bisection + SR |
| Stochastic Langevin | `stochastic_euler_step()` | Euler-Maruyama |

## Canonical Systems (L6)

| # | Model | V(φ) | Status |
|---|-------|------|--------|
| 1 | Quadratic | ½m²φ² | Ruled out (high r) |
| 2 | Quartic | λφ⁴/4 | Ruled out (very high r) |
| 3 | Starobinsky R² | Λ⁴(1-e^{-√(2/3)φ})² | Best fit to Planck |
| 4 | Hilltop | Λ⁴(1-(φ/μ)^p) | Small-field, low r |
| 5 | Natural | Λ⁴(1+cos(φ/f)) | Tension with WGC |
| 6 | α-Attractor T | Λ⁴tanh²(φ/√(6α)) | Universal attractor |
| 7 | DBI | Λ⁴/(1+(φ/μ)⁴) | Large f_NL |
| 8 | Axion Monodromy | μ³φ + Λ⁴cos(φ/f) | Oscillatory P_R |
| 9 | Higgs | λφ⁴/(4(1+ξφ²)²) | SM inflaton candidate |
| 10 | Gauss-Bonnet | V₀e^{-λφ} | Modified gravity |

## Nine-School Curriculum Mapping

| School | Course(s) | Coverage |
|--------|-----------|----------|
| **MIT** | 8.942, 8.962 | Slow-roll, perturbations, CMB |
| **Stanford** | PHYSICS 362, 364 | Inflation paradigm, CMB physics |
| **Berkeley** | PHYS 229, 231 | Inflation theory, background dynamics |
| **Caltech** | Ph 236, 237 | de Sitter, primordial fluctuations |
| **Princeton** | PHY 521, 523 | Perturbations, CMB analysis |
| **Cambridge** | Part III Cosmology | Model zoo, reheating |
| **Oxford** | CMT Cosmology | Quantum fluctuations, eternal |
| **ETH** | 402-0394, 402-0396 | Slow-roll formalism, n_s-r plane |
| **Tokyo** | Cosmology I/II | Full L1-L8 coverage |

## Directory Structure

```
mini-inflation/
├── README.md                     ← This file
├── Makefile                      ← make test → 65/65 pass
├── include/
│   ├── inflation.h               ← Core types, slow-roll, e-folds, dynamics (564 lines)
│   ├── inflation_potentials.h    ← 10 potential models (255 lines)
│   ├── inflation_perturbations.h ← P_R, P_T, n_s, r, f_NL (369 lines)
│   └── inflation_observables.h   ← CMB constraints, reheating (320 lines)
├── src/
│   ├── inflation_core.c          ← Slow-roll, e-folds, Friedmann, RK4 (457 lines)
│   ├── inflation_potentials.c    ← 10 potential models (671 lines)
│   ├── inflation_perturbations.c ← Power spectra, indices, f_NL (271 lines)
│   ├── inflation_observables.c   ← Planck/BK/CMB-S4, n_s-r, GW (313 lines)
│   ├── inflation_dynamics.c      ← Phase portrait, HJ, eternal (466 lines)
│   ├── inflation_reheating.c     ← Decay, preheating, thermal (416 lines)
│   └── inflation_quantum.c       ← Mode functions, stochastic (393 lines)
├── tests/
│   └── test_inflation.c          ← 65 assertions, 12 test groups
├── examples/
│   ├── example_slowroll.c        ← Model predictions (n_s, r) vs Planck
│   ├── example_cmb.c             ← n_s-r trajectory, χ² analysis
│   ├── example_potential.c       ← Potential catalog, shape analysis
│   └── example_reheating.c       ← Reheating, preheating, thermalization
├── docs/
│   ├── knowledge-graph.md        ← L1-L9 knowledge map
│   ├── coverage-report.md        ← Per-level coverage assessment
│   ├── gap-report.md             ← Remaining gaps (L9 partial)
│   ├── course-alignment.md       ← 9-school curriculum mapping
│   ├── course-tree.md            ← Dependency graph
│   └── cheatsheet.md             ← Python quick reference (legacy)
├── notebooks/                    ← Reserved for Jupyter
├── demos/                        ← Reserved for visualization
└── benches/                      ← Reserved for benchmarks
```

## Quick Start

```bash
# Build and test
make clean && make test

# Run all examples
make examples

# Line count
make lines        # → 4491 lines

# Safety audit
make audit        # → 0 filler patterns
```

## Observational Status (Planck 2018 + BK18)

| Model | n_s (N=55) | r (N=55) | Planck? | BK18? |
|-------|-----------|----------|---------|-------|
| Quadratic | 0.963 | 0.145 | NO (r) | NO |
| Quartic | 0.946 | 0.291 | NO (r) | NO |
| Starobinsky | 0.965 | 0.0035 | YES | YES |
| α-attractor α=1 | 0.965 | 0.0038 | YES | YES |
| α-attractor α=0.1 | 0.963 | 0.0004 | YES | YES |
| Natural f=10 | — | — | NO | NO |

## References

- Baumann, D. "Inflation and String Theory" (2015)
- Liddle, A.R. & Lyth, D.H. "Cosmological Inflation and Large-Scale Structure" (2000)
- Dodelson, S. & Schmidt, F. "Modern Cosmology" (2020)
- Planck Collaboration, A&A 641, A10 (2020) — "Planck 2018 Results X: Constraints on Inflation"
- BICEP/Keck Collaboration, PRL 127, 151301 (2021)
- Starobinsky, A.A., Phys. Lett. B 91, 99 (1980)
- Linde, A.D., Phys. Lett. B 129, 177 (1983)
- Maldacena, J., JHEP 0305, 013 (2003)
- Kofman, L., Linde, A. & Starobinsky, A.A., PRD 56, 3258 (1997)


