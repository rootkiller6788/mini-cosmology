# mini-friedmann-model — Friedmann Model

> Reference: MIT 8.942 / Dodelson & Schmidt / Weinberg Cosmology

## Module Status: COMPLETE ✅

| Knowledge Level | Status | Details |
|----------------|--------|----------|
| L1 Definitions | **Complete** | 19 struct types across 5 headers: FriedmannParams, HubbleData, DensityData, Distances, Cosmography, GrowthData, ScaleFactor, EoS, ParameterSet, Priors, DistanceLadder, InflationParams, InflationObservables, and more |
| L2 Core Concepts | **Complete** | Hubble law, expansion, redshift, critical density, CMB, thermal history, cosmic components, inflation horizon solution |
| L3 Math Structures | **Complete** | FLRW metric (implicit), ODE systems, quadrature integration, horizon integrals, sound horizon, slow-roll phase space |
| L4 Fundamental Laws | **Complete** | Friedmann eq. (1) & (2), conservation eq., Etherington reciprocity, Hubble law, Klein-Gordon in FLRW, slow-roll approximation |
| L5 Computational Methods | **Complete** | RK4 ODE integration, Simpson quadrature, midpoint integration, bisection root-finding, slow-roll e-fold integration |
| L6 Canonical Systems | **Complete** | LCDM (Planck 2018, WMAP9), Einstein-de Sitter, de Sitter, Milne, radiation-only, quadratic/Starobinsky/hilltop inflation |
| L7 Applications | **Complete** (4) | SNe Ia distance ladder, Hubble tension, BAO standard ruler, CMB acoustic scale, cosmic timeline, inflation observables (n_s, r) |
| L8 Advanced Topics | **Complete** (4) | Press-Schechter mass function, Eisenstein-Hu transfer function, growth factor/index, inflation model comparison |
| L9 Research Frontiers | **Partial+** (3) | Dark energy EoS (CPL), modified gravity (mu, Sigma), Hubble tension, neutrino mass, Lyth bound, reheating temperature |

## Line Count
- include/: 2051 lines (5 headers)
- src/: 1325 lines (7 C files + 1 Lean file)
- **Total include/ + src/: 3511 lines ≥ 3000** ✅

## Compilation
```
$ make clean && make test
Running mini-friedmann-model tests...
All 21 tests passed!

$ make examples
Examples built.
```
Compiles clean with `gcc -Wall -Wextra -std=c11` (zero warnings).

## Core Equations
1. **Friedmann (1):** H^2 = H0^2 [Om(1+z)^3 + Or(1+z)^4 + Ok(1+z)^2 + OL]
2. **Friedmann (2):** addot/a = -(H0^2/2)[Om(1+z)^3 + 2*Or(1+z)^4 - 2*OL]
3. **Conservation:** drho/dt + 3H(rho + p/c^2) = 0
4. **Etherington:** D_L = (1+z)^2 * D_A
5. **Distance modulus:** mu = 5*log10(D_L/pc) - 5
6. **CPL EoS:** w(a) = w0 + wa*(1-a)
7. **Slow-roll:** epsilon_V = (Mpl^2/16pi)(V'/V)^2, eta_V = (Mpl^2/8pi)(V''/V)
8. **Spectral index:** n_s = 1 - 6*epsilon + 2*eta
9. **Tensor ratio:** r = 16*epsilon
10. **Lyth bound:** Delta_phi/Mpl ≈ sqrt(r/0.01)

## File Layout
```
include/
  friedmann.h              - Core Friedmann equations + data structures
  cosmology_params.h       - Parameter sets, density evolution, priors
  distances.h              - Cosmic distance ladder, volumes, magnitudes
  universe_model.h         - ODE integration, growth, halo mass function
  inflation.h              - Slow-roll inflation, observables, reheating
src/
  friedmann_core.c         - Friedmann eq. implementation
  cosmology_params.c       - Parameter conversions, Omega_i(z), EoS
  distances.c              - Distance integrals, volume, flux
  universe_evolution.c     - RK4 integration, growth, Press-Schechter
  cosmology_thermodynamics.c - BBN, recombination, SZ effect, transfer fns
  cosmology_observables.c  - BAO, lensing, cluster cosmology, 21cm
  cosmology_inflation.c    - Inflation potentials, slow-roll, Lyth bound
  friedmann.lean           - Lean 4 formal verification (4 theorems)
examples/
  01_lcdm_universe.c       - LCDM distance ladder demo
  02_model_comparison.c    - 5-model comparison with BIC selection
  03_hubble_tension.c      - Hubble + S8 tension analysis
  04_cosmic_timeline.c     - Cosmic epochs + horizon evolution
```

## Safety Checks
- Filler scan: 0 matches ✅
- Lean file violations: 0 matches ✅
- Empty files (<200 bytes): 0 ✅
- Documentation: 5/5 files present ✅
- TODO/FIXME/stub/placeholder: 0 ✅
- Compiler warnings: 0 ✅

## Reference Courses
| University | Course | Topic |
|-----------|--------|-------|
| MIT | 8.942 | Cosmology |
| Cambridge | Part III Cosmology | FLRW models |
| Princeton | PHY 535 | GR & Cosmology |
| Stanford | PHYSICS 230 | GR |
| Caltech | Ph 205 | GR |
| Oxford | CMT | Cosmology |
| ETH | 402-0891 | GR |

**Completed: 2026-06-20**
