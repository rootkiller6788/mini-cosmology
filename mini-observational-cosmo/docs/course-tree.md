# Course Tree - mini-observational-cosmo

## Prerequisites

This module depends on knowledge from:

```
mini-general-relativity
  └── FRW metric, geodesics, null geodesics (distance definitions)
  └── Einstein field equations → Friedmann equations
  └── Gravitational lensing (Schwarzschild metric limit)

mini-classical-mechanics
  └── Phase space, Liouville theorem → Etherington reciprocity
  └── Virial theorem → Tully-Fisher, halo model

mini-thermodynamics-statphys
  └── Blackbody radiation → CMB
  └── Boltzmann equation → CMB anisotropies
  └── Saha equation → recombination

mini-quantum-field-theory
  └── Thomson scattering → CMB polarization, SZ effect
  └── Primordial perturbations → P(k)

mini-computational-physics
  └── Numerical integration (quadrature)
  └── ODE solvers (RK4)
  └── MCMC sampling
  └── Fisher matrix analysis

mini-particle-physics
  └── Neutrino physics → N_eff, neutrino mass
  └── Dark matter candidates → structure formation
  └── Baryogenesis → baryon-to-photon ratio

mini-nuclear-physics
  └── Big Bang Nucleosynthesis → Ωb constraint
```

## Internal Dependency Graph

```
cosmology.h/.c (core: Friedmann, distances, growth)
  ├── distance_measures.h/.c (distance ladder, horizons)
  │   └── cosmology.h
  ├── lensing.h/.c (strong + weak lensing)
  │   └── cosmology.h
  ├── large_scale_structure.h/.c (P(k), BAO, bias)
  │   └── cosmology.h
  ├── cmb_sz.h/.c (CMB, SZ effect)
  │   ├── cosmology.h
  │   └── large_scale_structure.h
  └── parameter_estimation.h/.c (MCMC, Fisher, forecasts)
      ├── cosmology.h
      └── large_scale_structure.h
```

## Learning Path

1. **cosmology.c** → Friedmann equation, distance measures (~800 lines)
2. **distance_measures.c** → Distance ladder, K-correction, horizons (~420 lines)
3. **lensing.c** → Einstein radius, SIS, NFW, shear (~550 lines)
4. **large_scale_structure.c** → P(k), BAO, bias, Schechter LF (~590 lines)
5. **cmb_sz.c** → CMB physics, SZ effect, reionization (~390 lines)
6. **parameter_estimation.c** → MCMC, Fisher, survey forecasts (~590 lines)
