# Course Tree — mini-inflation

## Prerequisite Dependency Graph

```
Classical Mechanics (0.mini-classical-mechanics)
  └─ Lagrangian/Hamiltonian formalism
      └─ Scalar field theory basics
          └─ General Relativity (13.mini-general-relativity)
              ├─ FLRW metric
              ├─ Friedmann equations
              └─ Einstein-Hilbert action
                  └─ mini-inflation ← THIS MODULE
                      ├─ Cosmology basics (12.mini-cosmology)
                      │   ├─ FLRW dynamics
                      │   ├─ Horizon/flatness problems
                      │   └─ Thermal history
                      ├─ Quantum Field Theory (14.mini-quantum-field-theory)
                      │   ├─ Scalar field quantization
                      │   ├─ Vacuum fluctuations
                      │   └─ Mode functions
                      └─ Computational Physics (17.mini-computational-physics)
                          ├─ ODE integration (RK4)
                          ├─ Numerical integration (Simpson)
                          └─ Root finding (bisection)
```

## Internal Dependency Graph

```
inflation.h (core definitions)
├── inflation_potentials.h (potential models)
│   └── inflation_potentials.c
├── inflation_perturbations.h (power spectra)
│   ├── inflation_perturbations.c
│   └── inflation_observables.h (CMB constraints)
│       └── inflation_observables.c
├── inflation_core.c (slow-roll, e-folds, dynamics)
├── inflation_dynamics.c (phase space, HJ formalism)
├── inflation_reheating.c (decay, preheating)
└── inflation_quantum.c (mode functions, stochastic)

tests/test_inflation.c ← all modules
examples/example_slowroll.c ← potentials + core + perturbations + observables
examples/example_cmb.c ← core + potentials + perturbations + observables
examples/example_potential.c ← potentials + core
examples/example_reheating.c ← observables + reheating
```

## Knowledge Progression (L1→L9)

```
L1 (Definitions)
  → L2 (Core Concepts: slow-roll, horizon, perturbations)
    → L3 (Math Structures: MS equation, mode functions, HJ)
      → L4 (Fundamental Laws: Friedmann, KG, acceleration)
        → L5 (Computational: RK4, Simpson, bisection, Newton)
          → L6 (Canonical Systems: 10 potential models)
            → L7 (Applications: Planck, BK, CMB-S4, GW)
              → L8 (Advanced: DBI, non-Gaussianity, preheating)
                → L9 (Research: eternal inflation, GB coupling, squeezing)
```

## Recommended Study Path

1. **Start**: `include/inflation.h` — understand the data types
2. **Core**: `src/inflation_core.c` — slow-roll parameters and e-folds
3. **Potentials**: `src/inflation_potentials.c` — explore model zoo
4. **Observables**: `src/inflation_perturbations.c` — connect to CMB
5. **Run**: `examples/example_slowroll.c` — see model predictions
6. **Constraints**: `examples/example_cmb.c` — test against data
7. **Advanced**: `src/inflation_reheating.c`, `src/inflation_quantum.c`
8. **Frontier**: `src/inflation_dynamics.c` (HJ, eternal)
