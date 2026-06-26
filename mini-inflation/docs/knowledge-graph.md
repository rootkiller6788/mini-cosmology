# Knowledge Graph — mini-inflation

## L1: Definitions (Complete)

| # | Item | C Implementation | Lean/Formal |
|---|------|-----------------|-------------|
| 1 | Reduced Planck mass `M_pl` | `M_PL_REDUCED_GEV` macro, `CosmoConstants` struct | — |
| 2 | Slow-roll parameter `ε_V` | `slow_roll_epsilon()` | — |
| 3 | Slow-roll parameter `η_V` | `slow_roll_eta()` | — |
| 4 | Slow-roll parameter `ξ²_V` | `slow_roll_xi2()` | — |
| 5 | Slow-roll parameter `ω³_V` | `slow_roll_omega3()` | — |
| 6 | Hubble slow-roll `ε_H` | `hubble_slow_roll_epsilon()` | — |
| 7 | `InflationState` struct | `inflation.h` | — |
| 8 | `InflatonPotential` struct | `inflation_potentials.h` | — |
| 9 | `PowerSpectrum` struct | `inflation_perturbations.h` | — |
| 10 | `CMBConstraints` struct | `inflation_observables.h` | — |
| 11 | `PotentialType` enum (13 models) | `inflation_potentials.h` | — |
| 12 | `CosmoConstants` struct | `inflation.h` | — |

## L2: Core Concepts (Complete)

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Slow-roll inflation | `slow_roll_epsilon()`, `slow_roll_eta()` |
| 2 | End of inflation (ε=1) | `end_of_inflation_field()` |
| 3 | Number of e-folds N(φ) | `e_folds_slow_roll()`, `e_folds_delta()` |
| 4 | Horizon problem solution | `comoving_hubble_radius()`, `horizon_problem_ratio()` |
| 5 | Horizon exit condition | `horizon_exited()` |
| 6 | Primordial scalar perturbations | `scalar_amplitude()`, `scalar_power()` |
| 7 | Primordial tensor perturbations | `tensor_amplitude()`, `tensor_power()` |
| 8 | Spectral index n_s | `spectral_index_ns()` |
| 9 | Tensor-to-scalar ratio r | `tensor_to_scalar_ratio()` |
| 10 | Inflationary consistency relation | `consistency_relation_residual()` |
| 11 | Equation of state during inflation | `inflaton_eos()` |
| 12 | Reheating concept | `reheating_temperature()`, `reheating_efolds()` |

## L3: Mathematical Structures (Complete)

| # | Structure | Implementation |
|---|-----------|---------------|
| 1 | Mukhanov-Sasaki equation | `mukhanov_sasaki_rhs()`, `compute_zpp_over_z()` |
| 2 | Bunch-Davies vacuum | `bunch_davies_mode_magnitude()` |
| 3 | Mode functions in de Sitter | `mode_function_de_sitter_exact()` |
| 4 | Curvature perturbation ζ | `curvature_perturbation()` |
| 5 | Hankel index ν (scalar/tensor) | `hankel_index_scalar()`, `hankel_index_tensor()` |
| 6 | Power spectrum from mode functions | `power_from_mode()` |
| 7 | Hamilton-Jacobi formalism | `potential_from_hubble()`, `e_folds_from_hubble()` |
| 8 | Phase space (φ, φ̇) attractor | `attractor_deviation()`, `slow_roll_attractor_velocity()` |

## L4: Fundamental Laws (Complete)

| # | Law | Implementation |
|---|-----|---------------|
| 1 | Friedmann I (H² from ρ) | `friedmann_hubble()` |
| 2 | Friedmann II (acceleration) | `friedmann_acceleration()` |
| 3 | Klein-Gordon (inflaton EOM) | `klein_gordon_acceleration()` |
| 4 | Hubble parameter from potential (SR) | `inflation_state_init()` |
| 5 | Energy-momentum of scalar field | `rho`, `p` in `InflationState` |
| 6 | Hamilton-Jacobi (exact EOM) | `potential_from_hubble()`, `potential_derivative_from_hubble()` |

## L5: Computational Methods (Complete)

| # | Method | Implementation |
|---|--------|---------------|
| 1 | RK4 integration (φ, φ̇) | `inflaton_rk4_step()` |
| 2 | Composite Simpson's rule (N integral) | `e_folds_slow_roll()` |
| 3 | Bisection (ε=1 root finding) | `end_of_inflation_field()` |
| 4 | Adaptive timestepping | `integrate_inflation_to_end()` |
| 5 | Newton's method (N_* from n_s) | `infer_N_star_from_ns()` |
| 6 | Potential dispatcher (factory pattern) | `inflaton_potential_create()` |
| 7 | Euler-Maruyama (stochastic) | `stochastic_euler_step()` |
| 8 | Numerical second derivative (finite diff) | in `inflation_state_init()` |

## L6: Canonical Systems (Complete)

| # | System | Implementation |
|---|--------|---------------|
| 1 | Quadratic V = ½m²φ² | `V_quadratic()`, `dV_quadratic()`, `d2V_quadratic()` |
| 2 | Quartic V = λφ⁴/4 | `V_quartic()`, etc. |
| 3 | Starobinsky R² | `V_starobinsky()`, etc. |
| 4 | Hilltop (small-field) | `V_hilltop()`, etc. |
| 5 | Natural inflation | `V_natural()`, etc. |
| 6 | α-Attractor T-model | `V_alpha_attractor_T()`, etc. |
| 7 | Higgs inflation | `V_higgs_inflation()`, etc. |
| 8 | Post-inflationary oscillations | `oscillation_average_eos()`, `oscillation_energy_density()` |
| 9 | de Sitter limit | `de_sitter_scale_factor()`, `de_sitter_ness()` |
| 10 | Kinetic dominance regime | `kinetic_decay_velocity()` |

## L7: Applications (Complete — 4 applications)

| # | Application | Implementation |
|---|-------------|---------------|
| 1 | Planck 2018 CMB constraint check | `cmb_constraints_planck2018()`, `is_planck_compatible_1sigma()` |
| 2 | BICEP/Keck 2021 constraints | `cmb_constraints_bk18()` |
| 3 | CMB-S4 projected sensitivity | `cmb_constraints_s4_projection()` |
| 4 | n_s–r trajectory computation | `compute_ns_r_trajectory()` |
| 5 | χ² model evaluation | `chi2_ns()` |
| 6 | Gravitational wave Ω_GW | `gw_energy_density_today()`, `gw_frequency_from_k()` |
| 7 | Reheating-CMB connection (N_*) | `pivot_efolds_with_reheating()`, `compute_N_star_full()` |
| 8 | Model selection example | `examples/example_slowroll.c`, `examples/example_cmb.c` |

## L8: Advanced Topics (Complete — 5 topics)

| # | Topic | Implementation |
|---|-------|---------------|
| 1 | DBI inflation (c_s < 1) | `V_dbi()`, `fNL_equilateral()` |
| 2 | Axion monodromy | `V_monodromy()`, oscillatory features |
| 3 | Preheating / parametric resonance | `mathieu_q_parameter()`, `floquet_exponent()`, `in_resonance_band()` |
| 4 | Non-Gaussianity (local, equilateral, orthogonal) | `fNL_local()`, `fNL_equilateral()`, `fNL_orthogonal()` |
| 5 | Isocurvature perturbations | `isocurvature_fraction()`, `isocurvature_planck_compatible()` |
| 6 | Stochastic inflation (Langevin) | `stochastic_diffusion_coefficient()`, `stochastic_drift()`, `stochastic_euler_step()` |

## L9: Research Frontiers (Partial — 2 topics documented/implemented)

| # | Frontier | Implementation |
|---|----------|---------------|
| 1 | Eternal inflation | `is_eternal_inflation()`, `eternal_from_power_spectrum()`, `eternal_field_quadratic()` |
| 2 | Gauss-Bonnet coupled inflation | `V_gauss_bonnet()`, `dV_gauss_bonnet()`, `d2V_gauss_bonnet()` |
| 3 | Quantum-to-classical transition | `classicality_parameter()`, `e_folds_to_classical()`, `squeezing_parameter()` |
| 4 | Entanglement entropy from squeezing | `entropy_from_squeezing()` |
