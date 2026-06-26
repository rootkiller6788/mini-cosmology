# Course Tree ? mini-cmb

## Prerequisites (Dependencies)

This module depends on the following knowledge areas:

```
mini-cmb (CMB Physics & Cosmology)
??? mini-general-relativity (GR, FLRW metric, Einstein equations)
?   ??? mini-classical-mechanics (Lagrangian, geodesics)
??? mini-quantum-mechanics (Planck law, Compton scattering)
?   ??? mini-electromagnetism (Thomson scattering, radiative transfer)
??? mini-thermodynamics-statphys (blackbody, entropy, Boltzmann eq)
??? mini-particle-physics (baryogenesis, neutrino decoupling)
??? mini-computational-physics (numerical integration, MCMC)
```

## Internal Dependency Tree

Within mini-cmb, the knowledge builds as follows:

```
L1: Definitions (T0, C_l, H0, Omega, ...)
??? L2: Core Concepts (last scattering, acoustic oscillations,
?    SZ effect, BAO, reionization)
?    ??? L3: Math Structures (Legendre, Y_lm, spherical Bessel,
?    ?    transfer functions, line-of-sight integration)
?    ?    ??? L4: Fundamental Laws (Planck, Stefan-Boltzmann,
?    ?    ?    Wien, Friedmann, Boltzmann, Poisson)
?    ?    ?    ??? L5: Computational Methods (Simpson integration,
?    ?    ?    ?    recurrences, analytic C_l, Box-Muller RNG)
?    ?    ?    ?    ??? L6: Canonical Systems (LCDM, C_l(TT),
?    ?    ?    ?    ?    acoustic peaks, recombination, sigma_8)
?    ?    ?    ?    ?    ??? L7: Applications (CMB maps,
?    ?    ?    ?    ?    ?    matter P(k,z), distance modulus)
?    ?    ?    ?    ?    ?    ??? L8: Advanced (tensor modes,
?    ?    ?    ?    ?    ?    ?    inflation params, running)
?    ?    ?    ?    ?    ?    ?    ??? L9: Research Frontiers
```

## Knowledge Flow

1. **Start**: CMB temperature T0, Planck spectrum ? any CMB analysis
2. **Core**: Angular power spectrum C_l ? CMB statistics
3. **Bridge**: Transfer functions ? connect primordial to observed
4. **Physics**: Sound horizon, Silk damping ? acoustic peak physics
5. **Application**: Numerical integration ? distance ladder
6. **Analysis**: Matter power spectrum ? structure formation
7. **Frontier**: Tensor modes ? primordial gravitational waves

## Key Equations Chain

```
Inflation P(k) ? Transfer T(k) ? C_l = integral Delta_l^2 P(k) 
? D_l = l(l+1)C_l/(2pi) ? Acoustic peaks at l ~ n*pi*D_A/r_s
? Parameter estimation (H0, Omega_m, Omega_b, n_s, tau)
```

## File Dependencies

```
include/cmb_core.h       (no dependencies)
include/cmb_power.h       (no dependencies)
include/cmb_transfer.h    (needs cmb_core.h constants)
include/cmb_primordial.h  (no dependencies)
include/cmb_cosmology.h   (needs cmb_core.h constants)

src/cmb_core.c            ? cmb_core.h
src/cmb_power.c           ? cmb_power.h
src/cmb_transfer.c        ? cmb_transfer.h, cmb_core.h
src/cmb_primordial.c      ? cmb_primordial.h
src/cmb_cosmology.c       ? cmb_cosmology.h, cmb_transfer.h
src/cmb.lean              (standalone Lean 4)
```
