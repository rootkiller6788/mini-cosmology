# Mini Cosmology

A collection of **from-scratch, zero-dependency C implementations** of physical cosmology — from the Friedmann equations and Big Bang Nucleosynthesis through CMB physics, inflation, dark energy, large-scale structure, and observational probes. Each module maps to MIT (and other top-tier university) courses, translating textbook cosmology into runnable C code.

## Sub-Modules

| Sub-Module | Topics | Key Courses |
|------------|--------|-------------|
| [mini-cmb](mini-cmb/) | CMB blackbody spectrum, temperature, cosmological distances, E/B-mode polarization, TE cross-spectrum, reionization | MIT 8.942, Caltech Ph 217 |
| [mini-cosmic-microwave](mini-cosmic-microwave/) | Full CMB physics: temperature anisotropies (Sachs-Wolfe, acoustic peaks, Silk damping), Thomson/Compton scattering, recombination, lensing, SZ effect | MIT 8.942, Stanford PHYSICS 362 |
| [mini-dark-energy](mini-dark-energy/) | Dark energy equation of state, wCDM, quintessence models, cosmological constant, CPL parameterization | MIT 8.942, Cambridge Part III Cosmology |
| [mini-friedmann-model](mini-friedmann-model/) | Friedmann equations, cosmological parameters (Ω_m, Ω_Λ, H₀), density evolution, cosmic distance ladder (comoving, luminosity, angular diameter) | MIT 8.942, Caltech Ph 217 |
| [mini-inflation](mini-inflation/) | Slow-roll inflation, primordial scalar/tensor perturbations, power spectrum observables (n_s, r, A_s), reheating | MIT 8.942, Stanford PHYSICS 364 |
| [mini-large-scale-structure](mini-large-scale-structure/) | Galaxy correlation functions, matter power spectrum, halo model (mass functions, bias), redshift-space distortions, BAO | MIT 8.942, Princeton PHY 525 |
| [mini-observational-cosmo](mini-observational-cosmo/) | Cosmic distance ladder (parallax, Cepheids, SNe Ia), gravitational lensing (strong/weak), SZ cluster surveys, MCMC parameter estimation, Hubble tension | MIT 8.942, Caltech Ph 217 |
| [mini-primordial-nucleo](mini-primordial-nucleo/) | Big Bang Nucleosynthesis: light-element abundances (D, ³He, ⁴He, ⁷Li), neutron-to-proton ratio freeze-out, neutrino decoupling, baryon-to-photon ratio η | MIT 8.942, UChicago ASTR 442 |

## Design Philosophy

- **Zero external dependencies** — pure C (C99/C11), only `libc` and `libm`
- **Self-contained modules** — each directory has its own `Makefile`, `include/`, `src/`, `examples/`, `demos/`, `tests/`
- **Theory-to-code mapping** — every header includes course-level annotations (L1–L9), reference texts (Dodelson & Schmidt, Weinberg, Peebles), and physics provenance
- **Observable-first design** — modules produce physically meaningful outputs: power spectra, distance moduli, abundance yields, anisotropy maps

## Building

Each module is standalone. Navigate to a module directory and run:

```bash
cd mini-cmb
make all    # build everything
make test   # run tests
```

Requires **GCC** and **GNU Make**.

## Project Structure

```
mini-cosmology/
├── mini-cmb/                    # CMB Core: blackbody, distances, polarization
├── mini-cosmic-microwave/       # CMB Full Physics: anisotropies, scattering, recombination, lensing, SZ
├── mini-dark-energy/            # Dark Energy Models: wCDM, quintessence, CPL
├── mini-friedmann-model/        # Friedmann Equations & Cosmic Distance Ladder
├── mini-inflation/              # Cosmic Inflation: slow-roll, perturbations, observables
├── mini-large-scale-structure/  # Large-Scale Structure: correlations, power spectrum, halo model
├── mini-observational-cosmo/    # Observational Cosmology: distance ladder, lensing, SZ, MCMC
└── mini-primordial-nucleo/      # Big Bang Nucleosynthesis: abundances, neutrino physics

```

## License

MIT
