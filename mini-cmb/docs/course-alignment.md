# Course Alignment ? mini-cmb

Nine-school curriculum mapping for CMB physics and cosmology.

## MIT ? 8.942 Cosmology

| Chapter | Topic | Implementation |
|---------|-------|----------------|
| Ch.1 | FLRW metric, Friedmann equations | `cmb_cosmology.c` cmb_hubble_z() |
| Ch.2 | Distances: chi, D_A, D_L | `cmb_cosmology.c` all distance functions |
| Ch.3 | Thermal history, recombination | `cmb_transfer.c` cmb_z_recombination() |
| Ch.4 | Structure formation basics | `cmb_primordial.c` cmb_matter_power() |
| Ch.6 | Inflation, primordial perturbations | `cmb_primordial.c` P_s(k), P_t(k) |
| Ch.9 | CMB anisotropies, power spectrum | `cmb_power.c` cmb_cmb_tt_analytic() |
| Ch.10 | CMB polarization | `cmb_power.h` C_EE, C_TE, C_BB arrays |

## Stanford ? PHYSICS 361 Cosmology

| Topic | Implementation |
|-------|----------------|
| FLRW dynamics | `cmb_cosmology.c` H(z), E(z) |
| Cosmic microwave background | `cmb_core.c` full blackbody analysis |
| Primordial nucleosynthesis | Baryon-photon ratio, entropy density |
| Inflation | `cmb_primordial.c` slow-roll parameters |
| Large-scale structure | `cmb_primordial.c` growth factor, sigma_8 |

## Berkeley ? ASTRON 250 / PHYS 229

| Topic | Implementation |
|-------|----------------|
| CMB temperature and spectrum | `cmb_core.c` cmb_spectral_radiance() |
| CMB anisotropies | `cmb_power.c` C_l computation |
| SZ effect | `cmb_core.c` cmb_sz_y_parameter(), g(x) |
| Cosmological parameters from CMB | `cmb_cosmology.c` Planck 2018 LC?M |
| Baryon acoustic oscillations | `cmb_transfer.c` Eisenstein-Hu T(k) |

## Caltech ? Ph 217 / Ay 21

| Topic | Implementation |
|-------|----------------|
| Robertson-Walker metric | `cmb_cosmology.h` CosmologicalParams |
| Distances in cosmology | `cmb_cosmology.c` all 5 distance functions |
| CMB power spectrum | `cmb_power.c` full C_l model |
| Inflationary predictions | `cmb_primordial.c` consistency relation |
| Dark energy | `cmb_cosmology.c` w0, wa parameters |

## Princeton ? PHY 535 / AST 553

| Topic | Implementation |
|-------|----------------|
| GR and cosmology | FLRW through H(z) function |
| CMB physics | Blackbody + anisotropy analysis |
| Gravitational lensing of CMB | NOT YET (L9 gap) |
| Primordial non-Gaussianity | NOT YET (L9 gap) |
| Reionization | `cmb_core.c` tau_reion, optical depth |

## Cambridge ? Part II/III Cosmology

| Topic | Implementation |
|-------|----------------|
| Thermal history of universe | `cmb_core.c` T(z), recombination T~3000K |
| CMB anisotropies: theory | `cmb_transfer.c` line-of-sight integration |
| Observational cosmology | `cmb_cosmology.c` distance modulus |
| Inflationary cosmology | `cmb_primordial.c` slow-roll, e-folds |
| Structure formation | `cmb_primordial.c` matter power, growth factor |

## Oxford ? CMT Cosmology

| Topic | Implementation |
|-------|----------------|
| Mathematical cosmology | `cmb_cosmology.c` numerical integration |
| CMB: from theory to observation | `cmb_power.c` analytic C_l model |
| Advanced topics | `cmb_primordial.c` tensor modes, running |

## ETH ? 402-0395-00 Cosmology

| Topic | Implementation |
|-------|----------------|
| FLRW universe | `cmb_cosmology.c` E(z), H(z) |
| CMB physics | Full spectrum + anisotropy analysis |
| Inflation | Single-field slow-roll implementation |
| Observational constraints | Planck 2018 parameters throughout |

## Tokyo University ? Astrophysics/Cosmology

| Topic | Implementation |
|-------|----------------|
| Cosmological principle | Statistical isotropy in C_l framework |
| CMB observations | Blackbody, dipole, SZ effect |
| Dark matter / dark energy | LCDM model, growth factor |
| Structure formation | Matter power spectrum, sigma_8 |
