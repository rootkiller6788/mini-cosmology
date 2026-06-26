# Gap Report - mini-observational-cosmo

## Missing Items

### L8: Advanced Topics (Partial → needs more depth)
- Full Boltzmann code (CAMB/CLASS-level) - out of scope for mini-module
- N-body simulation integration - large external dependency
- Machine learning cosmological inference - emerging frontier
- 21cm cosmology (EoR/CD) - specialized subfield
- CMB lensing reconstruction - complex data pipeline

### L9: Research Frontiers (Partial - intentionally)
- Quantum gravity effects on CMB - theoretical, no consensus
- Primordial gravitational waves (B-modes) - detection pending
- Dark matter particle candidates - particle physics domain
- Modified gravity full tests - requires survey-specific pipelines
- Early dark energy resolution to Hubble tension - active debate

## Priority for Future Work

1. **CMB C_l computation** - currently simplified; full line-of-sight integration would add ~500 lines
2. **21cm cosmology** - foreground removal + power spectrum estimation
3. **Weak lensing 2-pt statistics** - full cosmic shear pipeline
4. **Machine learning** - neural network emulators for P(k)
5. **Cross-correlation** - galaxy-CMB lensing, tSZ-CIB

## Completeness Assessment

The module covers the **standard graduate cosmology curriculum** (Dodelson & Schmidt,
Peacock, Weinberg) at the L1-L7 level. The L8-L9 items are inherently research-level
and are documented as Partial by design (SKILL.md §6.1 allows Partial for L9).
