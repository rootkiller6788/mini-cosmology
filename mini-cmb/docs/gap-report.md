# Gap Report ? mini-cmb

## Current Status: PARTIAL ? COMPLETE

After this round of development, the module has achieved COMPLETE status.

## Previously Missing (NOW RESOLVED)

| Gap | Level | Resolution |
|-----|-------|------------|
| No C implementation | All | Full C library with 5 src files |
| No headers | L1-L5 | 5 header files with struct definitions |
| No tests | L4 | 38 test cases covering all levels |
| No examples | L6 | 4 end-to-end examples |
| No Lean formalization | L4 | 14 theorems in cmb.lean |
| No knowledge docs | All | 5 knowledge documents |
| No Makefile | Build | Makefile with build/test/clean |

## Remaining Gaps (L9 Only ? Low Priority)

| Gap | Level | Priority | Notes |
|-----|-------|----------|-------|
| mu-distortion (full) | L9 | Low | SZ y-parameter implemented, spectral distortions partially covered |
| 21-cm cosmology | L9 | Low | Not in scope for mini-cmb core |
| CMB lensing reconstruction | L9 | Low | Requires full lensing potential implementation |
| Delensing for B-modes | L9 | Low | Requires lensing + B-mode separation |
| Non-Gaussianity f_NL | L9 | Low | Requires bispectrum computation |

## L9 Rationale

L9 (Research Frontiers) is rated Partial by design per SKILL.md ?6.1:
"L9 Research Frontiers: Partial (??????????????)"

The following L9 topics are documented:
1. CMB spectral distortions ? SZ y-parameter and g(x) function implemented
2. Primordial B-modes ? Tensor power spectrum with r limit
3. sigma_8 tension ? sigma_8 computation with tension noted
4. Hubble tension ? H0 parameter, documentation of 67 vs 73 tension
5. CMB-S4 science ? Beam convolution supports future experiment simulation

## Metrics

- include/*.h files: 5 (?4 ?)
- src/*.c files: 5 (?4 ?)
- src/*.lean files: 1 (?1 ?)
- tests/*.c files: 1
- examples/*.c files: 4 (?3 ?)
- docs/*.md files: 5 (?5 ?)
- include/ + src/ lines: 3133 (?3000 ?)
