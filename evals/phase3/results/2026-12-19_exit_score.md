| molecule | label | C1 in the reruns | SASA % AA (C2) | C3 | mean OC | iterations | wall time (h:mm) | decisions (re-asks) |
|---|---|---|---|---|---|---|---|---|
| 1MNA | `not_acceptable` | none | 94.1 (fail) | fail: 3 terms (15 caveats) | 0.805 | 8 | 2:20 | 16 (0) |
| GPC | `accepted` | 3/3 | 95.1 (pass) | pass | 0.836 | 4 | 1:15 | 8 (0) |
| TPP | `not_acceptable` | none | 101.6 (pass) | fail: 11 terms (13 caveats) | 0.676 | 9 | 2:15 | 18 (0) |
| LTRP | `accepted_with_caveats` | 3/3 | 104.2 (pass) | pass (7 caveats) | 0.871 | 5 | 2:01 | 10 (0) |
| NAPH | `accepted` | 3/3 | 102.4 (pass) | pass | 0.962 | 1 | 0:43 | 1 (0) |
| 2T | `not_acceptable` | none | 100.4 (pass) | fail: 2 terms (4 caveats) | 0.825 | 2 | 0:40 | 4 (0) |

### 1MNA

no allowed change is left to make (M39); C2 fail: SASA 94.1 % of AA: within 10 % only counts once C1, C3 and C4 hold; C3 fail: 3 terms ✗ or mean-off: AMD1-ARO2, AMD1-ARO3, ARO2-CO1-ARO3

| iteration | made by | actions | stable | SASA % AA | mean OC | C3 failing |
|---|---|---|---|---|---|---|
| 1 | D1 | 5 | True | 93.9 | 0.652 | AMD1-ARO1, AMD1-ARO2, AMD1-ARO3, CO1-ARO2, CO1-ARO3, AMD1-CO1-ARO1, ARO2-CO1-ARO3, CO1-ARO1-ARO2-ARO3, CO1-ARO1-ARO3-ARO2 |
| 2 | D2 | 1 | True | 93.3 | 0.713 | AMD1-ARO2, AMD1-ARO3, CO1-ARO2, CO1-ARO3, ARO2-CO1-ARO3, CO1-ARO1-ARO2-ARO3, CO1-ARO1-ARO3-ARO2 |
| 3 | D3 | 3 | True | 93.5 | 0.761 | AMD1-ARO2, AMD1-ARO3, CO1-ARO2, ARO2-CO1-ARO3, CO1-ARO1-ARO2-ARO3, CO1-ARO1-ARO3-ARO2 |
| 4 | D3 | 1 | True | 93.8 | 0.806 | AMD1-ARO2, AMD1-ARO3, AMD1-CO1-ARO1, ARO2-CO1-ARO3, CO1-ARO1-ARO2-ARO3, CO1-ARO1-ARO3-ARO2 |
| 5 | D3 | 1 | True | 94.0 | 0.810 | AMD1-ARO2, AMD1-ARO3, ARO2-CO1-ARO3 |
| 6 | D3 | 3 | True | 94.0 | 0.805 | AMD1-ARO2, AMD1-ARO3, ARO2-CO1-ARO3 |
| 7 | D3 | 3 | True | 94.1 | 0.803 | AMD1-ARO2, AMD1-ARO3, AMD1-CO1-ARO1, ARO2-CO1-ARO3 |
| 8 | D3 | 2 | True | 94.1 | 0.805 | AMD1-ARO2, AMD1-ARO3, ARO2-CO1-ARO3 |

Still failing, and why the rules didn't act (S11):
- AMD1-ARO2: R30 AMD1-CO1-ARO2, AMD1-CO1-ARO1: a skip-bead angle and chain angles on the same geometry: pick one
  - AMD1-CO1-ARO2: R30 AMD1-CO1-ARO2, AMD1-CO1-ARO1: a skip-bead angle and chain angles on the same geometry: pick one
  - AMD1-ARO1-ARO2: R30 AMD1-ARO1-ARO2, AMD1-CO1-ARO1: a skip-bead angle and chain angles on the same geometry: pick one
- AMD1-ARO3: R30 AMD1-CO1-ARO3, AMD1-CO1-ARO1: a skip-bead angle and chain angles on the same geometry: pick one
  - AMD1-CO1-ARO3: R30 AMD1-CO1-ARO3, AMD1-CO1-ARO1: a skip-bead angle and chain angles on the same geometry: pick one
  - AMD1-ARO1-ARO3: R30 AMD1-ARO1-ARO3, AMD1-CO1-ARO1: a skip-bead angle and chain angles on the same geometry: pick one
- ARO2-CO1-ARO3: S16 ARO2-CO1-ARO3: its refinements in iterations 6 and 7 moved its OC by -0.001 and +0.005, less than 0.02 each; something else holds it
  - CO1-ARO1-ARO2: R30 ARO2-CO1-ARO3, CO1-ARO1-ARO2: a skip-bead angle and chain angles on the same geometry: pick one; R30 CO1-ARO2-ARO3, CO1-ARO1-ARO2: a skip-bead angle and chain angles on the same geometry: pick one
  - CO1-ARO1-ARO3: R30 ARO2-CO1-ARO3, CO1-ARO1-ARO3: a skip-bead angle and chain angles on the same geometry: pick one; R30 CO1-ARO3-ARO2, CO1-ARO1-ARO3: a skip-bead angle and chain angles on the same geometry: pick one

Caveats:
- AMD1-CO1-ARO1 OC 0.65: within 0.02 of the limit
- CO1-ARO1-ARO2 OC 0.53: exempt, multimodal (R33)
- CO1-ARO1-ARO3 OC 0.61: exempt, multimodal (R33)
- ARO1-ARO2-ARO3 OC 0.20 mean-off: exempt, inside a constraint triangle (R18)
- ARO1-ARO3-ARO2 OC 0.62 mean-off: exempt, inside a constraint triangle (R18)
- ARO2-ARO1-ARO3 OC 0.51 mean-off: exempt, inside a constraint triangle (R18)
- AMD1-CO1-ARO2 OC 0.39 mean-off: exempt, multimodal (R33)
- AMD1-CO1-ARO3 OC 0.45: exempt, multimodal (R33)
- AMD1-ARO1-ARO2 OC 0.32 mean-off: exempt, multimodal (R33)
- AMD1-ARO1-ARO3 OC 0.40: exempt, multimodal (R33)
- CO1-ARO2-ARO3 OC 0.45: exempt, multimodal (R33)
- CO1-ARO3-ARO2 OC 0.49: exempt, multimodal (R33)
- AMD1-CO1-ARO1-ARO2 OC 0.35 mean-off: exempt, multimodal (R33)
- AMD1-CO1-ARO1-ARO3 OC 0.52 mean-off: exempt, multimodal (R33)
- AMD1-ARO1-ARO3-ARO2 OC 0.33: exempt, an S11 alternative without a term (S11)

itp: `cg/iter_7_20261219_211449/initial_CG.itp`

### GPC

C1–C5 pass

| iteration | made by | actions | stable | SASA % AA | mean OC | C3 failing |
|---|---|---|---|---|---|---|
| 1 | D1 | 4 | True | 96.0 | 0.766 | pass |
| 2 | D2 | 1 | True | 95.8 | 0.808 | pass |
| 3 | D3 | 2 | True | 94.8 | 0.843 | pass |
| 4 | D3 | 2 | True | 95.1 | 0.836 | pass |

itp: `cg/iter_3_20261219_195351/initial_CG.itp`

### TPP

no allowed change is left to make (M39); C3 fail: 11 terms ✗ or mean-off: PYR1-THA2, PYR1-C1, PYR2-C1, PYR3-C1, THA1-P1, THA1-P2, PYR1-THA1-THA2, PYR1-THA1-C1, PYR3-THA1-C1, THA1-THA2-P1, THA1-C1-P2

| iteration | made by | actions | stable | SASA % AA | mean OC | C3 failing |
|---|---|---|---|---|---|---|
| 1 | D1 | 8 | True | 105.1 | 0.579 | PYR1-THA1, PYR1-THA2, PYR1-C1, PYR2-C1, PYR3-C1, THA1-C1, THA1-P1, THA1-P2, THA2-P1, THA2-P2, C1-P2, THA1-THA2-C1, THA2-C1-P1, PYR1-PYR3-THA2, PYR1-THA1-PYR2, PYR1-THA1-THA2, PYR1-THA1-C1, PYR3-THA1-C1, PYR3-THA2-C1, PYR3-THA2-P1, THA1-THA2-P1, PYR3-THA1-THA2-C1 |
| 2 | D2 | 3 | True | 101.7 | 0.617 | PYR1-THA1, PYR1-THA2, PYR1-C1, PYR2-C1, PYR3-C1, PYR3-P2, THA1-C1, THA1-P1, THA1-P2, THA2-P1, C1-P2, THA2-C1-P1, PYR1-PYR3-THA2, PYR1-THA1-PYR2, PYR1-THA1-THA2, PYR1-THA1-C1, PYR3-THA1-C1, PYR3-THA2-C1, PYR3-THA2-P1, THA1-THA2-P1, THA1-C1-P2, PYR3-THA1-THA2-C1 |
| 3 | D3 | 7 | True | 99.9 | 0.694 | PYR1-THA2, PYR1-C1, PYR2-C1, PYR3-C1, THA1-P1, THA1-P2, C1-P2, THA2-C1-P1, PYR1-PYR3-THA2, PYR1-THA1-THA2, PYR1-THA1-C1, PYR3-THA1-C1, PYR3-THA2-C1, PYR3-THA2-P1, THA1-THA2-P1, THA1-C1-P2, PYR3-THA1-THA2-C1 |
| 4 | D3 | 5 | True | 101.9 | 0.655 | PYR1-THA1, PYR1-THA2, PYR1-C1, PYR2-C1, PYR3-THA1, PYR3-C1, THA1-P1, THA1-P2, THA2-C1-P1, PYR1-THA1-THA2, PYR1-THA1-C1, PYR3-THA1-C1, THA1-THA2-P1, THA1-C1-P2 |
| 5 | D3 | 1 | True | 101.6 | 0.664 | PYR1-THA2, PYR1-C1, PYR2-C1, PYR3-C1, THA1-P1, THA1-P2, THA2-C1-P1, PYR1-THA1-THA2, PYR1-THA1-C1, PYR3-THA1-C1, PYR3-THA2-P1, THA1-THA2-P1, THA1-C1-P2 |
| 6 | D3 | 4 | True | 101.6 | 0.672 | PYR1-THA2, PYR1-C1, PYR2-C1, PYR3-C1, THA1-P1, THA1-P2, PYR1-THA1-THA2, PYR1-THA1-C1, PYR3-THA1-C1, THA1-THA2-P1, THA1-C1-P2 |
| 7 | D3 | 4 | True | 101.8 | 0.679 | PYR1-THA2, PYR1-C1, PYR2-C1, PYR3-C1, THA1-P1, THA1-P2, PYR1-THA1-THA2, PYR1-THA1-C1, PYR3-THA1-C1, THA1-THA2-P1, THA1-C1-P2 |
| 8 | D3 | 2 | True | 101.5 | 0.676 | PYR1-THA2, PYR1-C1, PYR2-C1, PYR3-C1, THA1-P1, THA1-P2, PYR1-THA1-THA2, PYR1-THA1-C1, PYR3-THA1-C1, THA1-THA2-P1, THA1-C1-P2 |
| 9 | D3 | 1 | True | 101.6 | 0.676 | PYR1-THA2, PYR1-C1, PYR2-C1, PYR3-C1, THA1-P1, THA1-P2, PYR1-THA1-THA2, PYR1-THA1-C1, PYR3-THA1-C1, THA1-THA2-P1, THA1-C1-P2 |

Still failing, and why the rules didn't act (S11):
- PYR1-THA2: R30 PYR1-PYR3-THA2, PYR1-PYR3-THA1, PYR3-THA1-THA2: a skip-bead angle and chain angles on the same geometry: pick one
  - PYR1-PYR3-THA2: R30 PYR1-PYR3-THA2, PYR1-PYR3-THA1, PYR3-THA1-THA2: a skip-bead angle and chain angles on the same geometry: pick one
  - PYR1-THA1-THA2: R30 PYR1-THA1-THA2, PYR1-PYR3-THA1, PYR3-THA1-THA2: a skip-bead angle and chain angles on the same geometry: pick one
- PYR1-C1: R30 PYR1-THA1-C1, PYR1-PYR3-THA1, PYR3-THA1-THA2, THA1-THA2-C1: a skip-bead angle and chain angles on the same geometry: pick one
  - PYR1-THA1-C1: R30 PYR1-THA1-C1, PYR1-PYR3-THA1, PYR3-THA1-THA2, THA1-THA2-C1: a skip-bead angle and chain angles on the same geometry: pick one
- PYR2-C1: R30 PYR2-THA1-C1, PYR2-PYR3-THA1, PYR3-THA1-THA2, THA1-THA2-C1: a skip-bead angle and chain angles on the same geometry: pick one
  - PYR2-THA1-C1: R30 PYR2-THA1-C1, PYR2-PYR3-THA1, PYR3-THA1-THA2, THA1-THA2-C1: a skip-bead angle and chain angles on the same geometry: pick one
- PYR3-C1: R30 PYR3-THA2-C1, PYR3-THA1-THA2, THA1-THA2-C1: a skip-bead angle and chain angles on the same geometry: pick one
  - PYR3-THA1-C1: R30 PYR3-THA1-C1, PYR3-THA1-THA2, THA1-THA2-C1: a skip-bead angle and chain angles on the same geometry: pick one
  - PYR3-THA2-C1: R30 PYR3-THA2-C1, PYR3-THA1-THA2, THA1-THA2-C1: a skip-bead angle and chain angles on the same geometry: pick one
- THA1-P1: R30 THA1-THA2-P1, THA1-THA2-C1, THA2-C1-P1: a skip-bead angle and chain angles on the same geometry: pick one
  - THA1-THA2-P1: R30 THA1-THA2-P1, THA1-THA2-C1, THA2-C1-P1: a skip-bead angle and chain angles on the same geometry: pick one
  - THA1-C1-P1: R30 THA1-C1-P1, THA1-THA2-C1, THA2-C1-P1: a skip-bead angle and chain angles on the same geometry: pick one
- THA1-P2: R30 THA1-C1-P2, THA1-THA2-C1, THA2-C1-P1, C1-P1-P2: a skip-bead angle and chain angles on the same geometry: pick one
  - THA1-C1-P2: R30 THA1-C1-P2, THA1-THA2-C1, THA2-C1-P1, C1-P1-P2: a skip-bead angle and chain angles on the same geometry: pick one
- PYR1-THA1-THA2: R30 PYR1-THA1-THA2, PYR1-PYR3-THA1, PYR3-THA1-THA2: a skip-bead angle and chain angles on the same geometry: pick one
  - PYR1-THA1-C1: R30 PYR1-THA1-C1, PYR1-PYR3-THA1, PYR3-THA1-THA2, THA1-THA2-C1: a skip-bead angle and chain angles on the same geometry: pick one
  - PYR2-THA1-THA2: R30 PYR2-THA1-THA2, PYR2-PYR3-THA1, PYR3-THA1-THA2: a skip-bead angle and chain angles on the same geometry: pick one
  - PYR1-PYR3-THA1: S16 PYR1-PYR3-THA1: its refinements in iterations 7 and 8 moved its OC by +0.017 and +0.009, less than 0.02 each; something else holds it
- PYR1-THA1-C1: R30 PYR1-THA1-C1, PYR1-PYR3-THA1, PYR3-THA1-THA2, THA1-THA2-C1: a skip-bead angle and chain angles on the same geometry: pick one
  - PYR1-THA1-THA2: R30 PYR1-THA1-THA2, PYR1-PYR3-THA1, PYR3-THA1-THA2: a skip-bead angle and chain angles on the same geometry: pick one
  - PYR2-THA1-C1: R30 PYR2-THA1-C1, PYR2-PYR3-THA1, PYR3-THA1-THA2, THA1-THA2-C1: a skip-bead angle and chain angles on the same geometry: pick one
  - PYR3-THA1-C1: R30 PYR3-THA1-C1, PYR3-THA1-THA2, THA1-THA2-C1: a skip-bead angle and chain angles on the same geometry: pick one
- PYR3-THA1-C1: R30 PYR3-THA1-C1, PYR3-THA1-THA2, THA1-THA2-C1: a skip-bead angle and chain angles on the same geometry: pick one
  - PYR1-THA1-C1: R30 PYR1-THA1-C1, PYR1-PYR3-THA1, PYR3-THA1-THA2, THA1-THA2-C1: a skip-bead angle and chain angles on the same geometry: pick one
  - PYR2-THA1-C1: R30 PYR2-THA1-C1, PYR2-PYR3-THA1, PYR3-THA1-THA2, THA1-THA2-C1: a skip-bead angle and chain angles on the same geometry: pick one
  - PYR3-THA1-THA2: R32 PYR3-THA1-THA2: the mean of a multimodal term isn't a target
- THA1-THA2-P1: R30 THA1-THA2-P1, THA1-THA2-C1, THA2-C1-P1: a skip-bead angle and chain angles on the same geometry: pick one
  - PYR3-THA2-P1: R30 PYR3-THA2-P1, PYR3-THA1-THA2, THA1-THA2-C1, THA2-C1-P1: a skip-bead angle and chain angles on the same geometry: pick one
  - THA1-THA2-C1: the last run reproduces it (S06)
  - THA2-C1-P1: S16 THA2-C1-P1: its refinements in iterations 8 and 9 moved its OC by -0.001 and -0.003, less than 0.02 each; something else holds it
- THA1-C1-P2: R30 THA1-C1-P2, THA1-THA2-C1, THA2-C1-P1, C1-P1-P2: a skip-bead angle and chain angles on the same geometry: pick one
  - THA1-C1-P1: R30 THA1-C1-P1, THA1-THA2-C1, THA2-C1-P1: a skip-bead angle and chain angles on the same geometry: pick one
  - THA2-C1-P2: R30 THA2-C1-P2, THA2-C1-P1, C1-P1-P2: a skip-bead angle and chain angles on the same geometry: pick one
  - THA1-THA2-C1: the last run reproduces it (S06)

Caveats:
- PYR2-THA1 OC 0.28: exempt, multimodal (R33)
- PYR2-THA2 OC 0.37: exempt, multimodal (R33)
- PYR3-THA2 OC 0.13 mean-off: exempt, multimodal (R33)
- PYR2-PYR3-THA1 OC 0.31: exempt, multimodal (R33)
- PYR3-THA1-THA2 OC 0.22 mean-off: exempt, multimodal (R33)
- PYR1-PYR2-THA1 OC 0.59: exempt, multimodal (R33)
- PYR2-PYR1-THA1 OC 0.50: exempt, multimodal (R33)
- PYR2-THA1-THA2 OC 0.37: exempt, multimodal (R33)
- PYR2-THA1-C1 OC 0.64: exempt, multimodal (R33)
- THA1-C1-P1 OC 0.42 mean-off: exempt, multimodal (R33)
- PYR1-PYR2-PYR3-THA1 OC 0.59: exempt, multimodal (R33)
- PYR2-PYR1-PYR3-THA1 OC 0.41: exempt, multimodal (R33)
- THA1-THA2-C1-P1 OC 0.58 mean-off: exempt, multimodal (R33)

itp: `cg/iter_8_20261219_211124/initial_CG.itp`

### LTRP

C1–C5 pass

| iteration | made by | actions | stable | SASA % AA | mean OC | C3 failing |
|---|---|---|---|---|---|---|
| 1 | D1 | 2 | True | 108.0 | 0.711 | BB0-SC3, BB1-SC1, BB1-SC3, BB1-SC4, BB1-SC5, BB0-SC1-SC2, BB0-SC1-SC3, BB1-BB0-SC1, BB1-SC1-SC3, SC2-BB0-SC3, BB1-BB0-SC1-SC2, BB1-BB0-SC1-SC3 |
| 2 | D2 | 2 | True | 105.5 | 0.715 | BB0-SC1, BB0-SC3, BB0-SC4, BB0-SC5, BB1-SC1, BB1-SC3, BB1-SC4, BB1-SC5, BB0-SC1-SC3, BB1-BB0-SC1, BB0-SC1-SC4, BB0-SC1-SC5, BB0-SC2-SC3, BB0-SC2-SC4, BB0-SC2-SC5, BB1-SC1-SC3, SC2-BB0-SC3, BB1-BB0-SC1-SC2, BB1-BB0-SC1-SC3 |
| 3 | D3 | 2 | True | 103.3 | 0.848 | BB1-BB0-SC1-SC2, BB1-BB0-SC1-SC3 |
| 4 | D3 | 4 | True | 104.2 | 0.863 | pass |
| 5 | D3 | 1 | True | 104.2 | 0.871 | pass |

Caveats:
- rigid unit SC1-SC2-SC3-SC4-SC5 is borderline: largest pair sd 0.14 Å
- SC1-SC5 OC 0.52: exempt, inside a rigid unit (X10)
- SC1-SC3-SC2 OC 0.63: exempt, inside a rigid unit (X10)
- SC1-SC3-SC5 OC 0.57: exempt, inside a rigid unit (X10)
- SC1-SC2-SC4 OC 0.62: exempt, inside a rigid unit (X10)
- SC1-SC2-SC5 OC 0.51: exempt, inside a rigid unit (X10)
- SC1-SC4-SC2 OC 0.58: exempt, inside a rigid unit (X10)
- SC2-SC1-SC3-SC4 OC 0.64: exempt, inside a rigid unit (X10)

itp: `cg/iter_4_20261219_203554/initial_CG.itp`

### NAPH

C1–C5 pass

| iteration | made by | actions | stable | SASA % AA | mean OC | C3 failing |
|---|---|---|---|---|---|---|
| 1 | D1 | 0 | True | 102.4 | 0.962 | pass |

itp: `cg/iter_0_20261219_191651/initial_CG.itp`

### 2T

no allowed change is left to make (M39); C3 fail: 2 terms ✗ or mean-off: S1-U4-U8, U4-U8-S5

| iteration | made by | actions | stable | SASA % AA | mean OC | C3 failing |
|---|---|---|---|---|---|---|
| 1 | D1 | 6 | True | 100.9 | 0.803 | S1-R7, S1-U4-U8, U4-U8-S5, S1-R2-R3-U8, S5-R7-R6-U4 |
| 2 | D3 | 2 | True | 100.4 | 0.825 | S1-U4-U8, U4-U8-S5 |

Still failing, and why the rules didn't act (S11):
- S1-U4-U8: R17 S1-U4-U8: changes nothing: its k is at the cap
- U4-U8-S5: R17 U4-U8-S5: changes nothing: its k is at the cap

Caveats:
- R3-U8 OC 0.65: within 0.02 of the limit
- U4-R6 OC 0.65: within 0.02 of the limit
- S1-R3-R2 OC 0.63: exempt, inside a constraint triangle (R18)
- S5-R6-R7 OC 0.60 mean-off: exempt, inside a constraint triangle (R18)

itp: `cg/iter_1_20261219_193354/initial_CG.itp`
