# Phase 4: the candidate rule `no_stand_in_near_180` (R22), 2026-12-23

R22 lets a 1-3 bond stand in for an angle of a dihedral. The candidate (`evals/phase4/variants.py`, user) forbids it if
the angle came near 180° in the last run (its CG mean + 3 sd reaches 160°): the dihedral then needs the angle as a term.

## Why this form

In the saved runs (four rounds with the models, and the baseline) a 1-3 bond stood in for an angle that reaches 140°
in AA 11 times. In the run before the dihedral was added:

| | cases | CG mean + 3 sd of the angle | with the dihedral |
|---|---|---|---|
| TPP, D03 through A03 | 5 | 167° or more | all crashed |
| 1MNA, D01 and D03 through A02 | 4 | 146–147° | all stable |
| 2T, D02 through A07 and D03 through A08 | 2 | 153–154° | both stable |

- **Forbidding every such stand-in is too strict:** the baseline's 1MNA and qwen4's use one, and 19 of the 21 runs with
  it were stable. The AA doesn't tell the cases apart: 1MNA's angle goes higher there (p99 163°) than TPP's (149°).
- **Offline, on all 310 saved D3 answers:** the candidate refuses the five steps that crashed and no other. No step of
  the baseline changes.
- **The other five molecules:** all their 184 saved D3 questions read the same with and without the candidate.
- **160°** lies between 154° and 167°. It comes from 11 cases on the test molecules.

## TPP with the candidate

One run each with qwen4 and Opus, dev profile, side by side, 2:05 and 2:00. Code: commit `2c52c3e` with the candidate
and the repeated-action fix. Data: `/local/pcardona/shaker_agent_work/phase4/stand_in/`.

| | label | crashes | failing terms | mean OC |
|---|---|---|---|---|
| qwen4, four rounds without it | not_acceptable | 2, 1, 2, 2 | 15, 13, 13, 12 | 0.726, 0.726, 0.734, 0.715 |
| qwen4 with it | not_acceptable | **0** | 13 | 0.731 |
| Opus, four rounds without it | not_acceptable | 0, 0, 0, 1 | 15, 15, 13, 9 | 0.748, 0.716, 0.733, 0.754 |
| Opus with it | not_acceptable | **0** | 11 | 0.722 |

(Failing terms and mean OC of the itp to use, U.)

- **It was needed:** without it, D03 was open at 6 of qwen4's 8 questions and 4 of Opus's 8, with A03 at 167–187°, and
  the rules would have added it each time.
- **No crash and no refused answer:** the digest doesn't list D03 as allowed, and neither model proposed it.
- **TPP isn't better for it:** the label is the same, and the failing terms and mean OC are within the spread of the
  earlier rounds. The iterations no longer lost to a crash went to refinements.
- **D03 stays without a term:** A03 can't be added beside the skip-bead angles that span it (R30), so its torsion
  fails to the end in both runs.
