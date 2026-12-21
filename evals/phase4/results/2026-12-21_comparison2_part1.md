# Phase 4 comparison 2, first part, 2026-12-21

TPP's step 8 dev run has two propers on the central bond PYR3–THA1 from iteration 4: D02 (PYR1-PYR3-THA1-THA2)
and D04 (PYR2-PYR3-THA1-THA2). Its iteration 9 itp, the last stable one, was run again as iteration 10, once
without D04 and once without D02. No model was used. This is step 5 of `plans/phase4-plan.md` ("Comparisons", 2).

**Setup**
- **Code:** Shaker commit `7ec2949` (step 3). Step 4's changes were in the tree but uncommitted. The script uses
  none of them.
- **Script:** `evals/phase4/two_propers.py`, on a copy of the run folder per variant. It builds the itp with
  `apply_step`, runs it, analyses it as `operations.analyse` does, and judges it as iteration 10 after runs 1–9.
  The policy refused neither `remove_term`.
- **Profile `dev`:** the shipped MDPs unmodified, 200 ns of production. Each run had 4 cores (28–31 and 32–35)
  and no GPU. Both ran side by side, 06:09–06:24 local time.
- **Raw data:** `/local/pcardona/shaker_agent_work/phase4/comparison2/`: `no_D04/` and `no_D02/` (the copies,
  the run and `summary.json`), the logs, and `base_check.json` (iteration 9 judged with the same code).

## Result

Both runs were stable. Iteration 9 is the run with both propers, judged again with the same code.

| run | C3 failing terms | mean OC | SASA % | ✓ / ⚠ / ✗ |
|---|---|---|---|---|
| both propers (iteration 9) | 13 | 0.660 | 102.3 | 18 / 24 / 25 |
| without D04 | 13 (the same) | 0.675 | 101.6 | 19 / 22 / 26 |
| without D02 | 15 (the 13, PYR1-PYR3-THA2, PYR1-PYR3-THA1-THA2) | 0.672 | 101.9 | 19 / 20 / 28 |

The terms around the central bond, OC and status:

| term | both | without D04 | without D02 |
|---|---|---|---|
| PYR1-PYR3-THA1-THA2 (D02) | 0.80 ✓ | 0.86 ✓ | 0.64 ✗ |
| PYR2-PYR3-THA1-THA2 (D04) | 0.69 ⚠ | 0.71 ⚠ | 0.81 ✓ |
| PYR1-PYR3-THA2 | 0.76 ⚠ | 0.76 ⚠ | 0.60 ✗ |
| PYR2-PYR3-THA2 | 0.69 ⚠ | 0.77 ⚠ | 0.80 ✓ |
| PYR1-PYR3-THA1 | 0.65 ⚠ | 0.66 ⚠ | 0.67 ⚠ |

- **Without D04 nothing is lost.** C3 fails on the same 13 terms, and D04's own torsion does a little better
  without its term (0.69 → 0.71) than with it.
- **Without D02, D02's torsion and the angle across it fail.** D04's torsion improves, but that doesn't make up
  for them.
- **Each run is one sample.** The mean OC differences (≤ 0.015) are within the noise between iterations
  (P11). The two extra failures without D02 are the clearer signal.

## For comparison 2's next parts

- On TPP, one proper per central bond loses nothing, as long as the one kept is D02. Both were added in the
  same step (iteration 4), and D02's torsion was the worse of the two then (OC 0.41, against D04's 0.61).
- A check in code would have to choose which proper stays. This run doesn't say how; the policy-check arm of
  comparison 2 does.
- The prompt arm ("a second proper on a bond that holds one can count its preference twice", R27) is supported
  in direction: the second proper added nothing here.
