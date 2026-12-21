# Phase 4 comparison 2, the per-step check, 2026-12-21

TPP with the RulesDecider and the user's per-step check: a step adds at most one proper per central bond, and a
later step may add another on the same bond if its torsion still fails then (`one_proper_per_step`). It is set
against step 8's TPP run (the rules alone). No model was used. This is step 5 of `plans/phase4-plan.md`
("Comparisons", 2, the policy check, RulesDecider arm).

**Setup**
- **Code:** Shaker commit `7ec2949` (step 3), with step 4's uncommitted changes. They don't change the
  RulesDecider's steps.
- **Script:** `evals/phase4/run_variant.sh TPP OUT one_proper_per_step`. The check is in
  `evals/phase4/variants.py` (V), and the journal names the variant.
- **Profile `dev`:** the shipped MDPs unmodified, 200 ns of production, cores 28–39, no GPU. 06:58–08:53 local time
  (1 h 55 min).
- **Baseline:** step 8's TPP run (`/local/pcardona/shaker_agent_work/phase3/step8/dev/TPP`, 2026-12-20).
- **Raw data:** `/local/pcardona/shaker_agent_work/phase4/comparison2/one_proper/TPP` (the run and its log), and
  the two scripts in `comparison2/`: `compare_one_proper.py` (per iteration) and `torsions_one_proper.py` (D02's
  and D04's OC).

## Result

Both runs ended `not_acceptable` at the 10-iteration limit.

| iteration | step, rules | step, per-step check | C3 failing, rules / check | mean OC, rules / check |
|---|---|---|---|---|
| 1–3 | the same steps | the same steps | 26 / 27, 26 / 27, 22 / 22 | 0.580 / 0.579, 0.616 / 0.617, 0.696 / 0.698 |
| 4 | D05, D02, D03, P27, **D04**, D01 | D05, D02, D03, P27, D01 | 19 / 17 | 0.637 / 0.655 |
| 5 | P03 (1-3 bond PYR1-THA1) | P03 | 18 / 17 | 0.644 / 0.667 |
| 6 | scale_k A03, A08, A09, A02 | **D04** | 16 / 18 | 0.653 / 0.644 |
| 7 | the same scale_k | scale_k A03, A08, A09, A02 | 16 / 16 | 0.651 / 0.654 |
| 8 | scale_k A03, A08 | the same scale_k | 13 / 16 | 0.654 / 0.655 |
| 9 | scale_k A03, A08 | scale_k A03, A08: crashed | 13 / – | 0.660 / – |
| 10 | scale_k A08: crashed | set_type10 A07, A06 (repair) | – / 16 | – / 0.656 |

The two torsions on the central bond PYR3–THA1, OC and status:

| iteration | D02, rules | D04, rules | D02, check | D04, check |
|---|---|---|---|---|
| 3 | 0.41 ✗ | 0.61 ✗ | 0.42 ✗ | 0.62 ✗ |
| 4 | 0.64 ✗ | 0.56 ✗ | **0.86 ✓** | **0.69 ⚠** |
| 5 | 0.59 ✗ | 0.55 ✗ | 0.82 ✓ | 0.55 ✗ |
| 6 | 0.61 ✗ | 0.56 ✗ | 0.58 ✗ | 0.55 ✗ |
| last stable | 0.80 ✓ (9) | 0.69 ⚠ (9) | 0.59 ✗ (10) | 0.56 ✗ (10) |

- **D02 alone did best.** At iteration 4, without D04, both torsions passed, and C3 failed on 17 terms
  against 19.
- **The 1-3 bond P03 pushed D04 under the limit** (0.69 → 0.55) at iteration 5, while D02 stayed ✓.
- **D04 came back and did what it did in step 8.** The check let it in at iteration 6, since its torsion failed.
  D04 stayed at 0.55, and D02 fell from 0.82 ✓ to 0.58 ✗. From there the run followed the rules' scale_k steps
  one iteration behind, and crashed on the same kind of step.
- **At the end the check is behind.** Its last itp fails C3 on 16 terms, against 13 for the rules' last stable
  itp (iteration 9), with mean OC 0.656 against 0.660. The step that took the rules from 16 to 13 (scale_k A03,
  A08 after two rounds of four) came at iteration 9 here, and crashed.
- **Noise:** iterations 1–3 built the same itps in both runs. C3 differs by at most one term, mean OC by at most
  0.002 and D04's OC by 0.01, so the changes above (0.14–0.24 on one torsion) aren't noise. Each run is still
  one sample (P11).

## For comparison 2's next parts

- **As specified, the per-step check doesn't help on TPP.** It delays the second proper, but doesn't keep it out.
  It isn't a candidate for `rule-changes.md`.
- **Twice now, a second proper on PYR3–THA1 made D02 fail without helping D04:** at iteration 4 of step 8, and at
  iteration 6 here. Together with the first part (removing D04 from step 8's iteration 9 itp loses nothing), this
  points to a stricter check: no second proper on a central bond that already holds one. The data don't test that
  check, and P03's effect on D04 is mixed in, so it would need its own run before it could be a candidate.
- **The prompt arm (R27)** still has support in direction: on TPP the second proper counts against the first.
