# Phase 4, two candidate rule changes on 1MNA and 2T, 2026-12-24

They answer the two open rule questions of `2026-12-24_comparisons_2_to_4.md` (user, 2026-12-24). Both are in
`evals/phase4/variants.py`, not in `shaker/` or the skill: RC27 and RC28 in `plans/rule-changes.md`.

- **`bond_across_capped_angle` (RC27):** a failing angle whose k is at the cap, and for which the fix order has nothing
  else, gets the 1-3 bond across it.
- **`angle_held_by_distances` (RC28):** a failing angle passes C3 with a caveat if its three distances pass in the run
  and no allowed change is left but removing a term, for it, the 1-3 pair across it or its alternatives.

## Result

One run per molecule with the RulesDecider and both candidates, dev profile, three reruns at the end. The baseline is
the RulesDecider without them.

| | | iterations | crashes | failing terms | mean OC | SASA | label |
|---|---|---|---|---|---|---|---|
| 2T | baseline | 2 | 0 | 2 | 0.825 | 100 % | not_acceptable |
| | both candidates | 2 | 0 | 0 | 0.897 | 100.5 % | accepted_with_caveats |
| 1MNA | baseline | 10 | 1 | 1 | 0.844 | 94.4 % | not_acceptable |
| | both candidates | 7 | 0 | 2, both justified | 0.843 | 94.4 % | accepted_with_caveats |

- **2T: the model is better.** Only RC27 acted. The 1-3 bonds clear S1-U4-U8 and U4-U8-S5, as in the models' runs.
- **1MNA: the model is the same, only the verdict changes.** Only RC28 acted. The steps are the baseline's up to
  iteration 7, where the run ends instead of going on for three more, one of which crashed in the baseline.
  - ARO2-CO1-ARO3 (OC 0.46, mean-off) is the angle that RC28 is for.
  - AMD1-CO1-ARO1 (OC 0.64, limit 0.65) passed with it. Its k is at the cap, and R18 refuses the 1-3 bond next to it.
    It's at the limit: it passed at the end of the baseline with 0.646, and failed here with 0.641.
  - SASA counts as justified (C2), which needs C3 to hold: two more changes didn't bring it closer.

One run each: no repeats.

## RC27 adds more bonds than 2T needs

It acted at iteration 2 already, in the same step as the two impropers, and added three bonds: S1-U8, U4-S5 and U4-R7.
The last is for R7-R6-U4, at 0.64 that iteration. The stable saved runs of 2T, and this one:

| impropers | 1-3 bonds | runs | mean OC | S1-U4-U8, U4-U8-S5 | R7-R6-U4, R2-R3-U8 |
|---|---|---|---|---|---|
| no | none | 14 | 0.802–0.804 | 0.57–0.59 | 0.64–0.66 |
| yes | none | 9 | 0.824–0.826 | 0.60–0.62 | 0.68–0.71 |
| yes | S1-U8, U4-S5 | 8 | 0.876–0.879 | 0.67–0.69 | 0.77–0.79 |
| yes | S1-U8, U4-S5, U4-R7 | 2 | 0.897 | 0.70–0.71 | 0.79 |

- **The impropers fix R7-R6-U4 on their own**, so U4-R7 isn't needed. 2T is symmetric, and the model has this bond on
  one side only.
- **How many bonds come depends on noise:** at iteration 2 of the 13 saved runs' questions it would add two, three or
  four, as R7-R6-U4 and R2-R3-U8 fall just under or over the limit.
- **A narrower form** would wait while the step has another term to add: 2T would get the impropers first, and the two
  symmetric bonds one iteration later (about 16 min more). From iteration 3 on, all saved questions give just these two.
  Not written.

**On hold (user, 2026-12-24):** both candidates, and the narrower form, wait until more molecules have tested them
(`plans/phase4-plan.md`, step 8).

## Where they act on the saved runs

Checked at each step from iteration 2 on (RC28: from 3 on), and at the end, of 84 saved runs, no simulations:

- **RC27** changes steps only on 2T. On 1MNA R18 refuses the bond AMD1–ARO1 next to its angle, so it can't add the
  combination that no run has tried.
- **RC28** covers 1MNA's two angles above, and R2-R3-U8 and R7-R6-U4 in one 2T run of gpt-oss. None on GPC, TPP, LTRP
  or NAPH.
- **RC28 doesn't hide a term that has a fix.** Its first form asked only whether the fix order had something left, and
  would have passed 2T's two angles without their bonds. It now asks what the policy allows.

Data: `/local/pcardona/shaker_agent_work/phase4/two_rules/`; the checks are `two_rules.py`, `settled_allowed.py` and
`bonds_2t.py` in `/local/pcardona/shaker_agent_work/phase4/critique/`.
