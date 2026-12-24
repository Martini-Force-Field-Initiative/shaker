# Phase 4, comparisons 2 (prompt arm), 3 and 4, 2026-12-24

All from saved runs: the baseline, the four exit rounds with three models, and the 14 later TPP runs with qwen4 and
Opus (92 runs in all). No new simulations. Comparison 2 also has a replay of saved questions.

## Comparison 2: two propers on one central bond

TPP's D02 (PYR1-PYR3-THA1-THA2) and D04 (PYR2-PYR3-THA1-THA2) turn about PYR3–THA1. Every stable TPP run, by which of
the two is a term; "bonded" means that PYR3–THA2 and PYR2–THA1 have their 1-3 bonds (comparison 1):

| terms | bonded | runs | D02 passes | D04 passes | mean OC of D04 |
|---|---|---|---|---|---|
| D02 and D04 | yes | 34 | 27 | **0** | 0.59 |
| D02 alone | yes | 20 | 20 | **19** | 0.71 |
| D04 alone | yes | 8 | 0 | 8 | 0.71 |
| D02 and D04 | no | 6 | 2 | 2 | 0.59 |
| D02 alone | no | 8 | 8 | 8 | 0.76 |

- **With both, D04's own dihedral fails, and D02 holds both when it is alone.** Eight times a model took D04 out and
  left D02: D04's OC rose each time (0.57–0.63 to 0.70–0.75), and so did D02's. This is what R27's "counts its
  preference twice" says.
- **It costs iterations.** The models kept both for two to six runs, refining the terms around them, before they took
  D04 out. The digest lists only `remove_term` for D04, and the prompt doesn't say why a proper would go.
- **All five TPP runs that passed ended with D02 alone.** The one that never had both passed first, at iteration 7
  together with another.
- **One proper per bond is not a rule.** On TPP's other central bond, THA1–THA2, two propers pass side by side in
  every stable run. On LTRP, two pass on BB0–SC1; on SC1–SC3 a second proper brings both down (0.78 to 0.65).

**The prompt variant `two_propers`** (`evals/phase4/variants.py`) says it as advice that holds for both cases: of two
propers on one central bond, the one whose dihedral fails goes, whatever else the step does.

**Replay** (66 saved questions per model, with `held_apart`, `swap` and RC26; no simulations):

| | saved answers | Opus | qwen4 |
|---|---|---|---|
| one of two propers fails: that one removed | 12 of 37 | **37 of 37** | **31 of 37** |
| both pass, LTRP: none removed | 6 of 6 | 6 of 6 | 6 of 6 |
| the model's own exit4 questions without two propers, TPP left out: same step as saved | – | 11 of 14 | 7 of 14 |

- **It works where it is meant to.** In its six misses qwen4 made a swap and left the proper for later.
- **Nine more questions, TPP's THA1–THA2 with both passing, don't test it:** both models removed a passing proper
  there, but because the step that `held_apart` lists asks for it.
- **It changes qwen4's steps on molecules it isn't about.** qwen4 repeats itself exactly on the same prompt, so the
  text is the cause. On 2T it answered `no_change` instead of the two 1-3 bonds that clear C3, which would lose 2T's
  better label. On GPC it left out an exempt angle, which made gpt-oss's label worse. On LTRP it added one proper
  instead of two, citing the text; Opus did the same there.
- **So the text isn't a candidate for qwen4 as it is.** The same advice from code, in the digest only when one of two
  propers fails, would leave the other molecules' prompts alone, as `held_apart` does. Of the saved questions it would
  change only TPP's and three of LTRP's. Not written: the digest changes are on hold (user, 2026-12-24).

Data: `/local/pcardona/shaker_agent_work/phase4/replay/two/`.

## Comparison 3: 1MNA's narrow angle

**ARO2-CO1-ARO3 fails in all 104 stable runs of 1MNA:** AA 29.4 ± 0.8°, CG at best 30.5 ± 0.9°, OC at most 0.47. It is
the only failing term in 6 of the 13 parameterizations of 1MNA, the baseline's among them.

- **Nothing the policy allows moves it.** The angle ends at 30.5° with its term, without it, and after two
  `shift_ref`.
- **Why:** three distances fix it, and the run reproduces all three.

| | AA | CG (baseline) | OC |
|---|---|---|---|
| CO1–ARO2 | 3.72 ± 0.11 Å | 3.72 ± 0.13 Å | 0.79 |
| CO1–ARO3 | 4.09 ± 0.11 Å | 4.09 ± 0.07 Å | 0.87 |
| ARO2–ARO3 (constraint) | 2.09 ± 0.03 Å | 2.10 ± 0.02 Å | 0.98 |

  A triangle with AA's three mean distances has 30.6° there, not AA's mean of 29.4°. So no set of right distances
  gives the right angle: moving the angle would put a distance off.

**2T's two failing angles are not the same case.** S1-U4-U8 and U4-U8-S5 also have three distances that pass, but
there is a fix: their k is at the cap (R17), and a 1-3 bond across them clears both. They fail in all 24 stable runs
without the bonds (OC 0.50–0.62) and pass in all 10 with them (0.68–0.71). qwen4 found it in three rounds of four,
Opus in all four, under M50. The fix order doesn't name it, so the baseline ends `not_acceptable`.

**For the user, two rule questions** (both tested since: `2026-12-24_two_rule_candidates.md`):
1. **1MNA:** should C3 fail such an angle? Options:
   - as now: 1MNA can't be accepted with this mapping;
   - a justified pass, with a caveat, when the angle's three distances pass *and* no allowed change is left for it, as
     C2 has for SASA. On the saved runs the first condition alone would also cover 2T's angles, which have a fix;
   - a tolerance in degrees: 2° would also pass failing angles of 2T, TPP and LTRP.
2. **2T:** should the fix order name the 1-3 bond across a failing angle whose k is at the cap?

## Comparison 4: a crash that nothing repairs

21 of the runs' iterations crashed. After a crash:

| | times | what followed |
|---|---|---|
| a repair that held | 3 | `set_type10` twice, Opus's `remove_term` of the proper that had crashed once |
| the orchestrator went back (M48) | 10, in 6 runs (13 crashes with the failed repairs) | below |
| it was the last iteration | 5 | – |

The three failed repairs were all `set_type10` on TPP.

- **No model used another quadruplet after going back.** `remove_term` came up once, with changes that crashed again.
- **TPP (qwen4, three runs):** it turned to refinements, and the failing terms went from 20 to 15, 20 to 13 and 14 to
  12.
- **1MNA (gpt-oss, twice):** it brought the undone changes back. Without M63's one at a time it crashed four times in
  a row and gained nothing; with it, twice, and went from 9 to 4 failing terms.
- **1MNA (Opus, once):** `no_change`, which ended the run.
- **Two causes explain 16 of the 21:** TPP's D03 with a 1-3 bond in place of its angle A03, which RC26 refuses; and
  1MNA's 1-3 bond AMD1–ARO1 without the angle AMD1-CO1-ARO1, which crashed in all 8 runs that had it.
- **No new rule:** none of the crashes needed a way out that the agent lacks. Preventing them (RC26) does more than
  repairing.
