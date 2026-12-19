# Phase 2 plan: topology model and policy engine

Approved 2026-12-17; step 1 (topology model) started the same day. Context: `shaker-agent-roadmap.md` sections 6, 6b
and 7; rule rows: `rule-classification.md`.

## What Phase 2 delivers

A Python package, `shaker/agent/`, that can answer three questions without a language model and without
GROMACS:

1. Given the survey, the AA data and the current topology, **what can be changed**, and with what values?
2. **Is a proposed change allowed** by the rules, and if not, which rule does it break?
3. After a run, **does the model pass**, and what is the outcome label?

Phase 3 (orchestrator) and Phase 4 (language model) call it. The existing Shaker modules don't change, with one
exception: the estimator's formatter now also writes a proper dihedral's notes, so that the itp gives the
iteration, rule and reason next to every term (user request, 2026-12-17).

## Decisions

**A. C3 and rigid units.** C3 (and SKILL.md step 6) wants every unimodal term ✓ or ⚠. In LTRP the pair
SC1-SC5 is ✗ (OC 0.52) because the hinge has to constrain it, which M23 accepted. No allowed change can
fix it, so LTRP would always end `not_acceptable`.
*Decided 2026-12-17 (M32, RC10):* terms inside a built rigid unit don't count in C3. Failing ones become a
caveat, so the best label is `accepted_with_caveats`. The hinge's improper still counts, because its
reference and k can be tuned. The frame's constraints, sites, masses and exclusions can't be changed
after iteration 1.

**B. What counts as "improved" or "near a limit".** The roadmap used the standard error, which Shaker doesn't
store. Estimated from our existing 200 ns CG runs, it is mostly below 0.05 points of % AA for SASA (at most
0.33: TPP, bonds only). So almost any gain counted as an improvement, and a ⚠ SASA could rarely be
justified.
*Decided 2026-12-17 (M33):* fixed margins instead.

| used for | margin | effect |
|---|---|---|
| a change improved SASA (C2 justification) | more than 0.5 points of % AA closer to AA than the iteration before | a ⚠ is justified only if neither of the **last two** changes did |
| mean overlap just above 0.50 (C4) | within 0.01 | caveat, still a pass |
| a term's OC just above 0.65 (C3) | within 0.02 | caveat, still a pass |

**C. Angle type 1 or 10.** Whether the AA data call for type 10 is a calculation, but the model had to request
the switch, in both directions.
*Decided 2026-12-17 (M34):* code sets it. An angle becomes type 10 when a dihedral is added through it and at least 1 %
of its AA distribution is at ≥ 140° (R16), and goes back to type 1 when its last dihedral is removed
(R40). Either switch re-estimates the angle from the AA data, so earlier shifts of that angle are lost
and the journal says so. The model keeps `set_type10` only as a repair after a crash or LINCS warnings,
as in SKILL.md step 5, and loses `set_type1`. SKILL.md doesn't change.

**D. Iteration 2 and two-peak angles.** Shaker's current peak detector (2026-12-08) finds two peaks in
several angles that counted as single-peaked when M16 was decided. Two rules then clashed: S15 added the
angle spanning a distorted close pair in iteration 2, but R32 allows no multimodal angle before iteration 3.
*Decided 2026-12-17 (M35, RC11):* R32 holds without exceptions. Such an angle joins the iteration-2 set only
if it is unimodal; a multimodal one is a candidate from iteration 3 on.

## Files

| file | content | reuses |
|---|---|---|
| `topology.py` | The molecule as data: beads, terms, virtual sites, exclusions, rigid units. Each term keeps its iteration, rule and reason. Writes the itp; saves and loads as JSON | `write_initial_CGitp`, the estimator's formatter |
| `tags.py` | Thresholds, candidate list with IDs, tags (`obvious`, `flat`, `close_pair`, …), iteration-2 set, alternative coordinates, comparison targets | Phase 0 `extras.py` and `scenarios.py` |
| `build.py` | The numbers: new terms, `shift_ref`, `scale_k`, angle types | estimator term records |
| `constructions.py` | What iteration 1 builds in full: rigid units (hinge or triangle) and divide and conquer | `rigid_units`, `vsite_frames`, the virtual-site generators, the script that built NAPH and 2T |
| `policy.py` | The checks: is each action allowed now, and is the resulting topology valid | Phase 0 `check_actions` |
| `criteria.py` | Gates G1–G3, criteria C1–C5, outcome labels | `iteration_history` records |

## How a change is checked

1. Check each action on its own: right stage, and the evidence it needs from earlier iterations (for
   example, an exclusion needs an angle and a 1-3 bond tried first).
2. Apply all actions of the step to a copy of the topology, with the values from `build.py`.
3. Check the resulting topology: constraints per bead, no dihedral without its angles, no constraint on
   a virtual site, and so on.
4. If anything fails, **the whole step is rejected**. Each message names the rule, the terms and why, so
   the model can correct its answer. Nothing is half-applied.

Checking the result, not only the request, replaces the harness's bookkeeping of what else the same step
adds or removes.

Two choices stay at the default in Phase 2, and `start_topology` accepts another value so Phase 4 can offer
them to the model: the frame (first buildable line of `vsite_frames`) and beads attached to a large
rigid core (not joined, X06).

## Where each rule goes

| file | rows |
|---|---|
| `topology.py` | R01, R04, R34, S01, S13 (the itp is rewritten every iteration) |
| `tags.py` | R12, R15, R21, R24 (tag), R27, R29, R32 (tag), R37, R39, S03–S08, S11 (list), S15, X01, X09 (targets) |
| `build.py` | R07–R09, R14, R16 and R40 (type), R17 (cap), R23, R35, R36, X04 |
| `constructions.py` | R03, X02, X03, X08, X09 (what to watch) |
| `policy.py` | R02, R05, R10, R11, R13, R16–R20, R21 (warning), R22, R24, R25, R28, R30–R32, R41, S06 (warning), S09, S10 (10 iterations), S11, X02, X04, X05, X08 |
| `criteria.py` | R33, S02, S10, S12, X01 and X07 (G2), X10 |
| later phases | R06, R26, R38, X06, X09 (choice): prompts. S14: notebook only |

## Order of work

Each step ends with its tests passing, for you to review.

1. **Topology model. Done 2026-12-17.** `topology.py` writes three of our own itps again, term by term: the
   BasicParam estimator itp (instead of TPP, whose estimator itp has no type-10 angle), the NAPH hinge and
   the 2T divide and conquer. Saving and loading gives the same topology. Checked once outside the test
   suite: `gmx grompp` accepts the written files, and its run inputs match the originals' except for the
   random seed and, in NAPH, constraint lengths rounded to 0.001 nm (`phase2/grompp_check.py`, outside the
   repo).
2. **Tags and candidates. Done 2026-12-17.** Same candidates, IDs and tags as the frozen 1MNA, GPC and TPP
   fixtures, except `multimodal` and `flat` hints: the fixtures keep those of the old peak detector, the
   code uses Shaker's current one (`evals/phase0/README.md`). The tests run on the AA and iteration-1 CG
   histograms of the same runs (`evals/phase0/fixtures/*.npz`, moved there from `tests/data/distributions/` in step 6). X01 needed no code: `rigid_units` tags the
   units. Decision D came out of this step.
3. **Values and checks. Done 2026-12-17.** One accepted and one rejected case per rule
   (`tests/test_agent_policy.py`, `tests/test_agent_build.py`), and the iteration-1 topologies of 1MNA, GPC
   and TPP come out of the policy as in the runs behind the fixtures. Choices where the rules left room:
   - the stages limit which terms can be *added*; a term that is already there can be corrected or removed in
     any iteration;
   - the iteration-2 set is binding (M13): leaving out one of its angles is an error, unless an angle that fixes
     the same geometry goes in. Two angles on the same geometry are an error in iteration 2 (R20); choosing the
     one R21 doesn't prefer is a warning. The Phase 0 D2 prompt still calls the second one optional; to settle
     in step 6;
   - a correction that would change nothing (k at the cap, width already right) is an error, as is correcting an
     angle that the same step switches to another type;
   - what was already wrong before a step is a warning, so a step is only judged on what it changes;
   - R32 also covers bonds in iteration 1. No bond of the molecules checked (1MNA, GPC, TPP, BasicParam, NAPH, 2T,
     LTRP) has two peaks; one that did would be refused;
   - the frame choice (X02) is checked by `check_frame`, which step 4 uses; X08 is checked here only for bonds
     between fragments;
   - added later the same day (M36): a step that leaves the molecule in more than one piece is rejected (R41).

   Compared once with the Phase 0 checker at iteration 3 (`phase2/compare_policy.py`, outside the repo), with the
   fixtures' tags: 395 single actions, 376 agree; 14 454 pairs (without
   those whose two actions both fail on their own), 13 990 agree, and 416 of the others contain a single action
   that already differs. What differs:

   | the new policy | why |
   |---|---|
   | accepts a dihedral over a type-1 angle that reaches 140° | code switches the angle (M34) |
   | rejects `set_type10` on an angle without a dihedral | M34; it is only a repair (the comparison assumed an unstable last run, which it also needs) |
   | rejects corrections without effect or on an angle that is estimated again | see above; the harness only marked them as without effect, or not at all |
   | rejects a 1-3 constraint that closes a triangle around an angle, and a removal that leaves a dihedral without its angle | the harness missed some of these cases, because it looked at the request and not at the result |
   | accepts replacing a term (remove and add) and an angle in a triangle that the same step opens | idem |
   | rejects removing and correcting the same term | makes no sense |

4. **Iteration 1 for virtual sites. Done 2026-12-17.** `start_topology` gives the topology before the first
   action; the other bonds of iteration 1 are actions like any other. Tests on small made-up molecules with a
   written trajectory (`tests/test_agent_constructions.py`). Checked once outside the test suite: NAPH, 2T and LTRP built
   from their AA data give the same itps as the runs we already have, line by line (constraint lengths to 0.001
   nm), and `gmx grompp` accepts them (`phase2/start_check.py`, `start_grompp.py`). Choices where the rules left
   room:
   - the stages still hold inside a divide-and-conquer link. A borderline torsion waits for iteration 4 (R24) and a
     flat one gets no term. A multimodal linking angle waits for iteration 3 (R32), and so does a torsion if one
     of its own angles is multimodal. They are candidates from the start, so every run measures them;
   - two fragments linked through more than one pair of beads still get one linking angle each: the closest to
     linear of all of them;
   - another frame than the first one needs a reason and has to pass `check_frame`. Each unit keeps its worst
     reconstruction error and the reason, for the report.
5. **Gates, criteria and labels. Done 2026-12-18.** One test per gate, criterion and label, each with a
   missing-data case that must give `unknown`, never a pass (`tests/test_agent_criteria.py`). Choices where
   the rules left room:
   - a `Run` keeps what the history records already hold: runSim's result, the SASA and the mean overlap;
   - C1 is `unknown` if the production run is shorter than the shipped one (200 ns, read from `prod.mdp`);
     a longer one counts;
   - C2 counts as a change any run whose topology differs from the one before. It assumes each change passed
     the policy;
   - C3: an exempt multimodal term is a caveat only if ✗, because its mean isn't a target (R32). An exempt
     term inside a rigid unit is a caveat if ✗ or `mean-off`;
   - `accepted` needs N clean reruns of the final itp (M10: 3 in dev, 1 in production). With fewer, the outcome
     stays open and says to rerun;
   - a rigid unit with no buildable frame already stops in `start_topology`, so G2 doesn't see it;
   - the `failed` label and oscillation (P6) are left to the orchestrator (Phase 3).

   Applied once to our existing runs (`phase2/review/review.py`, outside the repo): 1MNA, GPC and TPP
   (bonds only, estimator, target), the NAPH hinge, three 2T versions and the LTRP hinge. No run gets a label
   on its own: C5 needs an earlier iteration and acceptance needs reruns. C3 counts every candidate (M37).
6. **One copy of the rules. Done 2026-12-18.** The Phase 0 harness
   (`evals/phase0/scenarios.py`) builds the agent's candidates, topology and policy from each fixture and takes
   from them the tags, the iteration-2 set, same-geometry pairs and R21, the verdict on D1–D3 answers, the actions
   the policy allows, C3 and G1. `extras.py` is deleted. `build_fixtures.py` takes its tags from the agent's
   candidates and builds the same fixtures as before, byte for byte. The AA histograms moved from
   `tests/data/distributions/` to `evals/phase0/fixtures/`. Checked once (`phase2/step6/`, outside the repo):
   - D1, D2 and D4 digests are unchanged, and so are the verdicts on every recorded D1 and D4 answer;
   - the fixtures keep their `multimodal` hints (the peak detector of the day they were frozen), so the rules see
     what the digests show;
   - D3 changed where decision C and step 3 said it would: no `set_type1`, `set_type10` only as a repair, code sets
     the angle types (prompts and action list), and the "actions policy allows" column follows the policy. Of 1 217
     recorded D3 answers, 1 039 were accepted before and 447 now (`evals/phase0/README.md`);
   - D2 follows R20 (user decision): of two angles on the same geometry, only the one R21 prefers goes in; the other
     waits for iteration 3. The D2 prompts called it optional before. Re-scoring, 161 recorded D2 answers that were
     accepted are now rejected (1MNA 66, TPP 95).
   - the `later` snapshots are rebuilt with the agent (user decision): the old ones had angle types code would change at
     the next step (1MNA A02, GPC A01–A03 type 1 under an improper; TPP A09 type 10 only because of the flat D07). Now
     the reference's term list goes in through `apply_step` and the policy (TPP loses D07), each was run again for 200 ns
     (all clean) and only that part of the fixtures was re-frozen. With these, 630 of the 1 217 recorded D3 answers are
     accepted.
   - Phase 0 re-run with the three models (2026-12-18, `evals/phase0/results/2026-12-18_phase2_rerun.md`): Opus
     250/250, qwen4 246/250, gpt-oss 230/250. D2 tagged, D3 tagged and D3 objections are 100 % for all three, apart from
     one gpt-oss D3 objection answer. The misses are mostly raw D2. After a wording fix in `D2_raw.md` ("joined by a bond
     or a constraint"), raw D2 went from 14/30 to 24/30 for gpt-oss and from 26/30 to 29/30 for qwen4.

## Not in Phase 2

Running simulations, project folders, the journal file and the objection flow (Phase 3); prompts and
model calls (Phase 4); type 10 triggered by the CG angle distribution (M18 candidate, until a run needs
it); open questions O9–O12.

## Done when

- every I, C, T and G row above has a test, and so has every gate, criterion and label;
- the three known itps are reproduced;
- the full test suite and ruff pass.

Met 2026-12-19 (`shaker-agent-roadmap.md` 7a5). Every row has a test, and the tests of 14 rows that didn't name their
row now do. The `failed` label is left to Phase 3 (step 5).
