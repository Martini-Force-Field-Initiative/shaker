# Phase 2 plan: topology model and policy engine

Draft for review, 2026-12-17. No code is written yet. Context: `shaker-agent-roadmap.md` sections 6, 6b
and 7; rule rows: `rule-classification.md`.

## What Phase 2 delivers

A Python package, `shaker/agent/`, that can answer three questions without a language model and without
GROMACS:

1. Given the survey, the AA data and the current topology, **what can be changed**, and with what values?
2. **Is a proposed change allowed** by the rules, and if not, which rule does it break?
3. After a run, **does the model pass**, and what is the outcome label?

Phase 3 (orchestrator) and Phase 4 (language model) call it. The existing Shaker modules don't change.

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

**C. Angle type 1 or 10 (open).** Whether the AA data call for type 10 is a calculation, but today the model
has to request the switch, in both directions.
*Proposal:* code sets it. An angle becomes type 10 when a dihedral is added through it and at least 1 %
of its AA distribution is at ≥ 140° (R16), and goes back to type 1 when its last dihedral is removed
(R40). Either switch re-estimates the angle from the AA data, so earlier shifts of that angle are lost
and the journal says so. The model keeps `set_type10` only as a repair after a crash or LINCS warnings,
as in SKILL.md step 5, and loses `set_type1`. SKILL.md doesn't change.

## Files

| file | content | reuses |
|---|---|---|
| `topology.py` | The molecule as data: beads, terms, virtual sites, exclusions, rigid units. Each term keeps its iteration, rule and reason. Writes the itp; saves and loads as JSON | `write_initial_CGitp`, the estimator's formatter |
| `tags.py` | Thresholds, candidate list with IDs, tags (`obvious`, `flat`, `close_pair`, …), iteration-2 set, alternative coordinates, comparison targets | Phase 0 `extras.py` and `scenarios.py` |
| `build.py` | The numbers: iteration 1 (bonds, hinge or triangle, divide and conquer), new terms, `shift_ref`, `scale_k` | estimator term records, virtual-site generators, the script that built NAPH and 2T |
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

Two choices stay at the default in Phase 2, and `build.py` accepts another value so Phase 4 can offer
them to the model: the frame (first buildable line of `vsite_frames`) and beads attached to a large
rigid core (not joined, X06).

## Where each rule goes

| file | rows |
|---|---|
| `topology.py` | R01, R04, R34, S01, S13 (the itp is rewritten every iteration) |
| `tags.py` | R12, R15, R21, R24 (tag), R27, R29, R32 (tag), R37, R39, S03–S08, S11 (list), S15, X01, X09 (targets) |
| `build.py` | R03, R07–R09, R14, R16 and R40 (type), R17 (cap), R23, R35, R36, X02–X04, X08 |
| `policy.py` | R02, R05, R10, R11, R13, R16–R20, R22, R24, R25, R28, R30–R32, S06 (warning), S09, S10 (10 iterations), S11, X02, X04, X05, X08 |
| `criteria.py` | R33, S02, S10, S12, X01 and X07 (G2), X10 |
| later phases | R06, R26, R38, X06, X09 (choice): prompts. S14: notebook only |

## Order of work

Each step ends with its tests passing, for you to review.

1. **Topology model.** Tests: rebuild three of our own itps (TPP from the estimator, the NAPH hinge, the
   2T divide and conquer) and compare every term, site and exclusion; save and load. Also, once, outside
   the test suite: `gmx grompp` accepts the three rendered files.
2. **Tags and candidates.** Test: same tags as the frozen 1MNA, GPC and TPP fixtures.
3. **Values and checks.** Tests: one accepted and one rejected case per rule in `policy.py`. Also, once:
   compare with the Phase 0 checker on every single action and every pair of actions for the three
   molecules, and explain each difference. Expected differences are the rules the harness never checked
   (stages, R10, R30, virtual sites), decision C, and R22, where the harness counts two neighbouring
   beads as bonded even if the topology has no bond between them.
4. **Iteration 1 for virtual sites.** Tests on small synthetic molecules. Also, once: NAPH, 2T and LTRP
   rebuilt from their AA data give the same frames, sites and terms as the runs we already have.
5. **Gates, criteria and labels.** One test per gate, criterion and label, each with a missing-data case
   that must give `unknown`, never a pass. Also, once: apply them to our existing runs and review the
   labels together.
6. **One copy of the rules.** The Phase 0 harness imports tags and checks from `shaker/agent/` and its
   own copies are deleted. The scenario texts must not change, except where decision C removes
   `set_type1`.

## Not in Phase 2

Running simulations, project folders, the journal file and the objection flow (Phase 3); prompts and
model calls (Phase 4); type 10 triggered by the CG angle distribution (M18 candidate, until a run needs
it); open questions O9–O12.

## Done when

- every I, C, T and G row above has a test, and so has every gate, criterion and label;
- the three known itps are reproduced;
- the full test suite and ruff pass.
