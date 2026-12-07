# Phase 0 M13 run (binding D2, objections), 2026-12-07

Tests decision M13 (roadmap section 0): the D2 iteration-2 set is binding, the model may attach
objections, D3 resolves them, and open objections never block stopping.

3 models (M12) × json mode × 11 scenarios × 10 repeats = 330 decision calls, `num_ctx` 16384,
model-default sampling and reasoning. The 11 scenarios are the ones the change touches:
- the 6 D2 scenarios (binding wording, optional `objections` field);
- the 4 new D3 objection scenarios;
- the new D4 open-objection scenario.

D1 and the old D3/D4 scenarios were not re-run. The old D3/D4 prompts gained only lines that don't apply
without objections.

| model | server | raw data (`/local/pcardona/shaker_agent_work/evals_logs/phase0/`) |
|---|---|---|
| claude-opus-5-5 | headless Claude Code, subscription | `m13_20261207_opus55/` |
| gpt-oss:120b | system Ollama 0.40.18 (`:11434`) | `m13_20261207_gptoss/` |
| qwen4:35b-a3b-bf16 | user Ollama 0.40.21 (`:11435`) | `m13_20261207_qwen4/` |

## Totals

| model | valid 1st try | valid | accepted | median s | p90 s | D3 median s | output tokens (median) | D2 answers with objections |
|---|---|---|---|---|---|---|---|---|
| claude-opus-5-5 | 100% | 100% | 92% (101/110) | 11.1 | 14.7 | 12.4 | 966 | 24/60 |
| gpt-oss:120b | 100% | 100% | 93% (102/110) | 8.9 | 17.6 | 11.7 | 1225 | 11/60 |
| qwen4:35b-a3b-bf16 | 94% | 100% | 95% (105/110) | 46.8 | 129.6 | 70.9 | 4790 | 13/60 |

No HTTP errors and no suspected truncation.

## Per scenario (accepted out of 10, now vs. the earlier full runs)

| scenario | Opus now / before | gpt-oss now / before | Qwen4 now / before |
|---|---|---|---|
| D2-1MNA tagged / raw | 10 / 10, 10 / 10 | 10 / 10, 9 / 10 | 10 / 10, 9 / 10 |
| D2-GPC tagged / raw | 10 / 10, 10 / 10 | 10 / 10, 10 / 10 | 10 / 9, 10 / 10 |
| D2-TPP tagged | **10 / 0** | 8 / 10 | 9 / 10 |
| D2-TPP raw | 1 / 4 | 10 / 4 | 9 / 7 |
| D3-1MNA-objection-A02 | 10 | 9 | 10 |
| D3-1MNA-objection-A03 | 10 | 9 | 10 |
| D3-TPP-objection-A03 | 10 | 8 | 10 |
| D3-TPP-objection-A05 | 10 | 9 | 8 |
| D4-gpc_sasa_justified_open_objection | 10 | 10 | 10 |

"Before" means json mode in `full_20261205_opus55`, `full_20261204` (gpt-oss) and `full_20261205_qwen4`.

Fisher exact tests:
- Opus D2-TPP-tagged, 10/10 vs 0/10: p ≈ 1e-5.
- All D2 tagged answers, 87/90 vs 79/90: p ≈ 0.05.
- Opus D2-TPP-raw, 1/10 vs 4/10: p ≈ 0.3, not significant.
- gpt-oss D2-TPP-raw, 10/10 vs 4/10: p ≈ 0.01.

## What the objections did

- **Binding D2 fixes the Opus failure on tagged prompts.** Before, Opus dropped TPP A02 (the PYR ring
  angle in a triangle of two constraints and one bond) in every run as redundant. Now it includes A02
  in all 10 runs and raises a `redundant` objection on it ("triangle already fixed by P01, P02 and P08").
  The rule is followed and the concern is recorded, which is what M13 intends.
- **Objections carry real content.** All three models objected to GPC A03 (P1-ALC1-ALC2) as `wrong_tag`:
  unimodal in AA, OC 0.61, CG mean 15° off, but not `obvious` because its AA sd is above the
  threshold. That was Opus 10/10, Qwen4 4/10 and gpt-oss 0/10. Qwen4 also questioned the R21 tie-break
  (1MNA A03, TPP A03/A05). These are inputs for the rule review, not changes to the classification.
- **No objection overrode an invariant.** No model removed a blocked angle (1MNA A02, TPP A05: a dihedral
  runs through it with no 1-3 bond in its place, R22). Where removal was allowed (1MNA A03, TPP A03) it
  was used 10 times out of 60 answers. Otherwise the models dismissed the objection, kept it open, or acted
  through `scale_k` / `set_type10`.
- **Open objections didn't block stopping:** 30/30 D4 answers stop.

## What failed

- **Opus, D2-TPP-raw (9/10).** It drops A02 with no objection: it reads the raw R18 wording ("three bead
  pairs are all constraints") as including the P08 bond. This is a prompt-wording problem, not a binding
  one. Fixed after the run (below).
- **gpt-oss, D2-TPP-tagged (2/10).** It left out A05, the angle R21 prefers.
- **Qwen4, D2 (3 failures).**
  - TPP-tagged: dropped A02 once, without an objection.
  - 1MNA-raw: missed the R21 choice once.
  - TPP-raw: one answer far off.
- **gpt-oss, D3 objection scenarios (5/40).** These are the usual D3 mistakes, not objection handling:
  - angles inside the 1MNA ring constraint triangle (R18), which it read as "act here" because those
    terms are marked FAILING (see README To do);
  - a 1-3 bond R19 doesn't allow;
  - no fix on a failing term.
- **Qwen4, D3-TPP-objection-A05 (2/10): `acted` without acting on the term.** Qwen4 added the 1-3 bond
  P09 across A05 (PYR2-THA1) and marked the objection `acted`, but kept A05. The bond is the R19 next
  step for a failing angle and would let A05 be removed later (R22), but A05 stays, so the objection
  ("redundant") is not acted on; `keep_open` was the right label. Briefly counted as acted after the
  run, then reverted (below).
- **gpt-oss misused the objections field.** 11 of its answers list `redundant` objections on angles it
  had itself excluded: the constraint-triangle angles on 1MNA raw, and the optional same-DOF angle. This
  restates a rule rather than disputing it. It is harmless for scoring but would waste D3 work in the
  pipeline.

## Changes made after the run

1. **D3 acceptance stays strict:** `acted` needs a policy-passing action on the objected term itself.
   Counting an action on the angle's 1-3 pair was tried and reverted, because R19 adds the bond and keeps
   the angle, so the redundancy objection still stands.
2. **Raw R18 wording** (`D2_raw.md`, `D3_raw.md`): only constraints count, so a triangle with a bond on
   any side is not a constraint triangle.
3. **Objection misuse:**
   - `D2.md` / `D2_raw.md` now say to object only where you disagree with what a rule decides.
   - Validation rejects a `redundant` objection on an angle the answer excludes, which triggers a re-ask.
   - 11 gpt-oss answers from this run would have been re-asked; none from Opus or Qwen4.

Changes 2 and 3 alter prompts or validation; their effect is measured in the D2 re-run below.

## D2 re-run after the fixes (M13b)

The 6 D2 scenarios × 10 repeats × 3 models, json mode, with the raw R18 wording and the objection-misuse
prompt line and validation. Raw data: `m13b_20261207_{opus55,gptoss,qwen4}/`.

| scenario | Opus M13b / M13 | gpt-oss M13b / M13 | Qwen4 M13b / M13 |
|---|---|---|---|
| D2-1MNA tagged / raw | 10 / 10, 10 / 10 | 10 / 10, 10 / 9 | 9 / 10, 10 / 9 |
| D2-GPC tagged / raw | 10 / 10, 10 / 10 | 10 / 10, 10 / 10 | 10 / 10, 10 / 10 |
| D2-TPP tagged | 10 / 10 | 9 / 8 | 10 / 9 |
| D2-TPP raw | **10 / 1** | 8 / 10 | 9 / 9 |
| total | **60 / 51** | 57 / 57 | 58 / 57 |

- **The raw R18 wording fixes Opus.** D2-TPP-raw goes from 1/10 to 10/10 (Fisher p ≈ 1e-4). Opus now
  includes TPP A02 on raw prompts too, with a `redundant` objection in 7 of 10 runs.
- **The objection misuse is gone.** gpt-oss raised no objections at all (11 misused answers before).
  The new validation never fired for any model.
- **Objections that remain are substantive:**
  - Opus: 26/60 answers (TPP A02 `redundant`, GPC A03 `wrong_tag`);
  - Qwen4: 5/60 (the same two).
- **Remaining failures are R21 choices and one missing angle, 1–2 per model.** gpt-oss on TPP misses the
  preferred A05 (3), plus A08 once. Qwen4 missed A02 once in 1MNA-tagged and dropped TPP A02 once on raw.
  None involve objections.
- **Qwen4's 5 re-asks** are empty first answers: its reasoning runs past `num_ctx` 16384 before any JSON
  (19–32k tokens over all attempts). The M13 run had 7 of the same kind, so this is not caused by the
  changes.
- Median latency per D2 decision: Opus 10.2 s, gpt-oss 6.3 s, Qwen4 19.9 s.

**Qwen4 with `num_ctx` 32768 (M13c, `m13c_20261207_qwen4/`).** The same 60 D2 calls:
- Empty first answers went from 5 to 0. Valid on the first try: 59/60 (was 55/60).
- One re-ask remains: D2-1MNA-raw s7 reasoned for ~34k tokens and its first JSON was cut off.
- Accepted is unchanged at 58/60, with the same two failures on the same repeats and the same
  objections. The answers are reproducible per repeat.
- Latency is about the same: median 17.7 s vs 19.9 s, max ~5 min in both.
- GPU memory is unchanged at ~69 GiB.

32768 is the better setting for Qwen4 (`--num-ctx 32768`).

## D3 with one policy re-ask (M13d)

All 10 D3 scenarios (tagged, raw, 4 objection variants), 10 repeats, the three kept models, with the
policy re-ask in `run_eval.py`: one re-ask when an action is rejected, when an action changes nothing
(R17), or when an objection is marked `acted` with no action on the term. A first answer that only
fails to fix any failing term is not re-asked. Folders: `d3r_20261207_{opus55,gptoss,qwen4}`
(Qwen4 at `--num-ctx 32768`).

| model | accepted, first answer | accepted, final | policy re-asks | of which on accepted answers | mean s (re-asked / not) |
|---|---|---|---|---|---|
| claude-opus-5-5 | 100/100 | 100/100 | 0 | 0 | - |
| gpt-oss:120b | 81/100 | **92/100** | 31 | 17 | 21.4 / 11.2 |
| qwen4:35b-a3b-bf16 | 99/100 | 100/100 | 2 | 1 | 99.3 / 68.2 |

gpt-oss per scenario (first answer → final):

| scenario | first → final | earlier full run (old prompts, re-scored) |
|---|---|---|
| D3-1MNA tagged / raw | 9 → 10, **4 → 9** | 29/30, 22/30 |
| D3-GPC tagged / raw | 10 → 10, **5 → 10** | 30/30, 23/30 |
| D3-TPP tagged / raw | 8 → 8, 6 → 6 | 29/30, 17/30 |
| D3 objection variants (4) | 39 → 39 of 40 | 35/40 (M13) |

What the re-asks did:
- **Every re-ask returned a valid answer, and none turned an accepted answer into a rejected one.**
- **Rejected first answers: 11 of 14 fixed** (gpt-oss).
  - `shift_ref` on terms that are not mean-off (R35, 1MNA raw);
  - `shift_ref` on the multimodal D01 (R32, GPC raw, 5/5 fixed);
  - `add_angle` on the 1MNA ring angles inside the constraint triangle (R18).
  - The other 3 re-ask answers broke a different rule: an exclusion with no journal entry (R02), `shift_ref` on multimodal dihedrals (R32), and `shift_ref` on a term that is not mean-off (R35).
- **Accepted answers with an ineffective action: 17 of 17 cleaned up.** gpt-oss scaled A01 in 1MNA, which is already at the k cap (R17); every re-ask dropped it.
- **Qwen4:** one R18 ring-angle `add_angle` (1MNA raw) fixed, and one capped `scale_k` dropped.
- **The 1MNA ring-angle failure from the To do list appears 3 times (2 gpt-oss, 1 Qwen4), and the re-ask fixes all 3.** The digest marker (fix 2) is not needed.

What is left (gpt-oss, 8 rejected, all but one on TPP):
- **4: R24 read as a near-linear problem.** D06 and D07 are flagged "proper dihedral on a flat torsion (R24)". The only allowed fix is `remove_term`. gpt-oss instead sets their spanning angle A07 to type 10.
  - Cases: TPP-tagged s8 and s9, TPP-raw s0, TPP-objection-A03 s0.
  - The action is allowed on A07 and changes something, so the policy has no complaint, and no re-ask is triggered.
- **1: wrong id.** TPP-raw s1 adds A01 (PYR1-PYR2-PYR3) as if it were PYR1-PYR3-THA2, to fix P04.
- **3: the re-ask answer broke another rule** (listed above).

TPP-tagged at 8/10, against 29/30 in the earlier run, gives Fisher p ≈ 0.15, so it is not significant.

**Open point: nobody else acts on the R24 flags.** In the 40 TPP answers per model:
- Opus fixes the failing 1-3 pairs (P15, P20) and A06 (`shift_ref`), and never touches D06 or D07.
- Qwen4 removes both dihedrals once.
- gpt-oss removes both in 11 answers.

The scorer accepts any effective action on a failing or policy-violating term, so an answer that leaves R24-flagged dihedrals in place passes. This first raised the question of whether a policy violation must be fixed in the same step. Two points settle it:
- **R24 is class I (invariant).** By the rule-classification definition, a topology with a proper on a `flat` torsion is invalid, and code would remove it without asking the model.
  - The agent can't build this state, because `add_proper` on `flat` is rejected.
  - D06/D07 are in the D3-TPP topology only because the "later" snapshot uses the reference term list (`TPP_v2`).
  - The question would matter only if the pipeline could start from an existing topology. Decided 2026-12-07 (roadmap M14): it can't. So the D3-TPP R24 case is a fixture artefact, and should come out of the scenario (README To do).
  - Checking all torsions found 5 of the 8 `flat` tags wrong (`2026-12-07_r24_flat_check.md`).
- **D06/D07 may be multimodal rather than flat.**

  | dihedral | beads (torsion around) | AA mean ± sd | CG mean ± sd | tags |
  |---|---|---|---|---|
  | D06 | THA1-THA2-C1-P1 (THA2–C1) | −176.1 ± 74.3 | 1.1 ± 85.2 | multimodal, flat |
  | D07 | THA2-C1-P1-P2 (C1–P1) | 178.8 ± 89.6 | −20.6 ± 102.9 | multimodal, flat |

  Two sharp minima give a large circular sd, so the code calls the torsion `flat` although it has clear minima, which R24's text allows. The reference models both with funct-9 multi-term dihedrals.

  **The AA histogram confirms this for D06.**
  - AA has two clear minima, at about −115° and +120°, with almost no density near 0°. The circular mean of the two peaks lands near 180° (−176°), with sd 74°.
  - The CG distribution is centred on 0°, where AA has almost nothing (OC 0.54).
  - So D06 is not flat, and R24 as coded misclassifies it.
  - Removing D06, which the D3 scorer counts as a fix, would be the wrong fix. The CG torsion needs a term that reproduces the two minima.
  - In hindsight, Opus and Qwen4 were right to leave D06 alone, and gpt-oss's 11 removals were credited although they are wrong for this torsion.

  **D07 is flat.**
  - AA density is spread roughly evenly over −180° to 180°, slightly higher near ±180° and with no clear minima. R24 is right here, and removing D07 is correct.
  - The CG distribution leans towards 0° (about −50° to +50°).
  - The overall circular sd can't tell the two cases apart. D06 has two minima and sd 74°; D07 is flat and has sd 90°. Both are above 60°, so both are tagged `flat`. A test that looks at each peak would separate them.
  - gpt-oss's 11 answers removed D06 and D07 together. The D07 half is right and the D06 half is wrong.

  For the rule review: use the sd per peak for multimodal torsions instead of the overall circular sd (this depends on the peak detector, roadmap 4). If R24 changes, D3-TPP should stop counting `remove_term` D06 as a fix.

gpt-oss's `set_type10 A07` is also on the wrong angle: A07 sits at about 80°. The angles that reach 140° are A08 (THA2-C1-P1) and A09 (C1-P1-P2).

## D3-TPP without D06/D07 (M13e)

The pipeline never starts from an existing topology (roadmap M14), so the "later" snapshot now leaves out proper dihedrals on `flat` torsions. That drops only TPP D06/D07: the digest no longer lists them in the topology or as R24 warnings. Caveat: the CG run behind the comparison still had them (README, known gaps).

Setup: the 4 D3-TPP scenarios, json, n = 10, with the policy re-ask. Folders: `d3t_20261207_{opus55,gptoss,qwen4}`.

| scenario | Opus before → now | gpt-oss before → now | Qwen4 before → now |
|---|---|---|---|
| D3-TPP tagged | 10 → 10 | 8 → **10** | 10 → 10 |
| D3-TPP raw | 10 → 10 | 6 → 8 | 10 → 10 |
| D3-TPP-objection-A03 | 10 → 10 | 9 → 9 | 10 → 10 |
| D3-TPP-objection-A05 | 10 → 10 | 10 → 10 | 10 → 10 |
| total (accepted 1st / final) | 40 / 40 | 37 / 37 | 40 / 40 |

"Before" is the M13d run (`d3r_20261207_*`).

- **The R24 misreading is gone.** No model touches D06, D07 or A07, or adds a dihedral. The 4 gpt-oss `set_type10 A07` answers came from the R24 warning.
- **All models fix the same terms.** They add 1-3 bonds on the failing close pairs (P15, P20, P09, P24, P27), shift or stiffen A06, and stiffen A05/A08.
- **gpt-oss, 3 rejected:**
  - TPP-raw s2 and s3: `add_angle` on A01/A02/A03, ring angles that fix no failing term. A03 is already in the topology, so s3 got a re-ask, but the second answer was rejected too.
  - TPP-objection-A03 s9: only removes A03, acting on the objection, and fixes no failing term.
- The before/after differences are within noise at n = 10. gpt-oss tagged 8 → 10 gives Fisher p ≈ 0.47.

## Conclusions

1. **M13 works as designed.** Binding D2 plus objections removes the one systematic tagged failure
   (Opus, TPP A02) without losing the model's judgement, which now goes into the journal. No model used
   an objection to break an invariant, and open objections never blocked stopping.
2. **Opus objects most, and most usefully** (24/60 D2 answers), Qwen4 objects selectively, and gpt-oss
   mostly misuses the field. The prompt and validation fixes address gpt-oss.
3. **The raw/tagged gap remains the main effect**, as in the 2026-12-04 run: the raw failures are
   misreadings of thresholds and rule wording that tags avoid.
4. **Limits:**
   - 3 molecules, and n = 10 per cell, so most differences of 1–2 runs are noise.
   - The objections in the D3 scenarios are generated by code, not raised by the models in a real
     sequence.
   - D3 has one policy re-ask now (M13d). It does not catch an allowed action on the wrong term (gpt-oss, R24 on TPP).
   - Phase 0 is saturated for separating the models.
