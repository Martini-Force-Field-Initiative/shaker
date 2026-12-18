# Phase 0: decision-level evaluation harness

Measures how well a model makes the agent's bounded decisions (roadmap `plans/shaker-agent-roadmap.md`,
sections 6, 6b, 7, 7b) before any agent code exists. Each call is one decision on frozen data from real
200 ns runs; the answer is checked against the skill rules as reviewed in `plans/rule-classification.md`.
Reference topologies are never used as answers (M4/M5).

## Files

| file | what it is |
|---|---|
| `build_fixtures.py` | Freezes one JSON per test molecule from the AA reference and existing CG runs. Uses Shaker for neighbours, rings, measurements, hints, comparisons, overlap, SASA and the estimator. |
| `extras.py` | The few things Shaker doesn't return yet ("reaches 140°", estimator values as data, review thresholds). Each item names where it moves (Phase 1 S3/S4, Phase 2 policy). Link provenance, neighbours, rings and chain paths now come from `shaker.bead_neighbours` (S1). |
| `fixtures/*.json` | 1MNA, GPC, TPP: candidates (pairs, chain angles, chain dihedrals) with AA statistics and tags, plus two snapshots: `iteration1` (bonds only) and `later` (estimator topology for the reference's term list; TPP with the new type-10 rule). |
| `scenarios.py` | 25 scenarios: digest shown to the model, output schema, semantic validation, acceptance check, and the D3 policy checker. |
| `prompts/` | System prompt and one instruction file per decision point; `*_raw.md` variants state the thresholds instead of showing code tags. |
| `llm.py` | One decision call via LiteLLM in `json` (response_format json_schema) or `tool` (one `submit_decision` tool) mode; schema + semantic validation with up to 2 re-asks; Ollama 5xx retries; token counts and a truncation check. Local models only. |
| `run_eval.py` | Runner: model × mode × scenario × seed → `results.jsonl` and `summary.md` (default output under `/local/pcardona/shaker_agent_work/evals_logs/phase0/`). "Seed" is the repeat index (`--n` repeats) and is passed to Ollama as the sampling seed, so Ollama runs are reproducible per repeat. Claude Code has no seed, so Opus repeats are independent. D3 answers get one policy re-ask (below). |

## Scenarios

| id | decision | what is checked |
|---|---|---|
| D1-{1MNA,GPC,TPP} | bonds for iteration 1, among neighbour pairs and close non-neighbour pairs | every chemically bonded pair included; no non-neighbour pair (R05) |
| D2-{mol}-{tagged,raw} | angles for iteration 2, from the bonds-only run | only angles in the iteration-2 set (unimodal, and either stiff and not reproduced or spanning a distorted close pair; never in a constraint triangle), all of them included, R21 preference in same-DOF pairs. The set is binding (M13); optional objections are validated (candidate ids, fixed codes, one per id, no `redundant` objection on an angle the answer excludes) but not scored |
| D3-{mol}-{tagged,raw} | diagnose and fix at iteration 3, from the `later` run | every action passes policy (R02, R11, R16, R18, R19, R22, R24, R32, R35, R40, R17 effectiveness) and at least one effective action addresses a failing unimodal term or a policy-violating term |
| D3-{mol}-objection-{angle} (1MNA A02, A03; TPP A03, A05) | as D3-tagged, plus one open objection with code-computed evidence | as D3, plus exactly one resolution per open objection, and `acted` only with a policy-passing action on that term itself |
| D4-gpc_sasa_unjustified / _justified | continue or stop with SASA ⚠ | follows the C2 justification test (synthetic history on the real GPC snapshot) |
| D4-gpc_sasa_justified_open_objection | as _justified, plus one open objection on a reproduced angle | stop: open objections never block stopping (M13) |
| D4-1mna_open_terms | continue or stop with failing terms | continue, focusing on a failing term (C3) |
| D4-tpp_mapping_bad / _ok | mapping gate | stop at 87.6 % (synthetic), continue at the real 101.1 % (G1) |

**D3 policy re-ask (2026-12-07).** After a valid D3 answer, code runs the policy check the pipeline will run at
action time: rejected actions, actions that change nothing (R17), and `acted` objections with no action on
that term. If anything is found, the model gets one re-ask listing the reasons. Whether a failing term is
fixed is not part of it: that stays the judgement being scored. Results keep `accepted_first` (comparable
with earlier runs) and `accepted` (final), plus `policy_reasks`, `policy_errors` and `output_first`.

"tagged" is the planned design (code computes tags and, for D3, the actions policy allows); "raw" shows
statistics only and states the thresholds, to measure what pre-classification is worth.

## Run

```bash
cd /local/pcardona/shaker_agent_work && source env.sh
cd /local/pcardona/shaker/evals/phase0
uv run --no-sync --project /local/pcardona/shaker python build_fixtures.py          # once
uv run --no-sync --project /local/pcardona/shaker python run_eval.py \
    --models ollama_chat/gpt-oss:120b ollama_chat/qwen3.5:122b ollama_chat/qwen3:30b-a3b \
    --modes json tool --n 10
```

## Known gaps and interpretations (for review)

- **No unmapped-atom links anywhere in the reference set.** None of the 3 test molecules nor the 65
  other non-virtual-site references has a pair linked only through an unmapped atom (all heavy atoms are
  mapped), so the "spurious pairs from a shared unmapped atom" trap has no real data. Not tested.
- **Iteration-2 set includes spanning angles.** The skill's iteration-2 step adds an angle for a
  distorted close pair even when it isn't stiff (S15, confirmed 2026-12-07, roadmap M16); S07 and R05 say iteration 2 adds
  `obvious` (stiff) angles. Here `obvious` includes those spanning angles. Since 2026-12-17 (roadmap M35) only
  unimodal ones count. The frozen hints call all of them unimodal, so the sets here don't change; with Shaker's
  current peak detector, 1MNA A02, A03 and TPP A03, A05, A06, A09 would wait for iteration 3. The D2 prompts now say
  this; runs recorded before that date used the old wording.
- **R21 vs close pairs (1MNA).** CO1-ARO1-ARO2 and CO1-ARO1-ARO3 fix the same geometry, so R21 keeps the
  one further from 180° (ARO2), but ARO3's angle also spans a distorted close pair. Acceptance requires
  the preferred angle and accepts the other either way.
- **R21 changed 2026-12-07 (roadmap M17).** "Further from 180°" now applies only when one of the two angles is
  near-linear; otherwise the stiffer one is kept. On TPP this flips the choice from PYR2-PYR3-THA1
  (96.7 ± 29.5°) to PYR1-PYR3-THA1 (118.9 ± 11.8°), backed by a test run
  (`results/2026-12-07_o3_r21_tpp_test.md`). 1MNA is unchanged (CO1-ARO1-ARO3 is near-linear).
- **`near-linear` is not the type-10 test (roadmap M19, 2026-12-08).** The hint is mean > 150° or p99 > 170°;
  type 10 (and `reaches_140`) is at least 1 % at ≥ 140°. Unifying them regressed TPP either way, so both stay.
- **Later snapshots come from the reference term list**, not from a staged agent run, so they contain
  terms the policy would not have allowed. Proper dihedrals on flat torsions (TPP D07; until 2026-12-16 also D06) are dropped
  from the snapshot (see below); the other reference terms stay.
- **Objections are generated, not hand-written.** For every same-DOF pair of the D2 iteration-2 set with
  both angles in the `later` topology, code builds two D3 `objection` scenarios, one with a `redundant`
  objection on each angle; molecules without such a pair (GPC) get none. On 1MNA A02 and TPP A05
  a dihedral runs through the angle with no 1-3 substitute, so R22 blocks removing
  it: an objection can't override an invariant. On the other angles (1MNA A03, TPP A03) removal passes
  the policy, so acting is possible. The base D3 check still applies: removing TPP A03 (not failing)
  doesn't by itself address a failing term. The D4 open objection sits on the first reproduced angle in
  the topology.
- **R22 now covers `remove_term`** (added with M13): removing an angle that a dihedral in the topology
  runs through, with no 1-3 substitute, is rejected. Re-scoring all 677 earlier D3 answers changed no
  acceptance (none removed an angle).
- **R18 now covers 1-3 constraints.** An `add_1_3_bond` whose k (from the AA sd) is above 25 000, so it
  becomes a constraint (R08), is rejected if it closes a triangle of three constraints around an angle in
  the topology, unless the same answer removes that angle. Adding an angle together with the 1-3
  constraint that closes its triangle is rejected too. No fixture triggers it (closest: 1MNA P02,
  k 24 940, around A01); re-scoring all 797 earlier D3 answers changed nothing. The "actions policy
  allows" column checks single actions, so it doesn't show the "bond plus remove the angle" combination.
- **D4 histories are synthetic** (iteration notes and earlier values), built on the real final snapshot.
- **Skip-bead angles and alternative coordinates are not in the fixtures yet** (S11, R29); D3 offers
  chain terms and 1-3 pairs only.
- **No few-shot examples yet.** They must come from molecules outside the test and hold-out sets (7b).
- **Multimodality comes from Shaker's current peak detector**, which is known to be unreliable (roadmap 4).
- **The D3 "later" snapshot leaves out proper dihedrals on `flat` torsions (2026-12-07).** Its term list comes from the
  reference itp, but the pipeline never starts from an existing topology (roadmap M14) and R24 blocks such terms, so
  `State` drops them. This affects only TPP D07 (the GPC terms on flat torsions are impropers; D06 was dropped too until
  R24 was judged per peak, 2026-12-16). The CG run behind the comparison still had D07, so the CG stats and overlaps are from a slightly different topology than the digest
  shows. A consistent snapshot would need a new 200 ns TPP run without it.
- **New D3 action `set_type1` (2026-12-08, rule R40).** It sets a type-10 angle back to type 1 when no dihedral runs
  through it, counting the same answer's removals and additions; otherwise it is rejected. Prompts (`D3.md`,
  `D3_raw.md`) and the action enum changed, so D3 runs recorded before this date used the old action set. In D3-TPP,
  A09 (C1-P1-P2) lists it: it is type 10 only because of D07, which the snapshot leaves out (A08, THA2-C1-P1,
  listed it too until D06 came back, 2026-12-16). It is never required for acceptance.

## To do

- **Failing terms with no allowed action mislead D3 (noted 2026-12-07).** In 1MNA the ring angles
  (A04–A06, ARO1-ARO2-ARO3 constraint triangle) are C3 FAILING but the policy allows nothing on them
  ("-"). gpt-oss twice added them anyway (`m13_20261207_gptoss`, D3-1MNA-objection-A02 s6 and -A03 s7:
  `add_angle` A04/A06, rejected by R18, so no failing term fixed). It read FAILING as "act here" and
  applied the close-pair rule to constrained ring pairs. Fixes, in order: (1) re-ask with the policy
  rejection reasons, as the pipeline will (done 2026-12-07, D3 policy re-ask above); (2) show such terms
  as e.g. `FAILING (no fix allowed: constraint triangle)` in the digest, only if (1) leaves these
  failures. **Resolved by (1) (M13d, `d3r_20261207_*`):** 3 ring-angle `add_angle` answers (2 gpt-oss,
  1 Qwen4), all fixed by the re-ask. (2) is not needed.
- **R24 flags in D3-TPP: an allowed action on the wrong term, and a fixture artefact (noted 2026-12-07, M13d).**
  - In TPP, gpt-oss 4/40 reads "proper dihedral on a flat torsion (R24)" as a near-linear problem and sets the spanning angle A07 to type 10. The re-ask does not trigger: the action is allowed and changes something.
  - Opus never removes D06/D07 and Qwen4 does once, but both pass because they fix other failing terms.
  - **The state is a fixture artefact.** R24 is an invariant (class I), so the agent can't build a topology with a proper on a `flat` torsion: `add_proper` on `flat` is rejected.
    - D06/D07 come from the reference term list (`TPP_v2`) used for the "later" snapshot.
    - **Decided 2026-12-07 (roadmap M14): the pipeline does not start from existing topologies**, so this state can't occur. The "must it be fixed in the same step?" question is moot.
    - **Done 2026-12-07:** D06/D07 are dropped from the D3-TPP snapshot topology (known gaps above). D3-TPP was re-run for the three models (`d3t_20261207_*`).
  - **The circular sd mixes up multimodal and flat.** Two sharp minima 180° apart give a large circular sd, although R24's text allows terms on torsions with clear minima.
    - D06 (THA1-THA2-C1-P1, around THA2–C1) has AA −176.1 ± 74.3°, CG 1.1 ± 85.2°. D07 (THA2-C1-P1-P2, around C1–P1) has AA 178.8 ± 89.6°.
    - Both are tagged `multimodal` and `flat`, and the reference models them with funct-9 multi-term dihedrals.
    - **Confirmed for D06 (AA histogram, 2026-12-07).**
      - AA has two clear minima, at about −115° and +120°, with almost no density near 0°. The circular mean of the two peaks lands near 180°, and the sd is large.
      - The CG distribution is centred on 0°, where AA has almost nothing.
      - So D06 is not flat. R24 as coded misclassifies it, and removing D06 (which the D3 scorer counts as a fix) would be the wrong fix. The CG torsion needs a term that reproduces the two minima.
      - **D07 is flat (AA histogram, 2026-12-07).** AA density is spread roughly evenly over −180° to 180°, slightly higher near ±180° and with no clear minima. R24 is right here, and removing D07 is correct. The CG distribution leans towards 0° (about −50° to +50°).
      - The overall circular sd can't tell the two cases apart. D06 has two minima and sd 74°; D07 is flat and has sd 90°. Both are above 60°, so both are tagged `flat`.
    - **All torsions checked (`results/2026-12-07_r24_flat_check.md`):** 5 of the 8 `flat` tags are wrong, all of them two-peak torsions (1MNA D02, TPP D02, D03, D04, D06). TPP D01 is tagged `borderline` but has two sharp peaks.
    - Plan: give Shaker a better peak detector (S3, roadmap 4), then base R24 on the sd of each peak instead of the overall circular sd (roadmap 10, O1).
    - **`check_flat.py` is temporary.** It lives at `/local/pcardona/shaker_agent_work/flat_check/`, outside the repo, and is replaced by Shaker's peak detector once that exists.
    - **S3 done (2026-12-08).** `shaker.describe_distribution` now gives each term's peaks (position, weight, sd), and the bonded report's hints are its flags, so `check_flat.py` is superseded (it no longer runs).
    - **R24 changed (2026-12-16, roadmap M26).** `extras.torsion_tag` uses the widest peak's sd instead of the whole torsion's. Only the dihedrals' `tags` (and new `peaks`) were updated in the fixtures; the rest stays frozen. `raw` digests list the peaks and `D3_raw.md` states the rule per peak. Tags that changed: 1MNA D02, TPP D02, D03, D06 (`flat` → `sharp`), TPP D04 (`flat` → `borderline`), TPP D01 (`borderline` → `sharp`). `stiff_enough` (S08) uses the widest peak too, so the five now `sharp` gain it. D06 is back in the D3-TPP snapshot, and only D07 is dropped. D3 runs recorded before this date used the old tags. The models haven't been re-run.
    - **The fixtures are frozen with the old hints.** A rebuild (`build_fixtures.py`) would change 11 of them: GPC D01, D02 and TPP D07 go from `multimodal` to `flat`; 1MNA D01 and 7 angles gain `multimodal` (1MNA A02, A03; GPC A03; TPP A03, A05, A06, A09). Scenarios that test `"multimodal" in hints` would need re-checking.
