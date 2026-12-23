# Phase 0: decision-level evaluation harness

Measures how well a model makes the agent's bounded decisions (roadmap `plans/shaker-agent-roadmap.md`,
sections 6, 6b, 7, 7b) before any agent code exists. Each call is one decision on frozen data from real
200 ns runs; the answer is checked against the skill rules as reviewed in `plans/rule-classification.md`.
Reference topologies are never used as answers (M4/M5).

## Files

| file | what it is |
|---|---|
| `build_fixtures.py` | Freezes one JSON per test molecule from the AA reference and existing CG runs. Uses Shaker for neighbours, rings, measurements, hints, comparisons, overlap, SASA and the estimator, and the agent's candidates (`shaker/agent`) for the tags. |
| `fixtures/*.json` | 1MNA, GPC, TPP: candidates (pairs, chain angles, chain dihedrals) with AA statistics and tags, plus two snapshots: `iteration1` (bonds only) and `later` (since 2026-12-18: the reference's term list built by `shaker/agent` on top of the iteration-1 bonds, and its own 200 ns run). |
| `fixtures/*.npz` | The survey and the AA and iteration-1 CG histograms of the same runs, from which `scenarios.py` builds the agent's candidates. The tests of `shaker/agent` use them too. |
| `scenarios.py` | 9 scenarios (19 until 2026-12-22, below), each a `Question` of `shaker/agent` with its output schema, semantic validation and acceptance check. Since 2026-12-20 (Phase 4 step 3) the prompt is the package's own: `shaker/agent/digests.py` writes the digest from the `Question`, and `shaker/agent/prompts/` holds the system prompt and D3's instructions. The rules come from `shaker/agent` (since 2026-12-18, Phase 2 step 6): candidates and tags, the iteration-2 set, same-geometry pairs and R21, the policy that judges D1–D3 answers and lists the actions it allows, and C3. The digests show the fixture's own records. |
| `llm.py` | One decision call through the package's client (`shaker/agent/llm.py`, since Phase 4 step 2): JSON mode (the `tool` mode was dropped, M55); schema + semantic validation with up to 2 re-asks; endpoint retries; token counts and a truncation check. `claude-code/<model>` goes through `evals/phase4/claude_code.py` (needs `--allow-cloud` and `--claude-cli`). Results recorded before 2026-12-20 came from its own copy of the client, with a `tool` mode. |
| `run_eval.py` | Runner: model × mode × scenario × seed → `results.jsonl` and `summary.md` (default output under `/local/pcardona/shaker_agent_work/evals_logs/phase0/`). "Seed" is the repeat index (`--n` repeats) and is passed to Ollama as the sampling seed, so Ollama runs are reproducible per repeat. Claude Code has no seed, so Opus repeats are independent. D3 answers get one policy re-ask (below). |

## Scenarios

**Since 2026-12-22 a model is asked at D3 only (roadmap M62).** `run_eval.py` asks the three D3-{mol}-tagged scenarios.
D1 and D2 stay as tests of the RulesDecider, which answers them in every run (`tests/test_agent_deciders.py`). The D4
and objection scenarios are gone, with M13's objections; the table and the notes below describe them as they were
when the results in `results/` were recorded.

| id | decision | what is checked |
|---|---|---|
| D1-{1MNA,GPC,TPP} | bonds for iteration 1, among neighbour pairs and close non-neighbour pairs | every chemically bonded pair included; no non-neighbour pair (R05) |
| D2-{mol}-tagged | angles for iteration 2, from the bonds-only run | only angles in the iteration-2 set (unimodal, and either stiff and not reproduced or spanning a distorted close pair; never in a constraint triangle), all of them included, except that of two angles on the same geometry only the one R21 prefers goes in (R20: the other waits for iteration 3). The set is binding (M13); optional objections are validated (candidate ids, fixed codes, one per id, no `redundant` objection on an angle the answer excludes) but not scored |
| D3-{mol}-tagged | diagnose and fix at iteration 3, from the `later` run | the step passes the policy of `shaker/agent` as a whole (one rejected action rejects the step, as in the pipeline) and at least one action addresses a failing unimodal term or a policy-violating term |
| D3-{mol}-objection-{angle} (1MNA A02, A03; TPP A03, A05) | as D3-tagged, plus one open objection with code-computed evidence | as D3, plus exactly one resolution per open objection, and `acted` only with a policy-passing action on that term itself |
| D4-gpc_sasa_unjustified / _justified | continue or stop with SASA ⚠ | follows the C2 justification test (made-up history ending on the real GPC snapshot) |
| D4-gpc_sasa_justified_open_objection | as _justified, plus one open objection on a reproduced angle | stop: open objections never block stopping (M13) |
| D4-1mna_open_terms | continue or stop with failing terms | continue, focusing on a failing term (C3) |
| D4-tpp_mapping_bad / _ok | mapping gate | stop at 87.6 % (synthetic), continue at the real 101.1 % (G1) |

**D3 policy re-ask (2026-12-07).** After a valid D3 answer, code runs the policy check the pipeline will run at
action time: rejected actions, actions that change nothing (R17), and `acted` objections with no action on
that term. If anything is found, the model gets one re-ask listing the reasons. Whether a failing term is
fixed is not part of it: that stays the judgement being scored. Results keep `accepted_first` (comparable
with earlier runs) and `accepted` (final), plus `policy_reasks`, `policy_errors` and `output_first`.

"tagged" is the design (code computes tags and, for D3, the actions policy allows). Until 2026-12-20 a "raw"
variant of D2 and D3 showed statistics only and stated the thresholds, to measure what pre-classification is worth;
it was dropped with the move of the prompts into the package (Phase 4 step 3, roadmap M53). Its results stay in
`results/`.

**Package digests (2026-12-20, Phase 4 step 3).** The digests and instructions the model sees are now the ones the
agent will use (`shaker/agent/digests.py`, `shaker/agent/prompts/`), and the scenarios only build the `Question`. Brought
up to date with Phases 1–3 at the same time: D1 shows constructions and the `joins_pieces` tag (R41); D3 shows the
C3 status code computes for each term (FAILING, exempt with its reason, near the limit), the S08 mark, failing terms
with no allowed action and their alternatives (S11), the history of every run with C1–C5, and the OC of each failing
term in each run; D4 shows code's criteria, caveats and history. D4 histories are real `Run`s whose outcome code computes,
and each scenario checks that code reaches the decision it was built for. Answers recorded before this date were given
on the old digests. On the package digests: Opus 190/190, gpt-oss 190/190, qwen4 189/190
(`results/2026-12-20_phase4_step3.md`, with the prompt errors the run found).

## Run

```bash
cd /local/pcardona/shaker_agent_work && source env.sh
cd /local/pcardona/shaker/evals/phase0
uv run --no-sync --project /local/pcardona/shaker python build_fixtures.py          # once
uv run --no-sync --project /local/pcardona/shaker python run_eval.py \
    --models ollama_chat/gpt-oss:120b ollama_chat/qwen3.5:122b ollama_chat/qwen3:30b-a3b \
    --n 10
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
  the preferred angle and rejects the two together (R20: a second angle on the same geometry waits for iteration 3).
  Until 2026-12-18 the D2 prompts called the other angle optional and the scoring accepted both, against R20
  (user decision, Phase 2 step 6). The prompts now say to leave it out; re-scoring, 161 recorded D2 answers that
  were accepted are now rejected (1MNA 66, TPP 95).
- **Same geometry in `D2_raw.md` (fixed 2026-12-19).** It said the other outer beads are "bonded to each other". In
  1MNA and TPP they are joined by a constraint, and the local models read "bonded" as a bond only, so they kept both
  angles. It now says "joined by a bond or a constraint", as `same_dof` does (neighbours). Raw D2 went from 14/30 to
  24/30 for gpt-oss and from 26/30 to 29/30 for qwen4 (`results/2026-12-18_phase2_rerun.md`).
- **R21 changed 2026-12-07 (roadmap M17).** "Further from 180°" now applies only when one of the two angles is
  near-linear; otherwise the stiffer one is kept. On TPP this flips the choice from PYR2-PYR3-THA1
  (96.7 ± 29.5°) to PYR1-PYR3-THA1 (118.9 ± 11.8°), backed by a test run
  (`results/2026-12-07_o3_r21_tpp_test.md`). 1MNA is unchanged (CO1-ARO1-ARO3 is near-linear).
- **`near-linear` is not the type-10 test (roadmap M19, 2026-12-08).** The hint is mean > 150° or p99 > 170°;
  type 10 (and `reaches_140`) is at least 1 % at ≥ 140°. Unifying them regressed TPP either way, so both stay.
- **Later snapshots come from the reference term list**, not from a staged agent run. Since 2026-12-18 they are built
  by `shaker/agent`: the iteration-1 bonds, then the reference's other terms in one step at iteration 3, with values and
  angle types from `apply_step` and only the terms the policy accepts (TPP loses D07, a proper on a flat torsion, R24).
  Each was run again for 200 ns (shipped MDPs, `pe/<mol>/runs/agent_later`) and only the `later` part of the fixtures
  was re-frozen (`build_fixtures.py --later`); candidates, hints and iteration-1 snapshots stay as they were. The
  staging inside the snapshot (dihedrals already in at iteration 3) still isn't one an agent run would follow.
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
- **R18 now covers 1-3 constraints.** An `add_1_3_bond` whose k is above 25 000, so it
  becomes a constraint (R08), is rejected if it closes a triangle of three constraints around an angle in
  the topology, unless the same answer removes that angle. Adding an angle together with the 1-3
  constraint that closes its triangle is rejected too. The "actions policy
  allows" column checks single actions, so it doesn't show the "bond plus remove the angle" combination.
  Until 2026-12-18 no fixture triggered it: the harness took k from the AA sd rounded to 0.1 Å, which gave
  1MNA P02 (AMD1-ARO1, around A01) k 24 940. The agent estimates it from the histogram: k 26 557, a
  constraint, so a 1-3 bond on P02 is now rejected unless A01 goes in the same step.
- **D4 histories are made up** (earlier runs' SASA and overlap, and the changes between them), ending on the real
  final snapshot. Since 2026-12-20 they are `Run`s and code computes C1–C5 and the outcome from them.
- **Skip-bead angles and alternative coordinates are not in the fixtures yet** (S11, R29); D3 offers
  chain terms and 1-3 pairs only.
- **No few-shot examples yet.** They must come from molecules outside the test and hold-out sets (7b).
- **Multimodality comes from Shaker's current peak detector**, which is known to be unreliable (roadmap 4).
- **Proper dihedrals on `flat` torsions in the D3 "later" snapshot (2026-12-07, resolved 2026-12-18).** The reference
  term list has one, TPP D07. From 2026-12-07 `State` dropped it, but the CG run behind the comparison still had it.
  Since the rebuild above, the snapshot and its run are both without it.
- **New D3 action `set_type1` (2026-12-08, rule R40), removed 2026-12-18 (roadmap M34).** Code now sets the angle
  types: type 10 when a dihedral runs through an angle that reaches 140°, type 1 again when none does. `set_type10`
  stays only as a repair after a run that crashed or had LINCS warnings; every fixture run is clean, so the policy never
  allows it here. Prompts (`D3.md`, `D3_raw.md`) and the action enum changed.
- **Angle types in the `later` snapshots (resolved 2026-12-18).** The old snapshots, written by Shaker's estimator on
  2026-12-01, had type-1 angles that code would make type 10 (1MNA A02; GPC A01, A02, A03: they reach 140° and a
  dihedral runs through them), and TPP A09 was type 10 only because of D07. Every step switched them, so a correction
  on them was refused (R35, R36), a state no agent run reaches. The rebuild above gives them the types code sets.
- **One copy of the rules (2026-12-18, Phase 2 step 6).** The harness's own checks were replaced by `shaker/agent`.
  The `multimodal` hint stays the fixture's (above), so the rules see what the digests show. D1, D2 and D4 digests are
  unchanged, and so are the verdicts on all recorded D1 and D4 answers; in D2, only R20 changed them (above). In D3 the
  "actions policy allows" column changed, and the D3 and D4 digests changed again with the rebuilt `later` snapshots
  (above; the D4 histories end on the new runs' SASA and overlap). Re-scoring the 1 217 recorded D3 answers, 1 039 were
  accepted before and 630 now: `set_type10` outside a repair (274 answers, M34), a 1-3 constraint closing a triangle
  (113, R18 above), and a correction that changes nothing (25, R17; it was only a re-ask before); 2 answers have two of
  these. Those answers were given under the old prompts, which offered `set_type10`, and on the old snapshots. The
  models were re-run on 2026-12-18 with the new prompts and snapshots: D2 tagged, D3 tagged and D3 objections are
  100 % for all three, apart from one gpt-oss D3 objection answer (`results/2026-12-18_phase2_rerun.md`). D4 verdicts are unchanged. Also: `remove_term` on a bond that holds the molecule together is no longer allowed
  (R41), and a dihedral over a type-1 angle that reaches 140° is (code switches the angle).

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
    - **R24 changed (2026-12-16, roadmap M26).** `extras.torsion_tag` (now in `shaker/agent/tags.py`) uses the widest peak's sd instead of the whole torsion's. Only the dihedrals' `tags` (and new `peaks`) were updated in the fixtures; the rest stays frozen. `raw` digests list the peaks and `D3_raw.md` states the rule per peak. Tags that changed: 1MNA D02, TPP D02, D03, D06 (`flat` → `sharp`), TPP D04 (`flat` → `borderline`), TPP D01 (`borderline` → `sharp`). `stiff_enough` (S08) uses the widest peak too, so the five now `sharp` gain it. D06 is back in the D3-TPP snapshot, and only D07 is dropped. D3 runs recorded before this date used the old tags. The models haven't been re-run.
    - **The fixtures are frozen with the old hints.** A rebuild (`build_fixtures.py`) would change 11 of them: GPC D01, D02 and TPP D07 go from `multimodal` to `flat`; 1MNA D01 and 7 angles gain `multimodal` (1MNA A02, A03; GPC A03; TPP A03, A05, A06, A09). Scenarios that test `"multimodal" in hints` would need re-checking.
