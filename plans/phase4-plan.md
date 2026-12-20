# Phase 4 plan: the language-model decider

Draft written 2026-12-20. M (roadmap M50) and U (M51, done) are decided; N–T are open, each with a proposal for
review. Context: roadmap sections 3 ("Lessons from `efa4910`"), 6, 7 (the Phase 4 row), 7b, 8 (P1–P8) and 9; the
Phase 0 harness (`evals/phase0/`, its README and `results/2026-12-18_phase2_rerun.md`); `phase3-plan.md`,
especially F, G, K, L and "Not in Phase 3". The decisions continue Phase 3's letters (E–L).

## What Phase 4 delivers

An **`LLMDecider`** that answers D1–D4 from a language model, through the same `Question` and the same answer
schemas as the RulesDecider (`deciders.py`). The orchestrator runs a whole parameterization with it. Nothing else
about the run changes:
- code computes every value and sets every angle type;
- the policy checks every step, and a refused step is re-asked with the reasons;
- the label comes from `outcome`, never from the model (D4 is for the record, as in Phase 3);
- the orchestrator repairs, goes back (M48) and reruns the same way for every decider.

What comes with it:
- **live digests:** Phase 0 built the model's input from frozen fixtures (`scenarios.py`). Phase 4 builds it from
  the `Question` (its policy, candidates, runs and objections), with what Phase 3 added since Phase 0;
- **a model client in the package,** from `evals/phase0/llm.py`: json-schema mode, Ollama 5xx retries, `num_ctx`
  and the truncation check (P3), the consent gate, usage accounting;
- **every prompt and reply recorded,** with tokens and latency;
- **the answer to the roadmap's question:** what does a model add over the rules? It is scored on the six test
  molecules per 7b, against the RulesDecider's runs.

## What the model decides

| point | the model chooses | code keeps |
|---|---|---|
| D1 | which of the offered pairs get a bond | the pairs offered (R05), the constructions, values |
| D2 | one answer per candidate; the iteration-2 set binds (M13), so its real choice is the objections | the set, values, types |
| D3 | what to fix and how: the terms, the action, how many in one step, alternatives, `remove_term`, objection resolutions | values, types, the policy, whether a repair applies, going back (M48), whether a change is left (F; see M) |
| D4 | stop or go on, with a rationale | the label; a disagreement is journalled, as in Phase 3 |

The model has remedies the RulesDecider never uses: `remove_term`, another quadruplet for a dihedral (R16, R25,
R27), an exclusion once R02 allows it, and terms the RulesDecider doesn't target (exempt pairs, S08 terms out of
order). Whether it uses them well is what Phase 4 measures.

## What Phase 3 left for Phase 4

From "Not in Phase 3" in `phase3-plan.md`. Each lands below:
- **Phase 0's prompts and schemas predate G, M43, M44 and S16:** D3 has no limit of 6 actions and may add a bond
  (R41); code writes why an alternative was rejected; `D3_raw.md` still has the old borderline-torsion wording.
  → O (digests and prompts).
- **A crash that nothing repairs (K, M48):** the digest says when the orchestrator went back (`went_back`,
  `undone`) and which changes S16 refuses; one stable run isn't proof that a change is safe. → O, and the exit
  journals (comparison 4).
- **Dihedrals in C3 (L, M49):** a failing multimodal dihedral is shown as failing, by OC only; the near-linear
  exemption says why. → O.
- **An exempt pair that causes failing terms** (TPP PYR3–THA2). → comparison 1.
- **Two propers on one central bond** (TPP D04 beside D02), and a check in code that allows only one. →
  comparison 2.
- **A narrow `mean-off` angle that nothing can move** (1MNA ARO2-CO1-ARO3), deferred until Phase 4's results. →
  comparison 3.

## Decisions

**M. When the rules see nothing left.** After each run, `_plan` asks the RulesDecider's D3 code whether a change is
left, at every stage up to 4 (M45). "A change left" is judged by the skill's fix order (M43, R38): the missing term,
`shift_ref` for an offset, `scale_k` for a width, on the failing terms, their S11 alternatives and the S08 terms. If
there's none, `outcome` gets `changes_left=False`. A failing criterion then ends the run `not_acceptable` (M39), and
with nothing failing the plateau counts as reached (M38). No decider is asked. So a model acts only while the rules
still have something to do. M43 says so itself: a model "can still propose any other change the policy accepts
while one is left".
- **What that leaves out:** everything the policy accepts that the fix order doesn't name. TPP's exit run stopped
  after run 9 with 11 failing terms (copy checked 2026-12-20, `shaker_agent_work/phase4/m_check/`). The policy
  still accepted, each on its own:
  - `add_1_3_bond` on the exempt close pairs PYR3–THA2 (P15) and PYR2–THA1 (P09);
  - `add_proper` D04, which M49 later made count;
  - `remove_term` on most terms (another quadruplet, a redundant term);
  - `scale_k` on several bonds and angles the order doesn't call for.
- Option 1: as now.
- Option 2: when a criterion fails and the rules have nothing left, ask the model's D3, with the policy of the last
  stage (every stage open). The digest says that the run ends unless the model proposes a change.
  - A step the policy accepts runs as the next iteration and is judged as usual. If the rules still have nothing
    after it, the model is asked again.
  - `no_change` ends the run with M39's label, without another run.
  - S10 (10 iterations) and S16 (no term added again, no refinement without effect repeated) bound it.
  - With nothing failing (M38), the model isn't asked: a passing itp goes to its reruns, as now.
  - The RulesDecider isn't asked either: it would answer `no_change`, so its runs and the baseline stay as they
    are.
- *Decided 2026-12-20 (user decision, roadmap M50): option 2.* It keeps M43's guarantee: code, not the model,
  decides that something is left, and a model that proposes nothing while something is left is re-asked with the
  list. It only lets a model go on with moves of its own. Without it, Phase 4 can't measure what a model adds
  beyond the rules' targets, and comparisons 1 and 2 depend on such moves.
  - **Costs:** up to 10 − k more runs, about 15 min each.
  - **The itp named at the end:** a model's late moves could leave a worse last itp than the one M39 would have
    stopped on. U covers it, for every run and every decider.

**N. What binds the model's step.** G (one kind of fix per step, repairs alone after an unstable run) is how the
RulesDecider applies R06, which is judgement (J). The Phase 0 scorer also wanted one action on a failing term per
step; the orchestrator doesn't check that.
- *Proposed:* neither binds the model. The D3 prompt states G as the default, with its reason (a refinement
  computed from a run without the term it spans can't be judged). The journal marks a step that mixes kinds, and
  one with no action on a failing term, and the score counts both (P13). No new policy code.

**O. What the model sees.** The Phase 0 digests (tagged variant) move into the package and take a `Question`. The
Phase 0 harness then uses them, so there's one copy, as there's one copy of the rules. The prompts move with
them (`shaker/agent/prompts/`).
- **Tagged only.** Raw digests were Phase 0's control. Tags were worth 20–40 points of accuracy.
- **Updated for Phase 3:**
  - G as the default (N);
  - `add_bond` (R41) and no limit of 6 actions;
  - S11 alternatives, with the reasons code wrote for each rejection;
  - the stage (M44, M45);
  - S16's refusals, with the no-effect count (M46);
  - after going back, the undone runs and the refused changes (M48);
  - multimodal dihedrals by OC only, and the near-linear exemption (M49).
- **History, kept short:** one line per iteration (its step and the C1–C5 results), and the OC of each failing
  term per run. Phase 0's D3 showed one run; a live D3 has up to nine.
- **Size:** about 2–6k tokens a digest (roadmap 6), measured on the six molecules in step 2 and kept well inside
  `num_ctx`. The truncation check stays (P3).
- *Proposed: as above.* The Phase 0 scenarios run again on the package digests, with no verdict change expected on
  recorded answers beyond the documented updates.

**P. Re-asks, and when a model can't answer.** The orchestrator re-asks once, and a second refusal ends the run
`failed`. Phase 0 allowed 2 schema re-asks and 1 policy re-ask. Its D3 numbers (gpt-oss: 15 policy re-asks in 100 D3
calls, 2 not accepted after them) make a `failed` likely somewhere in a 10-iteration run.
- Option 1: Phase 0's re-asks, then `failed`.
- Option 2: Phase 0's re-asks, then the RulesDecider answers that one decision. It is journalled as `fallback`
  and counted in the score.
- *Proposed: option 2.* A three-hour run isn't lost to one bad answer, and the count shows how often the model
  needed help. A run with a fallback isn't purely the model's, and the score says so.
- Endpoint errors and timeouts: bounded retries, then `failed` (technical failure, roadmap 6b). A subscription
  usage limit (Opus) pauses the run, and it is resumed later from `state.json`.

**Q. Models, settings and the machine.**
- **Models:** the three of M12: qwen4:35b-a3b-bf16 and gpt-oss:120b on the system Ollama (`:11434`), and
  claude-opus-5-5 through headless Claude Code. The roadmap's exit named gpt-oss only. M12 says Phases 3–5 run
  all three, and the default is chosen after a full parameterization.
- **Settings as in Phase 0:** json mode; model defaults for sampling and reasoning; `num_ctx` 16384 for gpt-oss and
  32768 for qwen4, raised if O's digests need it. The seed is recorded, per decision.
- **The machine:** simulations stay on CPU cores (I), models on the GPU. The two local models together (about
  65 GB and 74 GB) don't fit the H200 with a margin, so their runs don't overlap; Opus can run alongside either.
- *Proposed: as above.*

**R. Consent and what leaves the machine.** The gate of `llm.py` moves with the client: a cloud provider, a
`:cloud` Ollama tag, a non-loopback `api_base` or `claude-code/` needs explicit consent (`allow_cloud`).
- What a cloud model receives: the digests (residue and bead names, bead types, statistics) and the prompts. It
  never receives trajectories, structures or files.
- The consent and the endpoint go into `parameterization.json`.
- The CLI flag is Phase 6's job.
- *Proposed: as above.* The test molecules are public tutorial data or our own runs. Opus runs with consent given in
  the run script.

**S. Budgets.** The roadmap listed calls, tokens and wall time; cost was dropped.
- *Proposed:* no new limit. Calls are bounded by construction: 10 iterations, two points each, with the re-asks
  of P. Each call has a timeout (600 s; qwen4's p90 in Phase 0 was 117 s). Calls, tokens and model time are recorded and
  reported beside the simulation time. A limit can come in Phase 6 if users need one.

**T. The exit.**
- **Baseline:** the RulesDecider's labels on the current code. That is the Phase 3 exit for GPC, NAPH, LTRP and 2T
  (judged again at step 8, unchanged), and the step 8 reruns for 1MNA and TPP. If Phase 4 changes code that the
  RulesDecider uses (for example comparison 2's check), the baseline runs again first.
- **Order of labels:** `accepted` > `accepted_with_caveats` > `not_acceptable` > `needs_*` and `failed`.
- **Criterion:** for at least one model:
  - no molecule's label is below the baseline;
  - no run ends `failed`;
  - every number in the summary and report comes from code (P5; model text only in fields marked as the model's).
  All three models are reported.
- **Repeats:** one run per model and molecule. Where a label differs from the baseline, one more run of both, to
  tell a decision from noise (P11).
- **Cost:** a model's six molecules side by side take 72 cores and about 3 h (the Phase 3 exit took 2:21), so about
  10 h for the three.
- *Proposed: as above.*

**U. The itp the summary names.** The summary names the itp of the last run, and when that run is unstable, the last
stable itp (the "Which itp" decision of 2026-12-19, and K part 1). Neither checks that the itp named is the best one
so far: a late step that made the model worse, by the RulesDecider or by a model (M), leaves the user pointed at the
worse itp. It hasn't happened yet: on copies of the eight runs so far (the six exit runs, step 8's 1MNA and TPP),
the rule below names the same itp as their summaries (checked 2026-12-20, `shaker_agent_work/phase4/u_check/`).
- *Decided 2026-12-20 (user decision, roadmap M51), and done the same day (RC25):* the summary names the **itp to
  use**: the last stable itp, unless an earlier stable itp is clearly better.
  - **Stable:** its own run was stable and none of its reruns crashed.
  - **Clearly better than the last stable run,** by the margins the criteria already use (M33, C5), so the choice
    is no noisier than the labels, which also rest on one 200 ns run (P11):
    - its SASA is in the same band (within 5 %, within 10 %) or a better one, and C4 doesn't go from pass to
      fail;
    - and it fixes more of the last run's failing terms than it breaks (fixed: OC ≥ 0.67, C3's caveat margin;
      broken: a term that passes in the last run and fails in it), or, with the same failing terms, its SASA is
      in a better band or its mean OC is at least 0.01 higher.
  - **Of several clearly better runs:** the fewest failing terms, then the highest mean OC, then the later run.
  - **The label doesn't change.** It comes from the last run as now, and any run that passed C1–C5 went to its
    reruns, so it is either the accepted itp or excluded as unstable. The message names the itp to use and its
    numbers when it isn't the last one.
  - **In `summary.json`:** `itp_to_use` replaces `last_stable_itp`; `itp` (the last run) and `last_passing_itp`
    stay.
  - It changes code that Phase 3 shares (`criteria.py`, the summary), so it came first, with tests. On the eight
    runs above it names the same itp as before, so the baseline stays as it is.

## Comparisons

Each one is TPP or 1MNA, except where it says otherwise. A prompt or rule variant that helps a molecule is run on
all six before it is kept (7b, guard 2), and goes into `rule-changes.md` (guard 4).
1. **An exempt pair that causes failing terms** (TPP PYR3–THA2): TPP with the D3 prompt as it is, and with a
   prompt that says an exempt pair can cause failing terms. It also says that a close 1-3 pair held apart by LJ
   gets a 1-3 bond (R02's path). Compare the path, the label and the failing terms. With M's option 1 a model
   could only make that move while the rules still had something to do.
2. **Two propers on one central bond** (TPP D04 beside D02):
   - first, with no model: step 8's iteration 9 itp run again as iteration 10, once without D04 and once
     without D02 (dev profile, as the angle test);
   - then TPP with the D3 prompt as it is, and with one that says a second proper on a central bond already
     holding one can count its preference twice (R27);
   - then TPP with a policy check that allows one proper per central bond, for the RulesDecider and the models.
     If it is kept, R27 moves from T + J to I in `rule-classification.md`, which needs approval;
   - each with and without the 1-3 bond of comparison 1.
3. **A narrow `mean-off` angle** (1MNA ARO2-CO1-ARO3): no extra run. If the models also end on it, the question
   deferred in Phase 3 goes to the user with the exit's results.
4. **A crash that nothing repairs:** no extra run. From the exit journals: after the orchestrator went back, did a
   model use another quadruplet or `remove_term`, and did it help?

## Files

| file | content |
|---|---|
| `shaker/agent/llm.py` | the client: LiteLLM json-schema calls, the `claude-code/` backend, consent, retries, truncation check, usage |
| `shaker/agent/digests.py` | D1–D4 digests from a `Question`, from `evals/phase0/scenarios.py` |
| `shaker/agent/prompts/` | the system prompt and D1–D4, from `evals/phase0/prompts/` (tagged), updated per O |
| `shaker/agent/deciders.py` | `LLMDecider`: digest and prompt, the client, the answer; fallback per P |
| `shaker/agent/criteria.py`, `orchestrator.py` | U: the itp to use, in `summary.json` and the message |
| `shaker/agent/orchestrator.py` | M (ask when the rules have nothing left), P (re-asks, fallback); the model block in each decision event |
| `evals/phase0/` | uses the package digests and prompts |
| `evals/phase4/` | run and score scripts, from `evals/phase3/`; results |
| `tests/` | the client with a fake LiteLLM (no network), digests, `LLMDecider` with scripted replies, the orchestrator with a fake runner |

The parameterization folder gains `llm/`: one JSON per call (prompt, raw reply, tokens, latency, seed, endpoint).
Each decision event in the journal names its file and hash. `parameterization.json` records the model, the
endpoint, the consent, the Ollama and LiteLLM versions, and the hash of the prompts.

## Order of work

1. **U** (the itp to use), in `criteria.py` and the summary, with tests; the existing runs judged again on copies
   to confirm the itp named doesn't change. *Done 2026-12-20.*
2. **The client** (`llm.py`), moved from Phase 0, with tests on a fake LiteLLM: invalid JSON, a missing field, a 5xx,
   a timeout, a usage limit, a truncated prompt. Phase 0's harness calls it.
3. **Digests and prompts** (O), moved and updated. Check: the Phase 0 scenarios on the package digests, 3 models ×
   25 scenarios × 10 (about 3.5 h, mostly qwen4); digest sizes measured on the six molecules' exit states.
4. **`LLMDecider`**, and the orchestrator for M and P, with tests: scripted replies (refused, re-asked, fallback),
   a resume in the middle of a decision, M's extra D3.
5. **Comparison 2's first part** (two TPP runs, no model). It can run any time; before step 7, so its result can
   shape the prompt.
6. **Smoke run:** GPC in the smoke profile with each model. Check the journal, `llm/`, the digest sizes and the
   latency.
7. **The exit** (T): six molecules × three models, dev profile, scored per 7b against the baseline.
8. **Comparisons 1–4.**
9. **Results** in `evals/phase4/results/`. The deferred questions (comparisons 2 and 3) go to the user. A default
   model is proposed.

## Not in Phase 4

- **Phase 5:** the hold-outs (SPER, CIT, GSH, FMN), replicate runs for metric noise (P11).
- **Phase 6:** the CLI (consent flag, model options), the report, packaging.
- **Few-shot examples:** Phase 0 reached 92–100 % without them, and they would need molecules outside both sets
  (7b).
- **Free-agent mode, approval callback, cost budgets:** roadmap 7 and 3.

## Done when

- The `LLMDecider` runs the six test molecules end to end with each of the three models in the dev profile, and
  they are scored per 7b against the RulesDecider.
- T's criterion holds for at least one model.
- The comparisons are recorded, and the deferred questions are answered or put to the user.
- The tests pass with and without the `agent` extra, ruff is clean, and the Phase 0 scorer runs on the package
  digests.
