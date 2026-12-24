# Phase 4 plan: the language-model decider

Written 2026-12-20; decisions M–V taken the same day (roadmap M50–M59; U is done). A check for gaps the same day
added V (the hold-out guard), the keep-alive, the call lock and qwen4's context (Q), the constructions (O), the
LiteLLM pin (R), the flag for M's last question and the cost of comparisons 1 and 2. Context: roadmap sections 3
("Lessons from `efa4910`"), 6, 7 (the Phase 4 row), 7b, 8 (P1–P8) and 9; the Phase 0 harness (`evals/phase0/`, its
README and `results/2026-12-18_phase2_rerun.md`); `phase3-plan.md`, especially F, G, K, L and "Not in Phase 3". The
decisions continue Phase 3's letters (E–L).

## What Phase 4 delivers

An **`LLMDecider`** that answers D1–D4 (since M62, D3 only) from a language model, through the same `Question` and
the same answer schemas as the RulesDecider (`deciders.py`). The orchestrator runs a whole parameterization with it.
Nothing else about the run changes:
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

*Since 2026-12-22 (user decision, roadmap M62) a model is asked at D3 only: the RulesDecider answers D1 and D2, D4 is
code's alone, and there are no objections. The table is the design the exit rounds ran with.*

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
  - **The last question:** `Question` gains a flag for it (`nothing_left`), so the digest can say that the run
    ends unless the model proposes a change (O).

**N. What binds the model's step.** G (one kind of fix per step, repairs alone after an unstable run) is how the
RulesDecider applies R06, which is judgement (J). The Phase 0 scorer also wanted one action on a failing term per
step; the orchestrator doesn't check that.
- *Decided 2026-12-20 (user decision, roadmap M52):* neither binds the model. The D3 prompt states G as the
  default, with its reason (a refinement computed from a run without the term it spans can't be judged). The
  journal marks a step that mixes kinds, and one with no action on a failing term, and the score counts both
  (P13). No new policy code.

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
  - multimodal dihedrals by OC only, and the near-linear exemption (M49);
  - when the rules have nothing left (M50), that the run ends unless the model proposes a change.
- **Constructions,** which Phase 0 never showed (it had no virtual-site molecule): rigid units, virtual sites,
  dummies, the hinge's improper, and why terms inside a built unit (M32) or a constraint triangle (M40) don't count.
  LTRP, NAPH and 2T need them, and FMN in the hold-out check (V). The smoke run includes 2T (step 6).
- **History, kept short:** one line per iteration (its step and the C1–C5 results), and the OC of each failing
  term per run. Phase 0's D3 showed one run; a live D3 has up to nine.
- **Size:** about 2–6k tokens a digest (roadmap 6), measured on the six molecules in step 3 and kept well inside
  `num_ctx`. The truncation check stays (P3).
  - *Measured 2026-12-20 (step 3):* the prompt (system, instructions and digest) the orchestrator would ask at each
    run of the six exit runs (1MNA and TPP from step 8), counted with tiktoken's cl100k as a proxy:

    | molecule | runs | D1 | D2 | D3 | D4 |
    |---|---|---|---|---|---|
    | 1MNA | 10 | 855 | 1837 | 2893–4761 | 1359–2035 |
    | GPC | 4 | 735 | 1395 | 2782–2967 | 810–1062 |
    | TPP | 10 | 1005 | 2584 | 8782–10967 | 1610–2652 |
    | NAPH | 1 | 996 | - | - | 1077 |
    | LTRP | 5 | 1288 | 2415 | 7138–9126 | 1658–1961 |
    | 2T | 2 | 1199 | - | 4595 | 1554–1625 |

    TPP's and LTRP's D3 go past the estimate. In TPP's largest (after run 9), the comparison table has 70 rows
    (4.3k tokens) and the S11 section lists 13 stuck terms with their alternatives (2.6k), most of them refused by
    the same R30 reason.
- *Decided 2026-12-20 (user decision, roadmap M53): as above.* The Phase 0 scenarios run again on the package
  digests, with no verdict change expected on recorded answers beyond the documented updates. For that,
  `scenarios.py` builds a `Question` from each fixture (the policy, the runs, the objections), D4's made-up
  histories included; that is most of step 3's work.

**P. Re-asks, and when a model can't answer.** The orchestrator re-asks once, and a second refusal ends the run
`failed`. Phase 0 allowed 2 schema re-asks and 1 policy re-ask. In its run of 2026-12-18 every answer was valid on
the first try. The policy refused 15 of gpt-oss's 100 D3 answers and 3 of qwen4's (Opus: none). After one re-ask,
every refused answer on a tagged digest passed; the 2 still refused were on raw digests, which O drops. A live run
asks 10–20 decisions on states Phase 0 never had (longer histories, M50's last question), so a second refusal is
rare but possible, and it costs the whole run.
- Option 1: Phase 0's re-asks, then `failed`.
- Option 2: Phase 0's re-asks, then the RulesDecider answers that one decision, journalled as `fallback`.
- *Decided 2026-12-20 (user decision, roadmap M54): option 1.* A model gets up to 2 re-asks for an answer that
  breaks the schema or the coverage checks, and 1 for a step the policy refuses, each with the reasons. If it is
  still refused, the run ends `failed`, with the reasons in the journal. Every decision in a run is the model's
  own, and a `failed` run counts against the model in T.
  - *Changed 2026-12-22 (user decision, roadmap M60):* when the policy refuses a D3 step twice, the part of it that
    passes is applied, and the run ends `failed` only if nothing does. Every action is still the model's own.
- Endpoint errors and timeouts: bounded retries, then `failed` (technical failure, roadmap 6b); *since 2026-12-22
  (user decision, roadmap M61)* the run stops without a label instead, and can be resumed. An API rate limit
  or an overloaded service gets longer waits between retries before it counts as a failure. In our runs, the
  subscription's usage limit (Opus through Claude Code, R) pauses the run, and it is resumed later from
  `state.json`.

**Q. Models, settings and the machine.**
- **Models:** the three of M12: qwen4:35b-a3b-bf16 and gpt-oss:120b on the system Ollama (`:11434`), and
  claude-opus-5-5, which our Phase 4 runs reach through headless Claude Code on the subscription and users through
  the Anthropic API (R). The roadmap's exit named gpt-oss only. M12 says Phases 3–5 run all three, and the default
  is chosen after a full parameterization.
- **Settings as in Phase 0:** json mode; model defaults for sampling and reasoning; `num_ctx` 16384 for gpt-oss and
  32768 for qwen4, raised after step 3 to 32768 and 49152 (below). The seed is recorded, per decision.
- **qwen4's context:** the window holds the prompt and the reply. qwen4's longest tagged call in Phase 0 used 25.9k
  (a 4.2k TPP D3 prompt, then 21.7k of reasoning and answer), and live digests add about 2–4k (O). A reply cut off
  by the window comes back empty or invalid (M12 saw it at 16k), which costs re-asks and can end the run `failed`
  (P); the truncation check (P3) only watches the prompt. Step 3 and the smoke run measure prompt plus output, and
  qwen4's `num_ctx` goes up (e.g. to 49152) if the largest comes within about 20 % of it. gpt-oss used at most 8k
  of its 16k.
  - *Measured 2026-12-21 (step 3):* in the Phase 0 rerun, qwen4's largest call was 21.7k (17.8k of output) and
    gpt-oss's 8.2k (2.6k of output). Ollama counts 1.04 (gpt-oss) and 1.10 (qwen4) times tiktoken's cl100k, on
    average. The exit states' largest prompt (TPP's D3, 11.0k cl100k) gives:
    - **qwen4:** 12.3k plus 18–22k of output is 30–34k, past 80 % of 32768. By the rule above, qwen4's `num_ctx`
      is **49152**.
    - **gpt-oss:** 12.1k plus 2.6–3.4k is 90–95 % of 16384. The rule doesn't cover it.
  - *Decided 2026-12-21 (user decision, roadmap M55):* gpt-oss's `num_ctx` goes to **32768**, where 15.5k is 47 %.
    gpt-oss never shares the GPU with qwen4, and the larger window costs little memory. The client's default is
    32768, and qwen4's 49152 is set per model, like its timeout.
- **The machine:** simulations stay on CPU cores (I), models on the GPU. The two local models together (about
  65 GB and 74 GB) don't fit the H200 with a margin, so their runs don't overlap; Opus can run alongside either.
- **Keep-alive:** the system Ollama sets none, so it unloads a model after 5 idle minutes, and a molecule's
  decisions come about 15 min apart (one run between them). Every call would then reload 65–74 GB inside its
  timeout; Phase 0 never paid that, its calls came back to back. Each request sends `keep_alive` (30 min, an option
  of the client), longer than a run. The batch script unloads its model when the batch ends (`keep_alive` 0), so
  the next local model has the GPU. The smoke run measures a cold load.
  - *Measured 2026-12-20 (step 2):* a cold call took 95.7 s for gpt-oss and 115.9 s for qwen4 (load and a short D4
    answer), a warm one about 1 s; Ollama reported the model loaded for 30 min after the last call. A cold call is
    close to gpt-oss's 120 s timeout, so the batch script also loads the model before the runs start (one request
    with `keep_alive`).
- **One call at a time per local model:** a batch's six molecules start together and their decisions bunch up. The
  system Ollama doesn't set how many requests it serves in parallel, so calls to a model this large likely queue,
  and the wait counts against the timeout: six qwen4 D3 calls of about a minute leave the last one near its 420 s
  before it starts. The client takes a file lock per local model across processes (an option) and counts the
  timeout from when the call is sent; the wait is recorded beside the call. Opus calls don't take it.
- **A shared server:** the system Ollama listens on the network, so other users' calls or models can slow ours or
  push ours out of memory. Nothing to fix beyond the keep-alive; the recorded latencies and load times would show
  it.
- *Decided 2026-12-20 (user decision, roadmap M55): as above.* Higher reasoning effort for gpt-oss at D3 (P7) can
  come after the exit, as a variant, so the exit compares the models as Phase 0 measured them.

**R. Consent and what leaves the machine.** The gate of `llm.py` moves with the client: a cloud provider, a
`:cloud` Ollama tag or a non-loopback `api_base` needs explicit consent (`allow_cloud`).
- **What users run:** the package's client calls models through LiteLLM only: a local model on Ollama, or a cloud
  API with the user's own key. Whatever the backend, the client takes the JSON out of the reply, validates it
  against the decision's schema and re-asks with the expected fields (P). A provider's own JSON-schema mode
  (Ollama's `format`, a cloud API's structured output) only makes a valid first answer likelier.
- **LiteLLM pinned:** the `agent` extra allows any version below 2. It is pinned to the tested 1.110.x
  (`litellm-core>=1.110.2,<1.111`), as the roadmap asks (section 3), because LiteLLM's translation of Ollama
  options (`response_format`, `num_ctx`, `reasoning_effort`) changes between minor versions. Phase 6 sets the range
  users get.
- **Opus:** users reach it through the Anthropic API with their own key, through the package's client. Our Phase 4
  runs (the exit and the Phase 0 rerun of step 3) reach it through headless Claude Code on the subscription (user
  decision, 2026-12-20). That backend moves from `evals/phase0/llm.py` to `evals/phase4/` and is handed to the
  `LLMDecider` as its client; the package doesn't ship it. Its call stays isolated as in Phase 0 (no tools,
  settings, MCP servers or saved session, a neutral folder), and the path to `claude` comes from an option, not
  from the VS Code extension folder. So the exit's Opus runs don't take the path users take; after Phase 4 our
  Opus runs move to the API ("Not in Phase 4").
- What a cloud model receives: the digests (residue and bead names, bead types, statistics, tags, the history
  lines) and the prompts. Never trajectories, structures, itp or input files, or file paths; the digest tests check
  for paths.
- The consent and the endpoint of each call go into `parameterization.json` and the call records (`llm/`).
  *Step 4:* `state.json` ("deciders") and the journal hold them instead of `parameterization.json`, which is
  written before any decider is known ("Files").
- The CLI flag is Phase 6's job. In Phase 4 the exit's run scripts give consent for Opus only.
- *Decided 2026-12-20 (user decision, roadmap M56): as above.* The test molecules are public tutorial data or
  our own runs.

**S. Budgets.** The roadmap listed calls, tokens and wall time; cost was dropped because it is unknowable for local
models. Our Phase 4 runs reach Opus on the subscription (R), so they cost no tokens either; users on the API pay
per token.
- *Decided 2026-12-20 (user decision, roadmap M57):* no new limit. Calls are bounded by construction: 10
  iterations, two decisions each, at most 4 attempts a decision (P), so about 80 calls at worst and about 20 in a
  normal run.
- **A timeout per call, set per model** (an option of the client), with bounded retries, then `failed`. From the
  slowest single calls in Phase 0 (gpt-oss 22 s and Opus 18 s in the run of 2026-12-18; qwen4 279 s over all its
  888 single calls): 120 s for gpt-oss and Opus, 420 s for qwen4, about 1.5 times its slowest. The smoke run
  (step 6) checks the latencies on live digests, which are longer (O's history), and a timeout goes up if they
  come close.
- Calls, tokens and model time are recorded per call and reported beside the simulation time.
- For users on the API, from Opus's Phase 0 run of 2026-12-18 (250 calls: 1.04M input and 158k output tokens; a D3
  prompt about 5.3k, the median of all about 3.6k, about 600 output) plus O's history (about 1.5k more a D3): about
  100k input and 12k output tokens in a 10-iteration run.
- A limit (calls, tokens or cost) can come in Phase 6 for users who pay per token.

**T. The exit.**
- **Baseline:** the RulesDecider's labels on the current code. That is the Phase 3 exit for GPC, NAPH, LTRP and 2T
  (judged again at step 8, unchanged), and the step 8 reruns for 1MNA and TPP. M50 and U leave them as they are.
  If Phase 4 changes code that the RulesDecider uses (for example comparison 2's check), the baseline runs again
  first.
- **Order of labels:** `accepted` > `accepted_with_caveats` > `not_acceptable` > `needs_*` and `failed`. A tie is
  no worse; the score still shows what lies behind it (failing terms, mean overlap, SASA, the itp to use).
- **Criterion:** for at least one model, on all six molecules:
  - no label is below the baseline;
  - no run ends `failed` (P);
  - every number in the summary and report comes from code (P5; model text only in fields marked as the model's).
  All three models are reported; the default is chosen from these results (M12, Q).
- **Repeats:** one run per model and molecule. Where a label differs from the baseline, that model's run and the
  RulesDecider's run once more each, to tell a decision from noise (P11).
- **The score,** beyond Phase 3's columns: model calls, tokens and model time; re-asks; steps that mix kinds and
  steps with no action on a failing term (N); iterations after the rules ran out (M50); the itp to use (U).
- **Scheduling:** one model's six molecules side by side, 12 cores each (72 cores), as in the Phase 3 exit; the
  three batches one after another, about 3 h each, so about 10 h. Running Opus alongside a local model would need
  8 cores a molecule (slower reruns) and 12 or more simulations at once, a load Phase 3 never measured; it would
  save about 3 h.
- *Decided 2026-12-20 (user decision, roadmap M58): as above.*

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

**V. The hold-out guard (7b, guard 3).** Guard 3: before Phase 5, and after any rule change that affects stage
choices, run the hold-out set once; a change that helps the test set but hurts the hold-out is reverted. RC1's
hold-out note reasons from chemistry only, and RC2–RC25 say "Not run", although several change stage choices
(RC11, RC13, RC18, RC20, RC23); Phase 3 left the hold-outs to Phase 5. Comparisons 1–3 exist to decide rule
changes, each on one molecule, which is the case the guard is for: comparison 2's check would move R27 from T + J
to I. Each look at the hold-outs leaks something, so the looks are batched.
- *Decided 2026-12-20 (user decision, roadmap M59):*
  - **Candidates:** a rule change a comparison suggests is a candidate. It is logged in `rule-changes.md` and run
    from `evals/phase4/` (the comparison script passes its variant in), not applied in `shaker/`. Prompt variants
    fall under guard 2 (all six test molecules), not guard 3.
  - **One check, at the end of Phase 4:** the four hold-outs (SPER, CIT, GSH, FMN) with the model T proposes as the
    default, dev profile, under the current rules and under the current rules plus the candidates. That is 8 runs,
    side by side on 12 cores each (96 of 256 cores), about 3–4 h.
  - **Hurts:** a lower label in T's order, or a run that ends `failed`, on any hold-out. Where a label differs, both
    arms run once more (P11). Candidates that don't hurt are kept: they move into `shaker/` with their RC entries.
    If the candidates together hurt, they are dropped, or the user picks which to check alone.
  - **The backlog:** the first arm (the current rules) is also the hold-out check of RC2–RC25. It is an absolute
    check: it can show that the rules do badly on molecules they weren't developed on, not which change did it, and
    those RC entries say so. If no comparison leaves a candidate, the check is the first arm alone, which guard 3
    asks for before Phase 5 anyway.
  - **Who looks:** the hold-outs aren't inspected before the check. The user starts it and sees its results first.
  - **Before it can run:** the hold-outs' AA references (500 ns, 200 ps a frame, as the others), if they don't exist
    yet (not checked, as above); and the constructions in the digests (O), for FMN.

## Comparisons

Each one is TPP or 1MNA, except where it says otherwise. A prompt or rule variant that helps a molecule is run on
all six before it is kept (7b, guard 2), and goes into `rule-changes.md` (guard 4). A rule variant is also a
candidate for the hold-out check (V, guard 3), and stays out of `shaker/` until then.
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
     If it is kept, R27 moves from T + J to I in `rule-classification.md`, which needs approval.
     *2026-12-21 (user):* the check is per step: a step adds at most one proper per central bond, and a later
     step may add another on the same bond if its torsion still fails then. It is `one_proper_per_step` in
     `evals/phase4/variants.py` (V). Rebuilt from step 8's runs, the RulesDecider's iteration 4 step on TPP
     loses D04 and keeps D02. *Ran 2026-12-21* (RulesDecider,
     `evals/phase4/results/2026-12-21_comparison2_one_proper.md`): with D02 alone both torsions passed, but D04
     came back at iteration 6 and D02 failed again. The run ended 16 failing terms against the rules' 13, so the
     check is no candidate as it is. *Then (user, 2026-12-21):* the stricter `one_proper_per_bond`, one proper per
     central bond at any time (a step may swap it). It also judges single actions, so the RulesDecider turns to
     refinements or S11's alternatives where the per-step check let the second proper in. TPP with the
     RulesDecider, *ran 2026-12-21* (same results file): D02 passed throughout, D04's torsion and D01 failed; 15
     failing terms against the rules' 13 at the same iteration with the same steps, and a higher mean OC (0.680
     against 0.654). Not a candidate either; TPP's label is the same in all three runs;
   - each with and without the 1-3 bond of comparison 1.
3. **A narrow `mean-off` angle** (1MNA ARO2-CO1-ARO3): no extra run. If the models also end on it, the question
   deferred in Phase 3 goes to the user with the exit's results.
4. **A crash that nothing repairs:** no extra run. From the exit journals: after the orchestrator went back, did a
   model use another quadruplet or `remove_term`, and did it help?

**Cost of comparisons 1 and 2:** about 16 full TPP runs and 2 single-iteration ones.
- Comparison 1: its prompt with each model (3); the exit's runs are the other arm.
- Comparison 2: the two itp runs without a model (2); its prompt with and without comparison 1's, per model (6);
  its policy check with and without comparison 1's prompt, per model (6), and once for the RulesDecider (1).
- A TPP run took 2:15–2:17 in Phase 3 with the RulesDecider; model calls add to that. One local model's five runs
  side by side at 12 cores, with the RulesDecider's and the no-model runs alongside: three batches of about 3 h, so
  about 10 h.
- Not counted: repeats where a label differs (P11), and guard 2's runs on the other five molecules for a variant
  that helps (up to an exit's worth, about 10 h, per variant).

## Files

| file | content |
|---|---|
| `shaker/agent/llm.py` | the client: LiteLLM json-schema calls, JSON parsing and validation, consent, retries, timeouts, keep-alive, the per-model call lock, truncation check, usage |
| `shaker/agent/digests.py` | D1–D4 digests (D3's only, since M62) from a `Question`, from `evals/phase0/scenarios.py`, with the constructions (O) |
| `shaker/agent/prompts/` | the system prompt and D1–D4 (D3 only, since M62), from `evals/phase0/prompts/` (tagged), updated per O |
| `shaker/agent/deciders.py` | `LLMDecider`: digest and prompt, the client, the answer; `Question`'s flag for M's last question |
| `shaker/agent/criteria.py`, `orchestrator.py` | U: the itp to use, in `summary.json` and the message |
| `shaker/agent/orchestrator.py` | M (ask when the rules have nothing left), P (Phase 0's re-asks for a model); the model block in each decision event |
| `pyproject.toml` | the `agent` extra pins LiteLLM to 1.110.x (R) |
| `evals/phase0/` | uses the package digests and prompts; `scenarios.py` builds `Question`s from its fixtures |
| `evals/phase4/claude_code.py` | the headless Claude Code client for our Opus runs (R), from `evals/phase0/llm.py` |
| `evals/phase4/` | run and score scripts, from `evals/phase3/`; the comparisons' candidate variants and the hold-out check (V); results |
| `tests/` | the client with a fake LiteLLM (no network), digests, `LLMDecider` with scripted replies, the orchestrator with a fake runner |

The parameterization folder gains `llm/`: one JSON per call (prompt, raw reply, thinking, tokens, latency, seed,
endpoint), and the model's thinking as plain text beside it (`NNN_….thinking.txt`) when the endpoint returns it.
Each decision event in the journal names its file and hash. `state.json` ("deciders") and a `decider` event in the
journal record the model, the endpoint, the consent, the Ollama and LiteLLM versions, and the hash of the prompts,
for each run or resume whose decider differs from the last. `parameterization.json` is written once, before
any decider is known, so it doesn't hold them. Every record keeps the endpoint without a user, password or query
string, which can hold credentials.

## Order of work

1. **U** (the itp to use), in `criteria.py` and the summary, with tests; the existing runs judged again on copies
   to confirm the itp named doesn't change. *Done 2026-12-20.*
2. **The client** (`llm.py`), moved from Phase 0, with tests on a fake LiteLLM: invalid JSON, a missing field, a 5xx,
   a timeout, a rate limit, a truncated prompt, `keep_alive` sent, and the call lock held across two processes (Q).
   The `agent` extra pinned (R). The Claude Code client goes to `evals/phase4/` (R), with its usage-limit pause.
   Phase 0's harness calls both. *Done 2026-12-20:* `ModelClient` in `shaker/agent/llm.py` (31 tests), Claude Code
   as its backend in `evals/phase4/claude_code.py` (checked on a fake `claude`), Phase 0's `llm.py` on the package
   client (JSON mode only); a live D4 call to gpt-oss and qwen4 through it was valid and accepted, cold and warm.
3. **Digests and prompts** (O), moved and updated, with the constructions; `scenarios.py` builds `Question`s from
   its fixtures. Check: the Phase 0 scenarios on the package digests, 3 models × 19 scenarios × 10 (about 3.5 h,
   mostly qwen4), with qwen4's prompt plus output measured (Q); digest sizes measured on the six molecules' exit
   states. *Done 2026-12-21* (`evals/phase0/results/2026-12-20_phase4_step3.md`):
   - Opus 190/190, gpt-oss 190/190 and qwen4 189/190 (an R21 slip in D2), in 89 min.
   - The run found a G wording that gpt-oss misread, and reading the prompts against the code found eight more
     errors. All were fixed, and every scenario ran again.
   - Re-scoring the 570 tagged answers of 2026-12-18 changed no verdict.
   - Digest sizes are under O; qwen4's window under Q.
4. **`LLMDecider`**, and the orchestrator for M and P, with tests: scripted replies (refused, re-asked, refused again),
   a resume in the middle of a decision, M's extra D3 with its flag. *Done 2026-12-21:*
   - `LLMDecider` and `NoAnswer` are in `deciders.py`, with the answer checks moved there from the orchestrator.
     A policy re-ask shows the model its earlier answer and code's reasons. It shares the decision's re-ask budget.
   - The orchestrator asks M's last D3 (`nothing_left`), writes each call to `llm/`, and puts the model block in
     the decision event. It records the decider in `state.json` and marks D3 steps for N (`kinds`, `on_failing`).
     The summary totals the model's requests, tokens and time.
   - 19 tests on a scripted backend (`tests/test_agent_llmdecider.py`).
   - Per-model settings (qwen4's 49152 and 420 s) come with the run scripts in step 6.
5. **Comparison 2's first part** (two TPP runs, no model). It can run any time; before step 7, so its result can
   shape the prompt. *Done 2026-12-21* (`evals/phase4/results/2026-12-21_comparison2_part1.md`): without D04, C3
   fails on the same 13 terms as with both propers; without D02, on 15. The second proper adds nothing on TPP.
6. **Smoke run:** GPC and 2T (constructions) in the smoke profile with each model. Check the journal, `llm/`, the
   digest sizes, the latency, a cold load, the waits for the call lock and qwen4's prompt plus output (Q).
   *2026-12-21 (user):* TPP too, nine runs. Its D3 digests are the largest (11.0k tokens at exit states) and its
   histories the longest, so qwen4's window and timeouts are checked where they are tightest, and the policy's
   re-asks on states like those where Phase 0 saw most refusals. 2T, which ended under M39 in the exit, checks
   M50's question. Scripts: `evals/phase4/run_model.py` (one molecule with a model; the warm-up and unload of a
   local model) and `run_batch.sh` (one model's batch).
   *Done 2026-12-21* (`evals/phase4/results/2026-12-21_step6_smoke.md`): no timeout or truncation. The slowest
   calls took 24, 121 and 19 s, and qwen4's largest used 52 % of its window. A cold load takes about 100 s. There
   were three hangs (10 min each) and four crashes. gpt-oss ended `failed` on TPP and 2T. Both times its second answer removed the last dihedral
   through a type-10 angle and refined that angle (R35/R36), after its one policy re-ask (P) had gone on another
   error. The rule was in the prompt; the link between the two terms wasn't shown. Fix (user, 2026-12-21): a
   type-10 angle's "term" cell names the dihedrals through it, the refusal names the dihedral that switches the
   angle, and D3's prompt says both.
7. **The exit** (T): six molecules × three models, dev profile, scored per 7b against the baseline.
   *Ran 2026-12-21* (`evals/phase4/results/2026-12-21_exit.md`):
   - T holds for qwen4 (the baseline's label on all six) and for Opus (five the same, 2T better). gpt-oss fails
     it: R30 refused its D3 answer twice on 1MNA, TPP and LTRP, so those three runs ended `failed`.
   - P5 held in all 18 runs.
   - Comparison 3's question goes to the user: qwen4 and the rules both end 1MNA on the narrow angle alone.
   - *Then (user, 2026-12-21):* the R30 fix, as the type-10 one.
     - The D3 digest gives a skip-bead angle's chain angles in its tag ("skips B (spans A…)"), leaving out
       those a rigid unit or a constraint triangle fixes.
     - The tag `skip_bead`, which a model could read as an instruction, becomes "skips B" in D2 and D3: the
       beads the term skips (user). In Phase 4's answers no model had read it that way.
     - R30's refusal names the skip-bead angle and its chain angles by ID: keep one side, not both.
     - D3's prompt says both, and that a swap removes one side in the same step.
     - In the smoke run and the exit, R30 refused 9 first answers whose actions each passed on their own,
       with all three models. It ended gpt-oss's TPP and LTRP runs.
     - No other refusal depends on a link between terms that the digest doesn't show: from the policy's
       checks, and from every refused answer of steps 6 and 7.
   - *Repeats (user, 2026-12-21):* the models' P11 repeats aren't run: the prompts change, so they would
     repeat a decider that is being replaced. The fix runs the six molecules again with the models (guard 2),
     and that is the exit the default is chosen from; P11 applies to its labels. The RulesDecider's 2T repeat
     runs now, since the rules don't read the prompts and Opus's 2T label came from M50, not R30. *Ran
     2026-12-21:* the same result, `not_acceptable` at iteration 2 (M39) on the same two angles.
   - *The second exit, ran 2026-12-21/22* (`evals/phase4/results/2026-12-22_exit2.md`):
     - T holds for qwen4 and Opus, with the same six labels; gpt-oss fails it (1MNA and TPP `failed`).
     - 2T is better than the baseline for all three. Asked under M50, each model added the 1-3 bonds across
       the two angles whose k is at the cap.
     - Guard 2: no label is worse than in the first exit, and Opus and qwen4 had no re-ask, so the R30 fix
       is kept.
     - Still to run: qwen4's and Opus's 2T repeats (P11).
   - *Digest and prompt changes (user, 2026-12-22), not run yet:*
     - S11 in short: each line names the action the fix order would take, and R30's blockers by ID ("refused:
       add_angle A06 (R30 with A11)"). The report and `Policy.unfixable` keep the full text. qwen4's largest
       TPP prompt goes from 35 556 to 23 632 characters; its S11 section from 16 511 to 4 145.
     - An action not listed as allowed: D3.md says it is refused on its own and can pass with the change
       that unblocks it in the same step. The re-ask names such actions in a refused answer, and says a
       refused action is refused again unless the step changes what blocks it (gpt-oss's 1MNA run sent the
       same refused answer twice).
     - The topology table's "added" column names the action, not the rule ID, which the models don't know
       ("iteration 3 (add_1_3_bond)", "changed at iteration 5 (scale_k)").
     - With it (user): the digest and D1.md describe the terms that join two rigid fragments through their
       dummies, instead of naming them "divide and conquer", which a model would read at face value.
     - Everything a model reads checked for words it can't know (user): "the skill's order", "the
       orchestrator", "the survey" and "the model" (for the CG model, or for the model itself) are gone; the
       tags `S08` and `link` read `optional_fix` and `joins_fragments`; "(G)" is dropped; the system prompt
       says what AA, CG, OC and its marks, and "the policy" are. Standard MD terms (1-3 bond, type 10, LINCS,
       itp) and the tags D2 and D3 define stay. The prompts test fails on a candidate ID or on "divide",
       "skill", "orchestrator" or "survey".
     - Prompts hash `2ebb7688b407…`. Guard 2 runs the six molecules with the three models; qwen4's and Opus's
       2T repeats move to that round.
   - *The guard-2 round, ran 2026-12-22* (`evals/phase4/results/2026-12-22_exit3.md`):
     - T holds for qwen4 and Opus, with the second exit's six labels (2T better than the baseline), no re-ask and
       no `failed` run. gpt-oss fails it (TPP and LTRP `failed`).
     - Against the second exit, gpt-oss has 1MNA better and LTRP and 2T worse; its R30 refusals are nearly gone,
       and its two failures came from the same-step clash message (beads, not IDs) and from R22 offering a 1-3
       bond that R19 refused.
     - The largest prompts are about 28 % shorter; qwen4's model time is unchanged, as its replies take most of it.
     - For the user: whether guard 2 keeps the changes, and whether this round counts as P11's 2T repeats.
   - *The thinking is saved (user, 2026-12-22):* each call's record in `llm/` keeps the model's reasoning next to
     its reply ("thinking"), when the endpoint returns it: Ollama and the API through LiteLLM, not our Claude Code
     backend. It took about 90 % of gpt-oss's and qwen4's output tokens in the guard-2 round, and was dropped.
     For reading, it also goes beside the call's JSON as plain text, with each reply's answer and, on a re-ask,
     code's reasons (`llm/NNN_<decision>_i<iteration>_a<attempt>.thinking.txt`, user).
   - *Four changes to the harness after a review of the three rounds (user, 2026-12-22):*
     - A step refused twice keeps the part that passes, with two safeguards on removals (M60).
     - An outage or a technical failure stops the run without a label, to be resumed (M61).
     - A model is asked at D3 only (M62).
     - The changes of an undone run come back one at a time (M63).
     - Checked offline on every saved D3 (229 answers of the 54 model runs and the 6 baseline runs): the 207 digests
       are the same, and so are the policy's verdicts and the rules' steps, except in gpt-oss's guard-2 run of 1MNA
       (M63).
     - D3.md loses its lines on objections, so every D3 prompt changes, though its digest doesn't (prompts hash
       `fe5e3d7072d3…`). For qwen4's and Opus's TPP, the open objection also leaves the prompt. Both are guard 2's to
       check in the next round.
   - *The guard-2 round for the four changes (2026-12-23, `evals/phase4/results/2026-12-23_exit4.md`):*
     - T holds for qwen4 and Opus, with the same six labels as in the last two rounds and no refused answer. gpt-oss
       fails it for the fourth time (TPP and LTRP `failed`, each on a step with nothing that passes).
     - The three models together made 81 calls instead of 200.
     - TPP's D03 crashed in 5 of 5 runs with a 1-3 bond in place of its angle A03, and in 0 of 3 with the angle as a
       term (the open rule question).
     - Fixed after it: an action that a step lists twice counts once (a step of gpt-oss's LTRP was refused for it).
   - *A candidate rule for that question (user, 2026-12-23,
     `evals/phase4/results/2026-12-23_no_stand_in_near_180.md`):* a 1-3 bond may not stand in for a dihedral's angle
     that came near 180° in the last run (R22, `no_stand_in_near_180` in `evals/phase4/variants.py`). On the saved runs
     it refuses exactly the five steps that crashed. TPP with qwen4 and Opus ran without a crash; the label is the
     same, and the failing terms are within the spread of the earlier rounds. *Kept as a candidate (user, 2026-12-23),*
     logged as RC26, without the run on all six molecules: on the other five the saved questions don't change.
   - *Comparison 1 on TPP, ahead of step 8 (user, 2026-12-23 and 24,
     `evals/phase4/results/2026-12-24_comparison1_tpp.md`):* three candidates in `evals/phase4/variants.py`, two runs
     per model each, all with RC26:
     - `exempt_pair` (a paragraph in D3's prompt): Opus passed twice, qwen4 didn't follow it.
     - `held_apart` (the same from code, in the digest): both models followed it, and no run passed.
     - `swap` (code lists the whole swap when a skip-bead angle is refused only for chain angles whose geometry 1-3
       bonds hold), with `held_apart`: 3 of 4 passed, one of them qwen4's first pass of TPP. The fourth missed on one
       dihedral, OC 0.639 for a limit of 0.65.
     - The other five molecules' saved questions don't change with `held_apart` and `swap`.
     - *On hold (user, 2026-12-24): `held_apart` and `swap` stay out of the package's digest until more molecules have
       tested them.* Only TPP has so far. Then, if they hold up:
       - Look first at whether a new molecule has such a pair or swap at all, and whether the listed step helped: the
         models took a listed swap every time, so a bad one would be followed too.
       - Move both from `evals/phase4/variants.py` into `shaker/agent/digests.py`, with their tests, and check that
         every saved question gets the same text as with the variants. `exempt_pair` is dropped: qwen4 didn't follow it,
         and `held_apart` says the same.
       - `no_stand_in_near_180` (RC26) stays a candidate of its own. All the runs above had it on, so the two haven't
         been run without it.
       - Known slip: in 2 of 48 replayed answers qwen4 left out a swap's dihedral, and the policy accepts that.
8. **Comparisons 1–4** (about 10 h for 1 and 2, more for repeats and guard 2). *2026-12-24, from saved runs
   (`evals/phase4/results/2026-12-24_comparisons_2_to_4.md`); comparison 1 is under step 7:*
   - *Comparison 2, the prompt arm:* in TPP D04 failed in all 34 stable runs that held D02 and D04 with comparison 1's
     1-3 bonds, and passed in 19 of 20 with D02 alone. The prompt variant `two_propers` (of two propers on one central
     bond, the one whose dihedral fails goes) was replayed on saved questions: Opus followed it in 37 of 37, qwen4 in 31.
     It also changed qwen4's steps on other molecules, so it isn't kept as it is. The same advice in the digest, only
     where it applies, is on hold with `held_apart` and `swap`.
   - *Comparison 3:* 1MNA's ARO2-CO1-ARO3 failed in all 104 stable runs. The run reproduces the three distances that fix
     it, so nothing allowed can move it. The user chose to test a justified pass in C3 for such an angle:
     `angle_held_by_distances` (RC28).
   - *2T:* its two failing angles, k at the cap, failed in 24 of 24 stable runs without a 1-3 bond across them and passed
     in 10 of 10 with it. The user chose to test it in the fix order: `bond_across_capped_angle` (RC27).
   - *Both on 1MNA and 2T with the RulesDecider* (`evals/phase4/results/2026-12-24_two_rule_candidates.md`): both end
     `accepted_with_caveats` instead of `not_acceptable`. 2T's model is better (mean OC 0.825 to 0.897); 1MNA's is the
     same, only the verdict changes.
   - *On hold (user, 2026-12-24): RC27 and RC28 stay candidates until more molecules have tested them, as `held_apart`
     and `swap` (step 7).* One run each so far, and on the saved runs of the other four molecules neither acts. Then:
     - Look first at whether a new molecule has such an angle at all: one with k at the cap and a 1-3 bond still allowed
       (RC27), or one whose three distances pass with nothing left to try (RC28).
     - RC27: decide whether it waits while the step has another term to add. It gave 2T a third bond that isn't needed, on
       one side of a symmetric molecule. If it waits, 2T is run again.
     - RC28: check that each angle it passes has no fix that a model or a person finds. It changes the verdict, not the
       model, so a wrong pass would hide a term that can be fixed.
   - *Comparison 4:* no new rule. No model used another quadruplet after going back, and two known causes explain 16 of
     the 21 crashes.
9. **The hold-out check** (V), when the user starts it. Candidates so far: `no_stand_in_near_180` (RC26).
   On hold until more molecules have tested them: `held_apart` and `swap` (step 7), RC27 and RC28 (step 8).
10. **Results** in `evals/phase4/results/`. The deferred questions (comparisons 2 and 3) go to the user. A default
    model is proposed.

## Not in Phase 4

- **Phase 5:** the hold-outs (SPER, CIT, GSH, FMN) beyond V's one check, replicate runs for metric noise (P11).
- **Phase 6:** the CLI (consent flag, model options), the report, packaging.
- **Few-shot examples:** Phase 0 reached 92–100 % without them, and they would need molecules outside both sets
  (7b).
- **Free-agent mode, approval callback, cost budgets:** roadmap 7 and 3.
- **Opus through the API for our own runs** (after Phase 4, user decision 2026-12-20): Phase 4's Opus runs use
  the subscription through Claude Code (R). Users reach Opus through the API, so our later runs (Phase 5's
  hold-outs and any rerun of the exit) move to the API with a key, and the Claude Code client is retired.

## Done when

- The `LLMDecider` runs the six test molecules end to end with each of the three models in the dev profile, and
  they are scored per 7b against the RulesDecider.
- T's criterion holds for at least one model.
- The comparisons are recorded, and the deferred questions are answered or put to the user.
- V's hold-out check has run, and each candidate rule change is kept or dropped by it.
- The tests pass with and without the `agent` extra, ruff is clean, and the Phase 0 scorer runs on the package
  digests.
