# Shaker agentic parameterization: implementation plan

## Objective

Provide a headless Shaker feature that uses a user-selected language model to
perform iterative Martini 3 **bonded** parameterization of a small molecule
against an atomistic reference. Model access uses the LiteLLM Python SDK, with
local Ollama and cloud-hosted models such as Claude as initial targets.

The user supplies an atomistic structure and trajectory, residue name, and a
finished Shaker mapping, including bead types and charges. The agent must not
change the user's mapping or bead types. Mapping definitions may intentionally
repeat atoms, include hydrogens, or leave atoms unmapped.

The intended outputs are a CG topology, checkpointed simulations, auditable
analysis and decisions, and a human-readable report. The output must clearly
distinguish a model that passed the specified checks from a partial, failed,
budget-limited, or scientifically unvalidated result. Expert review remains
necessary.

## Decisions and alternatives to evaluate

1. **Headless Python API and CLI.** The primary interface should accept files
   and a mapping and run independently of Jupyter. This supports local use,
   scripts and clusters and is easier to test. Retain the existing
   notebook-oriented skill as a separate user workflow; a notebook adapter can
   be added later. Generate a report notebook from recorded results rather than
   treating arbitrary notebook editing as the agent's execution interface.
2. **LiteLLM SDK, not a mandatory gateway.** Use LiteLLM's Python interface to
   normalize provider interactions. Keep it an optional Shaker extra, with lazy
   imports and clear installation errors. No hosted proxy is required. MLflow
   can be added later for opt-in tracking, tracing and evaluation; its gateway
   is another routing option, but is not part of this initial implementation.
   Check compatibility with the `litellm-core` distribution, which uses the
   `litellm` Python namespace, and avoid installing both overlapping
   distributions in the same environment.
3. **Unattended by default, bounded and inspectable.** The user chose
   unattended runs by default, with configurable iteration, tool-call, time,
   token and, where measurable, cost limits. Provide an optional approval
   callback before a simulation, including its proposed topology changes.
   Exhausted budgets and unavailable measurements must not be reported as
   success. Scientific rules and user safety take precedence over autonomy.
4. **Explicit cloud consent.** Require affirmative consent before sending
   molecule-related data to a cloud or uncertain endpoint. Explain which
   mapping, topology, prompts and reports may be transmitted. Do not send raw
   trajectories or structures to the model. Never automatically fall back
   from local to cloud. Loopback Ollama is only a local network endpoint, not
   proof that the server uses a local model; document this limitation and
   require consent for known cloud models or unknown routing.
5. **Tools and enforceable checks, not arbitrary execution.** Let the model
   select actions and propose parameter changes, while deterministic Shaker
   code performs measurements, modifications, simulation and validation.
   Do not grant the model a shell, arbitrary Python execution, unrestricted
   file editing, raw GROMACS flags, executable paths, or force-field paths.
   Validate model-supplied arguments and topology changes independently.
6. **Skill as scientific guidance.** Use
   `agentic_automation/SKILL.md`, `martini_rules.md`, and
   `shaker_reference.md` as source material. Separate notebook/Claude-specific
   operating instructions from portable scientific guidance; review the rules
   with a domain expert rather than assuming every heuristic is universal.
   Keep references and licensing information with any packaged skill.
7. **Rigid and fused units are in scope as a later phase.** Plan support for
   Shaker's virtual-site generators. Until implemented and validated, detect
   cases needing that support and stop with a clear explanation instead of
   silently treating them as ordinary flexible molecules.
8. **MCP, MLflow and automatic mapping are future extensions.** Design the
   core so tools can later be exposed through MCP or tracked in MLflow, but do
   not require either for the first implementation. Tracing must be opt-in:
   prompts, model output and molecular metadata may be sensitive.

## Inputs and outputs

### Input contract

- User-provided AA structure and trajectory, residue name and ordered Shaker
  mapping. Require reference files that are appropriate for the analysis,
  including trajectories made whole / PBC-treated where needed.
- Optional molecule name, SMILES and author metadata; do not infer them from
  the example notebook. Bead order determines topology indices.
- Model identifier, provider endpoint and credentials supplied using the
  provider's normal secure configuration. Never store credentials in project
  specifications, logs or source code.
- Explicit cloud permission, runtime budgets, GROMACS resource configuration,
  and optional simulation approval policy.

### Output contract

- An isolated per-project directory with mapped trajectory, SASA results,
  CG topology and simulation checkpoints, logs, metrics and plots.
- A persistent journal of tool calls, results, errors, model and software
  versions, iteration choices and justifications. Include reproducibility
  metadata such as input hashes, settings, and relevant random seeds when
  available; do not record credentials.
- A report and generated results notebook containing the final topology,
  iteration history, validation results, stop reason, remaining issues and
  caveats. Retain earlier topologies and results for comparison and recovery.
- Explicit outcomes such as `validated`, `incomplete`, `needs_review`,
  `failed` and `budget_exhausted`. Define how each is reached and do not call
  a topology validated merely because a model says so.

## Architecture

```text
Python API / CLI
    -> project and persistent workflow state
    -> bounded agent loop and LiteLLM adapter
    -> validated Shaker tool registry
    -> deterministic scientific policy and analysis
    -> Shaker / GROMACS in an isolated project workspace
    -> checkpoints, journal and report
```

Keep the model adapter, project state, tools and scientific policy separable
so they can be tested without an LLM, network access or GROMACS. Keep the
public API modest; choose final module and command names during implementation.

### Project and execution isolation

- Define project creation, loading, status and resume semantics, with
  versioned persisted state and a refusal to overwrite existing projects
  without explicit user action.
- Resolve input paths and validate that the residue and required mapping
  fields exist. Preserve mapping order and repeated atom names.
- Limit all model-controlled writes to the project workspace; consider
  symlinks, path traversal and stale or partial output files. Treat external
  input files as read-only.
- Several current Shaker calls use the process working directory and global
  display options. Restore both on errors and interruptions. Either run each
  project in a separate worker process or serialize all such operations;
  document that a lock around only agent operations cannot protect unrelated
  threads changing global process state.
- Preserve `runSim` checkpointing, logs and status, and prevent overwriting or
  deleting unrelated existing files. Long-running simulation execution must
  expose progress, cancellation and explicit failure states. Resume only from
  durable, verified state; avoid repeating an interrupted side effect blindly.

### LiteLLM and agent loop

- Encapsulate `completion()` behind a small client interface and use a fake
  client for deterministic tests. Support configured model identifiers,
  provider endpoint, explicit timeouts and output-token limits. Map provider
  errors to actionable failures, without silently changing providers.
- For Ollama, support the `ollama_chat/` path and explicit `num_ctx` when
  configured. The effective context depends on the model, server and memory;
  inspect actual server behavior rather than claiming the configured value
  guarantees enough usable context. Avoid unsupported parameters instead of
  silently dropping scientific or safety-related settings.
- Implement bounded, sequential tool dispatch with JSON Schema validation,
  tool-name allowlisting and structured, actionable errors. Treat malformed
  JSON, unknown tools and invalid argument types as recoverable model errors
  within a bounded retry budget. Surface unexpected tool failures.
- Support multiple returned tool calls but do not execute state-mutating tools
  concurrently. Protect against repeated calls and partial execution.
- Detect no-tool responses, truncated responses and context exhaustion; stop
  or recover explicitly rather than treating a plausible narrative as an
  executed action. For long workflows, reconstruct compact handoffs from
  persisted facts and retain critical history; do not invent summaries.
- Measure usage where provided. Treat unavailable or estimated pricing as
  unknown; a hard cost budget needs a trustworthy accounting mechanism and
  must not be silently bypassed.
- Provide a synthetic capability probe for each configured model. Treat
  advertised tool support as a hint, not a guarantee of reliability.

### Tools

Use explicit, typed, narrowly scoped operations. Exact grouping may be adjusted
to minimize coupling, but the workflow needs:

1. Project state, stage, remaining budgets and reference guidance.
2. Map the AA reference and compute mapped-vs-AA SASA.
3. Survey candidate bead neighbours and rings, candidate distances, angles,
   dihedrals and relevant non-neighbour pairs. Treat guessed neighbours as
   candidates, not automatically valid chemical bonds.
4. Measure requested AA and CG observables with matching targets and bins;
   expose structured means, widths, overlap and distribution hints.
5. Estimate initial or additional bonded parameters using Shaker, preserving
   units and bead-index ordering.
6. Create an initial topology and propose validated, structured changes;
   preserve existing comments and record a reason and before/after diff.
7. Prepare the simulation system, run a bounded simulation, and inspect its
   status and logs. Preserve all prior iteration checkpoints.
8. Compare CG with AA and prior CG: bonded observables, SASA and intra-molecular
   distance overlap. Record results with `record_iteration` and retain the
   underlying structured per-term data needed for stop decisions.
9. Record persistent notes, request human input when configured, evaluate stop
   criteria and generate the final report.

Promote or extract shared structured metric helpers rather than parsing
printed text or duplicating Shaker's calculations. Keep figures for humans;
do not require an image-capable model for ordinary decisions. Limit and
paginate model-facing output while retaining full results on disk.

### Scientific policy and validation

Translate objectively checkable requirements from the skill into code; report
each violation clearly. Distinguish hard invariants from scientific heuristics
that need expert judgment. A recorded justification is not evidence that an
unsafe or invalid topology is acceptable.

- Preserve the user mapping and bead types; preserve distance/angle units and
  topology indices.
- Follow the staged workflow: initial bonds/constraints, then obvious angles,
  then more complex angles and dihedrals when CG comparisons justify them.
  Handle rigid-unit exceptions explicitly.
- Check constraint counts and geometry, redundancy, near-linear angles,
  dihedral prerequisites and potential function compatibility. Evaluate
  skip-bead and multimodal cases according to the supplied rules. Where a
  rule is a heuristic or ambiguous, stop for review or record a specific
  scientifically justified exception rather than inventing certainty.
- Compare emergent observables, not only fitted parameters. Track simulation
  stability, LINCS warnings, crashes, SASA and per-term overlap and mean
  offsets. A numerical plateau must not hide an unresolved mismatch.
- Implement the skill's proposed stop conditions, including its ten-iteration
  limit, as a configurable and explicitly reported policy. Check each
  condition using actual available data. Missing metrics, inadequate sampling,
  incompatible bins or an interrupted run must yield an incomplete or
  needs-review outcome, not a pass. Review the SASA tolerance exceptions,
  multimodal handling and plateau calculation with a domain expert.
- Ensure that short smoke simulations cannot satisfy the full production-run
  acceptance criteria.

### Virtual sites

For AA-supported rigid/fused units, implement and validate the frame selection,
alignment, `generate_virtual_sites3` / `generate_virtual_sitesN`, reconstruction
error, exclusions and mass redistribution described by the supplied rules.
Operate on an explicit mapping copy without mutating user input. Test flexible,
rigid and ambiguous cases; require review when assumptions cannot be verified.

## Implementation sequence

1. **Verify provider behavior and dependency packaging.** Test LiteLLM Core's
   tool-call round-trip, validation needs, usage reporting, errors and local
   context settings with mock endpoints and at least one real Ollama model.
   Test Claude separately with consent and credentials. Check offline behavior
   and dependency provenance; manage the optional extra and lockfile using the
   repository's package manager.
2. **Define the project contract and scientific scope.** Specify persisted
   state, privacy gate, budgets, outcome states and run directory layout.
   Validate the existing skill against Shaker's current API and obtain domain
   review of which rules are hard versus advisory.
3. **Implement project, registry and policy foundations.** Add isolated
   project execution, structured results, validated tool schemas, topology
   editing with round-trip preservation, and policy checks. Preserve existing
   behavior for users who do not install the optional extra.
4. **Implement the workflow tools.** Integrate mapping, SASA, neighbour
   survey, measurement, estimation, topology updates, simulation,
   comparisons, iteration recording and reporting. Make failure and resume
   semantics explicit.
5. **Implement the LiteLLM loop, API and CLI.** Add bounded episodes, model
   configuration, explicit consent, structured tool errors, approval
   callbacks, budgets and status/resume commands. Test weak model behavior
   without allowing it to fabricate success.
6. **Implement rigid-unit / virtual-site support.** Include reconstruction and
   mass checks and targeted scientific tests; do not mark unsupported cases
   validated before this phase.
7. **Package and document.** Ship relevant skill resources in the wheel,
   document installation, credentials, privacy, model limitations, resource
   use, reproducibility, troubleshooting and manual takeover. Ensure CI
   covers the optional integration without requiring live model or GROMACS
   services.
8. **Evaluate against reference molecules.** Run the tutorial reference and
   additional curated molecules with expert-reviewed mappings and baselines.
   Compare final metrics, stability, runtime, iteration count and model usage;
   document failures as well as successes.

## Validation strategy

- Unit tests: input and mapping preservation; cwd/global-state restoration;
  project isolation and overwrite protection; topology round trips; schema
  validation; model errors, repetition and budgets; cloud-consent boundaries;
  scientific policies and stop conditions, including missing data.
- Integration tests: Shaker mapping, measurements and comparisons on small
  deterministic fixtures. Exercise GROMACS in an explicitly marked environment,
  including a short smoke run, failure and resume; do not equate that smoke run
  with scientific validation.
- Provider tests: mock HTTP responses for parallel calls, bad arguments,
  timeouts and usage; opt-in live tests for local Ollama and Claude. Check that
  model responses lead to actual verified tool results.
- Scientific acceptance: run the full workflow on the tutorial molecule and
  additional diverse molecules with reference mappings. Compare to a
  human-reviewed baseline, document sampling and limits, and obtain expert
  review. The deliverable is not complete if only a mock tool call succeeds.
- Run the repository's applicable lint, type-check, tests, lockfile check and
  wheel build. Test both a normal installation and the optional agent extra.

## Evidence and open considerations for the implementing model

- Claude tool use, cloud costs and prompt caching require separate consent,
  credentials and live verification. Avoid embedding secrets in any test.
- User approval is needed before downloading models, using cloud services or
  sending molecule-related information externally. A model download can affect
  shared machine resources.
- Review the design's cost and complexity before adding abstractions: an MCP
  layer, MLflow server, generic provider framework, generated notebook and
  automatic topology editor are not interchangeable requirements.
