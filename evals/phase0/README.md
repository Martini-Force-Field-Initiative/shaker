# Phase 0: decision-level evaluation harness

Measures how well a model makes the agent's bounded decisions (roadmap `plans/shaker-agent-roadmap.md`,
sections 6, 6b, 7, 7b) before any agent code exists. Each call is one decision on frozen data from real
200 ns runs; the answer is checked against the skill rules as reviewed in `plans/rule-classification.md`.
Reference topologies are never used as answers (M4/M5).

## Files

| file | what it is |
|---|---|
| `build_fixtures.py` | Freezes one JSON per test molecule from the AA reference and existing CG runs. Uses Shaker for neighbours, rings, measurements, hints, comparisons, overlap, SASA and the estimator. |
| `extras.py` | The few things Shaker doesn't return yet (link provenance, "reaches 140°", estimator values as data, review thresholds). Each item names where it moves (Phase 1 S1/S3/S4, Phase 2 policy). |
| `fixtures/*.json` | 1MNA, GPC, TPP: candidates (pairs, chain angles, chain dihedrals) with AA statistics and tags, plus two snapshots: `iteration1` (bonds only) and `later` (estimator topology for the reference's term list; TPP with the new type-10 rule). |
| `scenarios.py` | 20 scenarios: digest shown to the model, output schema, semantic validation, acceptance check, and the D3 policy checker. |
| `prompts/` | System prompt and one instruction file per decision point; `*_raw.md` variants state the thresholds instead of showing code tags. |
| `llm.py` | One decision call via LiteLLM in `json` (response_format json_schema) or `tool` (one `submit_decision` tool) mode; schema + semantic validation with up to 2 re-asks; Ollama 5xx retries; token counts and a truncation check. Local models only. |
| `run_eval.py` | Runner: model × mode × scenario × seed → `results.jsonl` and `summary.md` (default output under `/local/pcardona/shaker_agent_work/evals_logs/phase0/`). |

## Scenarios

| id | decision | what is checked |
|---|---|---|
| D1-{1MNA,GPC,TPP} | bonds for iteration 1, among neighbour pairs and close non-neighbour pairs | every chemically bonded pair included; no non-neighbour pair (R05) |
| D2-{mol}-{tagged,raw} | angles for iteration 2, from the bonds-only run | only angles in the iteration-2 set (stiff, unimodal, not reproduced, or spanning a distorted close pair; never in a constraint triangle), all of them included, R21 preference in same-DOF pairs |
| D3-{mol}-{tagged,raw} | diagnose and fix at iteration 3, from the `later` run | every action passes policy (R02, R11, R16, R18, R19, R22, R24, R32, R35, R17 effectiveness) and at least one effective action addresses a failing unimodal term or a policy-violating term |
| D4-gpc_sasa_unjustified / _justified | continue or stop with SASA ⚠ | follows the C2 justification test (synthetic history on the real GPC snapshot) |
| D4-1mna_open_terms | continue or stop with failing terms | continue, focusing on a failing term (C3) |
| D4-tpp_mapping_bad / _ok | mapping gate | stop at 87.6 % (synthetic), continue at the real 101.1 % (G1) |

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
  distorted close pair even when it isn't stiff (S15, not yet reviewed); S07 and R05 say iteration 2 adds
  `obvious` (stiff) angles. Here `obvious` includes those spanning angles.
- **R21 vs close pairs (1MNA).** CO1-ARO1-ARO2 and CO1-ARO1-ARO3 fix the same geometry, so R21 keeps the
  one further from 180° (ARO2), but ARO3's angle also spans a distorted close pair. Acceptance requires
  the preferred angle and accepts the other either way.
- **R21 on TPP prefers the broader angle.** PYR2-PYR3-THA1 (96.7 ± 29.5°) is preferred over
  PYR1-PYR3-THA1 (118.9 ± 11.8°) because it is further from 180°.
- **Later snapshots come from the reference term list**, not from a staged agent run, so they contain
  terms the policy would not have allowed (TPP: proper dihedrals on flat torsions). The D3 digest lists
  them as policy warnings, and removing one counts as addressing a problem.
- **D4 histories are synthetic** (iteration notes and earlier values), built on the real final snapshot.
- **Skip-bead angles and alternative coordinates are not in the fixtures yet** (S11, R29); D3 offers
  chain terms and 1-3 pairs only.
- **No few-shot examples yet.** They must come from molecules outside the test and hold-out sets (7b).
- **Multimodality comes from Shaker's current peak detector**, which is known to be unreliable (roadmap 4).
