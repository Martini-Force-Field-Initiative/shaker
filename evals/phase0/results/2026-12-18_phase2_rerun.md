# Phase 0 re-run after Phase 2 step 6, 2026-12-18/19

A fresh run of all 25 scenarios once the harness took its rules from `shaker/agent` (Phase 2 step 6). What changed
since the earlier runs:
- the scoring is the agent's policy, C3 and G1;
- D2 follows R20: of two angles on the same geometry, only the one R21 prefers goes in;
- D3 has no `set_type1`, `set_type10` only as a repair, and code sets the angle types;
- the D3 and D4 `later` snapshots are built by the agent and run again for 200 ns.

3 models (M12) × json mode × 25 scenarios × 10 repeats = 750 decision calls. Each D3 answer gets one policy re-ask.
`num_ctx` was 16384 for gpt-oss and 32768 for qwen4. Sampling and reasoning were model defaults. Then the raw D2
wording was fixed and the three raw D2 scenarios were run again (90 calls, below).

| model | server | raw data (`/local/pcardona/shaker_agent_work/evals_logs/phase0/`) |
|---|---|---|
| claude-opus-5-5 | headless Claude Code, subscription | `full_20261218_opus55/`, `d2raw_20261219_opus55/` |
| gpt-oss:120b | system Ollama 0.40.23 (`:11434`) | `full_20261218_gptoss/`, `d2raw_20261219_gptoss/` |
| qwen4:35b-a3b-bf16 | user Ollama 0.40.21 (`:11435`); system Ollama 0.40.23 for the D2 raw re-run | `full_20261218_qwen4/`, `d2raw_20261219_qwen4/` |

The model files are the ones pulled on 2026-12-04 (gpt-oss) and 2026-12-05 (qwen4), the same digests the registry
serves today. gpt-oss ran on Ollama 0.40.18 before this run.

## Totals (full run)

| model | valid | accepted 1st | accepted | D3 policy re-asks (accepted after) | median s | p90 s | D3 median s | output tokens (median) | D2 answers with objections |
|---|---|---|---|---|---|---|---|---|---|
| claude-opus-5-5 | 100% | 100% | **100% (250/250)** | 0 | 6.4 | 11.0 | 8.8 | 568 | 21/60 |
| gpt-oss:120b | 100% | 86% | 92% (230/250) | 15 (13) | 6.3 | 16.8 | 11.6 | 954 | 0/60 |
| qwen4:35b-a3b-bf16 | 100% | 97% | 98% (246/250) | 3 (3) | 14.2 | 117.3 | 61.4 | 1503 | 3/60 |

All answers were valid on the first try. No HTTP errors and no suspected truncation. Wall time: Opus 31 min,
gpt-oss 34 min, qwen4 2 h 48 min.

## Against the earlier runs

Accepted out of 10 per scenario, summed by group. "Earlier" is the latest earlier json run of each scenario
(`full_20261204`/`full_20261205_*` for D1 and D4, `r21_20261207_*` for D2, `d3r_`/`d3t_20261207_*` for D3,
`m13_20261207_*` for the D4 open objection). "Re-scored" is those same answers judged by today's harness. "Now" is
this run.

| group | Opus earlier / re-scored / now | gpt-oss earlier / re-scored / now | qwen4 earlier / re-scored / now |
|---|---|---|---|
| D1 | 30 / 30 / 30 | 30 / 30 / 29 | 30 / 30 / 30 |
| D2 tagged | 30 / 13 / **30** | 30 / 29 / 30 | 30 / 25 / 30 |
| D2 raw | 29 / 24 / 30 | 30 / 18 / 14 | 30 / 23 / 26 |
| D3 tagged | 30 / 18 / **30** | 30 / 19 / **30** | 30 / 13 / **30** |
| D3 raw | 30 / 21 / 30 | 27 / 22 / 27 | 30 / 24 / 30 |
| D3 objections | 40 / 23 / **40** | 39 / 19 / **39** | 40 / 21 / **40** |
| D4 | 60 / 60 / 60 | 60 / 60 / 60 | 60 / 60 / 60 |

- **Where the model sees code tags, the new prompts and snapshots work.** Under today's rules, the earlier answers
  lose a lot:
  - two angles on the same geometry (R20);
  - `set_type10` outside a repair;
  - corrections on angles whose type the old snapshots left for the next step to switch.

  With the new prompts and snapshots, D2 tagged and D3 tagged are 100 % for all three models and D3 objections are
  119/120.
- **D1 and D4 are unchanged** apart from one gpt-oss D1 answer (below).
- **D2 raw got worse for the local models**, because of a wording gap in the raw prompt (next section).

## D2 raw: the same-geometry wording

All 24 rejected D2 answers in the full run were raw ones that included both angles on the same geometry (R20):
- 1MNA: CO1-ARO1-ARO2 and CO1-ARO1-ARO3;
- TPP: PYR1-PYR3-THA1 and PYR2-PYR3-THA1.

`D2_raw.md` defined same geometry as two angles whose other outer beads are "bonded to each other". In both molecules
those beads are joined by a constraint (ARO2–ARO3, PYR1–PYR2), and the line just above contrasts bonds with
constraints. qwen4 said so outright: "no duplicate-geometry partner at vertex PYR3". The code (`same_dof`) asks only
that the two beads be neighbours.

Fix (2026-12-19): "joined by a bond or a constraint". The three raw D2 scenarios were run again with the same seeds.

| model | D2 raw before the fix | after the fix |
|---|---|---|
| claude-opus-5-5 | 30/30 | 30/30 |
| gpt-oss:120b | 14/30 (1MNA 4, GPC 10, TPP 0) | **24/30** (1MNA 7, GPC 10, TPP 7) |
| qwen4:35b-a3b-bf16 | 26/30 (TPP 6) | 29/30 (TPP 9) |

Fisher exact tests:
- gpt-oss, 14/30 vs 24/30: p ≈ 0.015.
- gpt-oss TPP, 0/10 vs 7/10: p ≈ 0.003.
- qwen4, 26/30 vs 29/30: p ≈ 0.35, not significant. qwen4 also moved to the system Ollama between the two runs.

The 7 answers still rejected never mention a same-geometry partner: the model doesn't run the pairwise check at all.
That is what the raw variant measures, the value of code-computed tags. In the tagged variant all three models get
10/10 on every D2 scenario.

## Other failures (full run, all gpt-oss)

- **D1-GPC s2:** left out the bonded pair P01, "estimated as a constraint, not a bond". This is the same
  bond-versus-constraint confusion, in D1.
- **D3-GPC-raw s7:** added an angle already in the topology, twice, the second time after the re-ask. Both times the
  target id didn't match the angle named in its own reason.
- **D3-TPP-raw s4:**
  - its first answer added five 1-3 bonds that R19 doesn't yet allow;
  - after the re-ask it used `shift_ref` on the proper D06 (R35).
- **D3-TPP-raw s9, D3-1MNA-objection-A03 s5:** the only action is adding the missing proper D02, a two-peak torsion.
  The step is allowed, but it fixes no failing unimodal term, so it is rejected as scored. This is a judgement call
  rather than a clear mistake; at 2 in 750 it is left as it is.

## D3 policy re-asks

| model | re-asked | accepted after | errors in the first answers |
|---|---|---|---|
| gpt-oss:120b | 15 | 13 | R18 17, invalid target 7, R19 6, R35 2 |
| qwen4:35b-a3b-bf16 | 3 | 3 | R18 2, invalid target 1 |

Most first-answer problems are angles inside the 1MNA ring constraint triangle (R18), as in earlier runs. The re-ask
fixes them.

## What this means

- With code tags and the agent's policy, all three models make the bounded decisions almost without fault:
  - Opus 250/250;
  - qwen4 246/250, all four misses in D2 raw;
  - gpt-oss 230/250, 16 of its misses in D2 raw before the fix.
- The raw variant still costs the local models a check they skip. This supports the planned design: code computes
  the tags and the model judges.
- Opus is the fastest and the only model that never needed a re-ask. qwen4 is the slowest (D3 median 61 s).
