# Shaker agent: plan review, required changes and roadmap

Companion to `shaker-agent-implementation-plan.md`. Written 2026-11-23 against
branch `claude-agentic` @ `a16f733` (the `agentic_automation` branch holds an
earlier `shaker/agent/` foundation, commit `efa4910`, which will not be used:
M7). Last updated 2026-12-04.

## 0. Maintainer decisions (2026-12-03/04)

| # | decision | consequence for this plan |
|---|---|---|
| M1 | **SASA:** ideally within 5 % of AA (✓), at most 10 % (⚠). 10 % is acceptable only when no further bonded change improves SASA while following the other rules. If the *mapped* model is already beyond 10 %, tell the user a better mapping is needed. | Mapping gate before bonded work (6b, G1); SASA ⚠ needs a checkable justification (6b, C2). SASA is judged vs AA, not vs the mapped model (supersedes the earlier proposal in 3 and 4b). Skill updated. |
| M2 | **Virtual sites / rigid units stay in a later phase.** Superseded by M21 (2026-12-08). | Phase 7 as before. v1 detects fused rigid units and stops with `needs_review`. Evaluation molecules must have no virtual sites. |
| M3 | **Tolerated quality: mean OC of the overlap matrix (all bead pairs) ≥ 0.50.** | New stop criterion C4 (floor, not target). Skill updated. |
| M4 | **The 3 references (1MNA, GPC, TPP) are tests and comparisons, not targets.** Don't bias rules to fit them. Mismatches with the references on the k > 25 000 rule, or on conventions the skill doesn't state, are fine. | Evaluation scores the skill's own acceptance criteria, not term-by-term similarity (7b). Over-fitting guard with a held-out molecule. |
| M5 | **When the skill rules and the references disagree, the skill wins.** | The angle cap (250), constraint threshold and type-10 rule stay as written. 4b findings about disagreements become documentation, not policy changes. Stated in `martini_rules.md`. |
| M6 | **Stage-gated design.** | Section 6 architecture is the plan. Free-agent mode stays a Phase 7 option. |
| M7 | **Start fresh; don't use the `agentic_automation` (`efa4910`) code.** | New `shaker/agent/` package on `claude-agentic`. The lessons listed in 3 ("Lessons from `efa4910`") become requirements, not code to port. |
| M8 | **Held-out molecules chosen by the plan author; the rule classification (5.2) is reviewed by the maintainer.** | Hold-out set fixed in 7b (SPER, CIT, GSH). Rule classification in `plans/rule-classification.md`, reviewed by the maintainer 2026-12-04; the policy engine (Phase 2) is built from it. |
| M9 | **No minimum-user-hardware target for now.** Any model that runs on this machine (1× H200, 141 GB) is in scope. | Section 9 drops the "typical user" rationale; candidates are judged only on Phase 0 results here. |
| M10 | **Final stability replicates: 3 during development/testing, 1 in production.** | Two run profiles (6b): `dev` (3 replicates) and `production` (1). The report states the profile and that a single run doesn't prove stability. |
| M11 | **The user may force bonded work on a mapping beyond 10 %.** | G1 is a stop with an override (`force_mapping=True`), recorded in the report and the outcome caveats. Skill already says so. |
| M12 | **Models kept for all further tests (2026-12-05): qwen4:35b-a3b-bf16, gpt-oss:120b, claude-opus-5-5.** Final choice after a full parameterisation. | Phases 3–5 run all three (json mode). Qwen4 runs on the user Ollama 0.40.21 server (`127.0.0.1:11435`) with `num_ctx` 32768 (2026-12-07: at 16384 its reasoning sometimes ran past the context and gave empty first answers; same accuracy and GPU memory, ~69 GiB); Opus through headless Claude Code on the subscription (`claude-code/claude-opus-5-5`, `--allow-cloud`). Phase 0 ranking is not the decision. |
| M13 | **The D2 iteration-2 set is binding; the model may object (2026-12-07).** The objections ended with M62 (2026-12-22). Objections `{id, code: redundant \| wrong_tag \| other, reason}` are journalled, get evidence from the next run, and must be resolved at D3 (`acted` / `dismissed` / `keep_open`). Acting goes through normal actions and the policy; an objection never overrides an invariant. Open objections never block stopping and are listed in the final report. | Section 6 (decision table, objection flow); Phase 0 D2 prompt and schema, D3 `objection` variant, D4 open-objection scenario (7a). Answers the 7a question on R18 vs binding D2. |
| M14 | **The pipeline does not start from an existing topology (2026-12-07).** Every run starts from the bonds-only iteration 1; reference itps are used only for comparison (M4). | No itp import in Phase 2. Every term enters through a policy-checked action, so the topology never holds a term that breaks an invariant (e.g. a proper on a `flat` torsion, R24). The Phase 0 D3-TPP snapshot takes its term list from the reference (`TPP_v2`), so its R24 flags on D06/D07 are a fixture artefact (`evals/phase0/README.md` To do). |
| M15 | **The S07 `obvious` threshold stays at sd ≤ 15° (2026-12-07).** An angle that is unimodal but broader stays out of the iteration-2 set even when the model objects (GPC A03). | No tag or threshold change. If such an angle fails after the iteration-2 run, D3 adds it at iteration 3 (S07, R05). Answers O2. |
| M16 | **S15 is confirmed (2026-12-07):** iteration 2 also adds the angle spanning a close non-neighbour pair that the bonds-only run distorts, even if the angle is not stiff. | `spans_distorted_close_pair` stays in the iteration-2 set (rule-classification S15). Answers O4. Its conflict with R21 on 1MNA (A03 spans the distorted pair, R21 keeps A02) is part of O3. Narrowed by M35: only if the angle is unimodal. |
| M17 | **R21 changed (2026-12-07):** when two angles fix the same geometry, take the one further from 180° only if either is near-linear; otherwise take the stiffer one (smaller AA sd). | SKILL.md step 3, rule-classification R21, Phase 0 `r21_preferred` and D2 prompts updated. Evidence: TPP iteration-2 test (`evals/phase0/results/2026-12-07_o3_r21_tpp_test.md`): the broad angle R21 used to pick (k 9.4) stayed ✗ and didn't fix its close pair; the stiffer one fixed itself and its pair. D2 re-run with the new prompts: 179/180 accepted, every TPP answer includes the new choice. Answers O3. |
| M18 | **Type 10 needs at least 1 % of the AA angle distribution at ≥ 140° (2026-12-07)**, not any population, so a few stray frames or a longer trajectory don't switch the type. | `bonded_estimator(res_bend_fraction=0.01)`; the itp note now gives the fraction. Same types and values on 1MNA/GPC/TPP (every flagged angle has ≥ 1.3 %). rule-classification R16/Q1/Q4, SKILL.md and the Phase 0 `reaches_140` tag updated. A CG-based check (switch when the CG angle approaches 180° with a dihedral through it) is a candidate for the Phase 2 policy, not the estimator. |
| M19 | **Two near-linear definitions stay (2026-12-08).** The bonded report's `near-linear` hint (mean > 150° or p99 > 170°) and the estimator's type-10 switch (at least 1 % of the AA angle at ≥ 140°, M18) are different tests, on purpose. | Unifying them regressed TPP either way, and a TPP regression is not acceptable: (a) estimator follows the hint → PYR2-PYR3-THA1, THA2-C1-P1 and C1-P1-P2 become type 1 again, the setup that crashed in 4 of 5 runs (section 4b); (b) hint follows the type-10 test → both angles of TPP's R21 pair are near-linear, and R21 (M17) picks the broad PYR2-PYR3-THA1 again. Both changes were tried and reverted; the estimator output is byte-identical to before. **Known incongruity:** 11 AA angles of the test molecules pass the type-10 test without the hint (1MNA CO1-ARO1-ARO2; GPC NC3-C1-P1, C1-P1-ALC1, P1-ALC1-ALC2; TPP PYR1-PYR3-THA1, PYR2-PYR3-THA1, THA2-C1-P1, C1-P1-P2; BasicParam R1-P1-R4, R2-P1-R4, R4-R5-P2), so in a dihedral they get type 10 while the report doesn't call them near-linear; never the other way. Documented in the `describe_distribution` and `bonded_estimator` docstrings, SKILL.md step 5, shaker_reference.md and rule-classification R16/Q1; `test_broader_than_the_report_near_linear_hint` pins it. |
| M20 | **One iteration history, all iterations kept (2026-12-08).** The scores of every iteration live only in its `iter_*` folder: `metrics.json` (written by `record_iteration`) and `run.json` (stability, written by `runSim`), both read by `iteration_history`, for the skill-mode agent, notebook users and the phase-2 harness alike. The agent never prunes: `runSim` keeps its default `keep_last=-1` and no `iter_*` folder is deleted. | Pruning deletes `metrics.json` with its folder, and C2's justification test (M1), the plateau (C5), fix effectiveness (R17) and the final report all read past iterations. A separate harness store could disagree with the notebook's table. `state.json` keeps decisions, objections and the journal pointer, not metrics. Cost: disk, one trajectory per iteration (at most 10 + replicates). |
| M22 | **Naphthalene (NAPH) and 2,2′-bithiophene (2T) are the reference cases for the paper's two constructions, the hinge and divide and conquer (2026-12-08, user request).** The agent must choose these strategies for them and for similar molecules. | Rules, SKILL.md, `vsite_frames`, the generators and `bead_neighbours` follow the paper's constructions (`rule-changes.md` RC1, RC2). NAPH and 2T join the virtual-site test set as comparison points (M4). Status: 7a4. Open: O9, O10, O11, O12. |
| M21 | **Rigid units are built, not deferred (2026-12-08, user request; supersedes M2).** The agent workflow builds a fused rigid unit in iteration 1 as a frame plus virtual sites, with the S12 support functions. | SKILL.md (step 3, the iteration-1 exception, the angle survey, the comparison), `martini_rules.md` ("Rigid and fused systems": GROMACS can't constrain a site; the unit's own geometry gets only frame terms), `shaker_reference.md`, the agent notebook. G2 builds instead of stopping (6b). Rule classes X01–X06, R03 (`rule-classification.md`). Evaluation sets gain virtual-site molecules: LTRP as test molecule (7b); the hold-out molecule is FMN (M28). Answered: O5 → M27, O6 → M28, O7 → M29, O8 → M30. |
| M23 | **Hinges follow the paper's workflow (2026-12-15, user decision).** Every rigid unit is built as the paper builds it: a hinge whose two triangles share a diagonal, with the four sides and that diagonal constrained, even when a side-sharing hinge would leave a softer pair free. | `vsite_frames` order stays as RC1 (buildable, hinge, diagonal, then error and frame-pair sds). LTRP's regression under RC1 (SC1-SC5 constrained, ✗; overlap 0.71 vs 0.73) is accepted; the paper's own LTRP makes the same choice. The alternative (frame-pair sds first, the diagonal only breaking ties) is not taken. |
| M24 | **Divide and conquer is described strictly as the paper's Construction 2; the agent decides about impropers (2026-12-15, user decision).** Iteration 1 has the terms of the paper's 2T: dummies, dummy–dummy bond, linking angles, torsion dihedral, exclusions. | The impropers p–x–a–Dⱼ (from Construction 3) are no longer built by default. After iteration 1 the agent decides from the AA/CG comparison whether to add them, from iteration 2, and reports why (`rule-changes.md` RC4). In Phase 2 this is a model decision, not an invariant. |
| M25 | **"No dihedral without its angles" has no exception (2026-12-16, user decision; changes part of M24).** In divide and conquer the torsion dihedral goes in with its own two angles, in iteration 1. This is our addition to the paper's Construction 2. | The exception is removed from the rules, so the check is the same invariant for every dihedral (R22). No extra link term is named as a candidate: after iteration 1 the agent compares the link and follows the general rules (`rule-changes.md` RC5). The iteration order is unchanged. |
| M26 | **A torsion is judged by its peaks, not by its overall spread (2026-12-16, user decision; answers O1).** It has clear minima if it has one or more clear peaks, each with a circular sd below ~40–60°; it is `flat` if it has no clear peak or the widest is above 60°. | Dihedral rule in `martini_rules.md`; R24, S05 and S08 (stiff enough for a term: widest peak ≤ 40°); the Phase 0 harness tags (`rule-changes.md` RC6). Two-peak torsions may now get a proper dihedral; everything else about adding one is unchanged (the CG run misses it, its angles are in, stages). |
| M27 | **Borderline rigid units count, and the reconstruction error has no limit (2026-12-16, user decision; answers O5).** (a) A unit whose largest pair sd is 0.10–0.15 Å is built like a rigid one, with a report note. (b) A frame is never refused for its reconstruction error; the worst site's error (p95 / max) goes in the report. | `martini_rules.md` ("Rigid and fused systems"), SKILL.md (iteration 1, final report), X01, X02 (`rule-changes.md` RC7). G2 stops only if no frame is buildable. A limit can be added later if a model fails because of it. |
| M28 | **FMN is the virtual-site hold-out molecule (2026-12-16, user decision; answers O6).** 13 beads: a large rigid core of 8 beads (isoalloxazine) and a flexible charged tail of 5 (ribityl phosphate). Chosen from chemistry and bead/term counts only. | Same rules as the other hold-outs (7b). Its relatives RBF, DRBF, DFMN, FAD and DFAD share the core, so they stay out of development too. Its reference isn't from the paper's small-molecule set, so it may not use the paper's constructions; it is context only (M4). |
| M29 | **A bond to a virtual site keeps its cap at k = 25 000 (2026-12-16, user decision; answers O7).** GROMACS can't constrain a site, so such a bond stays a bond with k capped at the constraint threshold, with a comment. | No change: the estimator already does this. In 2T the cap (from 37 422) widens the dummy–dummy bond from about 0.08 to 0.10 Å. |
| M30 | **`mean-off` ignores shifts smaller than the bins resolve (2026-12-16, user decision; answers O8).** The reference sd in the test is at least bin width / √12 (0.06 Å, 0.6° by default). | `compare_bonded` and the overlap matrix summary share the test (`rule-changes.md` RC8). Ten existing runs: three flags disappear (LTRP SC3-SC5; 2T R2-U4, R7-U8), all on ✓ terms. |
| M31 | **A torsion that is flat in AA is never `mean-off` (2026-12-16, user decision).** The mean of a flat distribution has no meaning, and R24 allows no dihedral to shift it, so the flag could block stopping (C3) with no possible fix. | `compare_bonded` skips the test for dihedrals with the `flat` flag; they are judged by OC only (`rule-changes.md` RC9). Ten existing runs: five flags disappear, all on GPC D01, D02 and TPP D07. |
| M32 | **Terms inside a built rigid unit don't count in C3 (2026-12-17, user decision).** The frame fixes the unit's own geometry, so a pair inside it that fails can't be corrected by any allowed change (LTRP SC1-SC5, ✗ since M23). A hinge's improper still counts, because its reference and k can be refined. The frame's constraints, the sites, their masses and the unit's exclusions don't change after iteration 1. | SKILL.md step 6, `martini_rules.md` ("Rigid and fused systems", "Validation targets"), the notebook, C3 and the outcome labels (6b), X05 and X10 (`rule-changes.md` RC10). Failing terms inside the unit are report caveats, so the best label is then `accepted_with_caveats`. |
| M33 | **Fixed margins instead of standard errors, and the SASA justification looks at the last two changes (2026-12-17, user decision).** A change improved SASA only if it brought it more than 0.5 points (of % AA) closer to AA. A pass within 0.01 of the mean-overlap floor, or within 0.02 of a term's OC limit, gets a caveat; it stays a pass, and a fail stays a fail. | C2, C3, C4 and the outcome labels (6b), P11. The standard error says whether a change is real, not whether it matters: for SASA in our 200 ns CG runs it is mostly below 0.05 points (0.01–0.02 in 1MNA, at most 0.33, TPP bonds only), so almost any gain counted as an improvement. Adding terms moved SASA by 0.65–2 points in 1MNA, GPC, TPP and 2T. Also, "none improved" over all changes let one early gain rule out a ⚠ for good. |
| M34 | **Code sets the angle type, 1 or 10 (2026-12-17, user decision).** An angle becomes type 10 when a dihedral is added through it and at least 1 % of its AA distribution is at ≥ 140° (R16, M18), and type 1 again when the last dihedral through it is removed (R40). | Either switch re-estimates the angle from the AA data; an earlier shift or scaling of it is lost and the journal says so. The D3 action `set_type1` goes; `set_type10` stays as a repair after a crash or LINCS warnings (SKILL.md step 5). R16, R40. The notebook skill doesn't change: there the agent still edits the type by hand. |
| M35 | **No multimodal angle or distance before iteration 3, without exceptions (2026-12-17, user decision).** This includes the angles of a divide-and-conquer link, but not its torsion: a proper dihedral can fit several sharp peaks, so it still goes in in iteration 1 (R24, X08). An angle that spans a distorted close pair joins the iteration-2 set only if it is unimodal (narrows M16). | SKILL.md steps 3 and 4, `martini_rules.md` ("Multimodal distributions" and the close-pair rule), S15, `Candidates.iteration2`, the Phase 0 D2 set and prompts (`rule-changes.md` RC11, RC13). S15 and R32 contradicted each other for such angles since Shaker's current peak detector (2026-12-08) finds two peaks in them. R21 and the fit (one harmonic on mean and sd) don't change. |
| M36 | **No step may split the molecule (2026-12-17, user decision).** After every step all beads are connected through bonds, constraints and virtual sites. | R41, `martini_rules.md` ("Bonds and constraints"), `policy.py` (`rule-changes.md` RC12). Until then nothing stopped an iteration 1 with a bond missing, or removing a bond that holds a part of the molecule. |
| M37 | **C3 judges every candidate, not only the terms in the itp (2026-12-18, user decision).** Every coordinate measured in AA and CG counts: neighbour, close and other pairs, chain, skip-bead and link angles, and dihedrals, with the exemptions of M32 and multimodal terms. An alternative measured for S11 counts once the topology has a term on it (M47). | C3 (6b), `criteria.py`, R39. Only the terms in the itp would let every bonds-only run pass C3: no bond failed in 1MNA, TPP, 2T or LTRP at iteration 1, while 12–23 other coordinates were off. Counting skip-bead angles and pairs that are neither neighbours nor close only as caveats changed no verdict on our runs (phase 2 step 5 review), so the simplest reading stays. |
| M38 | **C5 also holds when no change is left to make (2026-12-19, user decision).** When the decider proposes no change after a run, the plateau counts as reached. Running the same itp again would only repeat the result. | Rule S10, 6b (C5), SKILL.md step 6, `criteria.py` (`changes_left`), `phase3-plan.md` F (`rule-changes.md` RC14). C1–C4 must hold as before, and the plateau still never overrides a failing unimodal term (S12). It replaces the Phase 3 draft's extra run of the same itp. |
| M39 | **A run stops as soon as no allowed change is left while a criterion fails (2026-12-19, user decision).** When a criterion still fails after a run and the rules allow no change that could fix it, the run ends `not_acceptable` at once, rather than running the same itp on to iteration 10. For a failing term this is checked in code: the policy allows no action on it or on its alternatives, and each alternative was measured and rejected with a reason (rule S11). The report names what fails, what was tried and why each alternative was rejected. | Rule S10, 6b (outcome labels), SKILL.md step 6, `criteria.py` (`outcome` with `changes_left=False`), `phase3-plan.md` F (`rule-changes.md` RC14). It is the label iteration 10 would give, since a plateau never overrides a failing criterion (S12); without it, up to 8 runs could differ only by noise, and noise could lift a term over its limit. |
| M40 | **Angles inside a triangle of three constraints don't count in C3 (2026-12-19, user decision).** The three constraints fix the triangle's angles, and no allowed change can correct them: R18 forbids an angle there, a constraint has no k, and shifting a constraint whose pair isn't off is refused. The same reasoning as M32, for a triangle that isn't a built rigid unit. The triangle's pairs still count, since a pair whose mean is off can be shifted. A triangle with a bond in it still counts, since the bond's k can be refined. | R18, C3 and the outcome labels (6b), SKILL.md step 6, `martini_rules.md` ("Validation targets"), the notebook, `criteria.py` (`rule-changes.md` RC15). Failing ones are report caveats, so the best label is then `accepted_with_caveats`. Without it 1MNA could never pass C3 (its ring angles ARO1-ARO2-ARO3 are ✗ and `mean-off` in every run). |
| M41 | **SASA within 10 % counts as justified when no allowed change is left (2026-12-19, user decision).** Once C1, C3 and C4 have held and the rules allow no further change (the check of M39), C2 is `pass_justified`, even with fewer than two changes since they first held or with a last change that still brought SASA closer. M1 accepts within 10 % "only when no further bonded change improves SASA while following the other rules"; with no allowed change left, none can. | C2 (6b), rule S10, SKILL.md step 6, `criteria.py` (`changes_left`), `phase3-plan.md` F (`rule-changes.md` RC16). A caveat, so the label is at best `accepted_with_caveats`; beyond 10 % still never passes. The RulesDecider's D3 also acts on stiff ⚠ terms (rule S08), so every refinement the rules allow is tried first. Without it, a molecule with fewer than two allowed changes after C3 holds could never justify ⚠ (1MNA's later run has none: its only stiff ⚠ angle is at the cap). |
| M42 | **Oscillation is a policy rule, not a label (2026-12-19, user decision).** A term's reference or k may change direction once: the `shift_ref` or `scale_k` that would take it back a second time is refused. A term that an earlier step removed isn't added again (replacing it within one step stays allowed). Moves count from the term's last values from AA, and are computed from the runs' stored topologies. | P6, rule S16 (SKILL.md step 5), 6b (`needs_review` no longer covers oscillation), `policy.py` (finding S16), `phase3-plan.md` H (`rule-changes.md` RC19). The label follows from M39: a failing term with no move left ends the run `not_acceptable`, and the report says it oscillated; a passing term is left as it is. The likeliest cause is run noise near the target (σ_CG/σ_AA ≈ 1) on the S08 ⚠ terms D3 refines, which shouldn't end a run that could be accepted. |
| M43 | **S11's alternatives are tried, and code writes why each was rejected (2026-12-19, user decision).** When a failing term has nothing allowed left, each of its alternatives (up to 3, skip-bead first) gets the first allowed action in the skill's fix order (R38), as the failing term would; one not yet measured is measured first, in AA and in every finished run. An alternative is rejected when it has none, and code writes the reason: the policy's finding against its action, or that the run reproduces it while the term still fails. "No allowed change left" (M39) is judged by the same order, not by everything the policy would accept: a `scale_k` on a term the run reproduces, or on a term whose mean is off, is accepted but isn't a fix the order calls for. | S11, M39, `phase3-plan.md` F and RulesDecider, `deciders.py` (`rule-changes.md` RC17). | Without it the RulesDecider never tried an alternative that neither fails nor is a stiff ⚠ term (1MNA's D04, the ring's out-of-plane dihedral, for A03), nobody wrote the reasons S11 asks for, and the check of M39 could never pass, so a run would end `failed` (the RulesDecider re-asked and answering the same) instead of `not_acceptable`. A language model can still propose any other change the policy accepts while one is left. |
| M44 | **A borderline torsion can get its proper at iteration 3 when nothing else is left (2026-12-19, user decision).** R24 allows a proper on a borderline torsion (widest peak sd 40–60°) from iteration 4, with a reason. At iteration 3 it is allowed too when no other change is left; otherwise M39 would end the run `not_acceptable` one iteration before the change becomes allowed. | R24, M39, SKILL.md step 3, `martini_rules.md` (divide and conquer), `phase3-plan.md` F (`rule-changes.md` RC18). | One case of M45, done with it in Phase 3 step 4 (`Policy(stage=4)` at iteration 3). 1MNA's D01 and TPP's D04 are borderline. |
| M45 | **When nothing is left at an iteration's stage, the next stage's changes are allowed at once (2026-12-19, user decision).** At iteration 2 with an empty iteration-2 set, the changes iteration 3 allows (any angle, dihedrals, skip-bead and multimodal terms, exclusions); at iteration 3 with nothing else left, the borderline torsions of iteration 4 (M44 is this case); at iteration 2 with nothing left at iteration 3's stage either, iteration 4's. A repair after an unstable run follows iteration 3's rules, so iteration 2's binding set doesn't refuse it. No unchanged itp is run again (M38). | R05, R24, R28, R32, R02, S06, S07, M38, M39, M44, `policy.py` (`Policy(stage=…)`, `apply_step(stage=…)`), `orchestrator.py`, `phase3-plan.md` F. SKILL.md step 3, rule-classification R05 (`rule-changes.md` RC20). The stage, not the iteration, decides which terms can enter; S10 still counts iterations. | Without it an iteration whose own stage has nothing to add would end the run `not_acceptable` under M39, one iteration before the next stage's changes are allowed: an empty iteration-2 set happens when iteration 1 already reproduces every stiff angle. |
| M46 | **A refinement that had no effect isn't repeated (2026-12-19, user decision).** A `shift_ref` or `scale_k` is refused on a term whose last two refinements each moved its OC by less than 0.02 (to 3 decimals): something else holds the term, and another refinement won't move it. Refinements count from the term's last values from AA, as in M42; a run that doesn't change the term's reference or k isn't one, and one whose run has no OC for the term keeps the rule from applying until two newer ones exist. A general rule, next to the one against oscillation, whatever holds the term. | S16, M39, M42, `policy.py` (finding S16), `phase3-plan.md` H and step 5. SKILL.md step 5, rule-classification S16 (`rule-changes.md` RC21). | In the 1MNA smoke run (Phase 3 step 5), iterations 7–10 repeated one step on A11–A13 (A13's reference 29.4° → 23.1°, the k of A11 and A12 250 → 17) with their OC at about 0.45 throughout: the 1-3 bond CO1-ARO2, the constraints and the improper fix CO1's position on the ring. S16 only stopped a change of direction, so a change always looked available and the run went to the limit; with this rule it ends after run 9 with nothing left (M39). Extending R18 to triangles closed by a 1-3 bond would cover only this cause. |
| M47 | **An alternative measured for S11 counts in C3 only once the topology has a term on it (2026-12-19, user decision).** Until then, a run that doesn't reproduce it gets a caveat, so the label is at best `accepted_with_caveats` and the report names it. D3 still acts on it: as the stand-in for its stuck term (S11), and as an S08 term. The orchestrator tags the alternatives it measures (`alternative`, kept in `state.json`); the out-of-plane dihedrals measured at iteration 1 for a construction (X09) aren't tagged. | M37, S11, M43, C3 and the outcome labels (6b), `criteria.py`, `orchestrator.py`, `tags.py`. SKILL.md step 6, rule-classification S11 (`rule-changes.md` RC22). | Whether an alternative is measured depends on the path: only when a term gets stuck. Counted like any candidate, it could make the same model pass C3 in one run and fail it in another, and cascade (a new failing term stuck in turn brings its own alternatives). In Phase 4 the language model and the RulesDecider would be judged on different sets of terms. 1MNA's D05 (AMD1-ARO1-ARO3-ARO2) failed C3 in every run once measured; the label didn't change, as three other terms fail. |
| M48 | **After an unstable run that nothing repairs, go back to the last stable itp (2026-12-20, user decision).** The repair comes first (`set_type10`, G). When none applies, or the unstable run was itself a repair, the orchestrator goes back to the last stable run and D3 plans from it. The unstable itp isn't built again: no step may give the model all the changes of a run gone back past again, counted from the run gone back to (a term added or removed, a reference or k moved the same way, not even by a smaller step, a term made type 10). A single change isn't made again; several can come back one at a time, so the runs find the one that crashed. `summary.json` names the last stable itp (`last_stable_itp`), and a run that ends on an unstable itp says to use it. Each run gone back past is marked `undone` in `state.json`. | F, G, M39, S16, R16, `orchestrator.py`, `policy.py`. SKILL.md step 5, rule-classification R16 or S16 (`rule-changes.md` RC23). Phase 3 step 7. | 1MNA with the ARO2 and ARO3 types swapped: a `scale_k` step on two S08 ring angles crashed at iteration 9. Type 10 didn't apply, so the run ended `not_acceptable` with the crashed itp as its result, and the stable iteration-8 itp named nowhere. Any step can make a run unstable, and type 10 repairs only an angle a dihedral runs through. |
| M49 | **Dihedrals in C3: a multimodal one counts, by OC only; one with a near-linear angle of its own doesn't (2026-12-20, user decision).** A multimodal dihedral is no longer exempt (R33 keeps its exemption for angles and distances); it is ✓/⚠ at OC ≥ 0.65 and never `mean-off`, which `compare_bonded` stops flagging, as for flat torsions (M31). A dihedral, whatever its shape, with one of its own angles `near-linear` in AA (S05: mean > 150° or p99 > 170°) is exempt (a caveat if ✗) and isn't an S08 target. The other exemptions stay. Checked by rerunning 1MNA and TPP after M48. | C3 (6b), M37, R33, S08, S05, R24, R25, M31, `criteria.py`, `deciders.py`, `compare_bonded` (`plot.py`). SKILL.md step 6, `martini_rules.md` "Multimodal distributions", rule-classification R33, S08 and S05 (`rule-changes.md` RC24). Phase 3 step 8. | The exemption came from the skill: one harmonic term can't fit several peaks (R33, for terms with a mean/sd term). M35 settled that a proper can, but C3 kept exempting every multimodal candidate, and since M37 even those with no term. 1MNA's torsion AMD1-CO1-ARO1-ARO2 ended the exit at OC 0.35 and `mean-off`, never acted on; its proper (test C) was stable twice and brought it to 0.93. NAPH showed the two limits: two-peaked dihedrals whose circular mean is noise (two of four flagged `mean-off` at OC 0.87–0.90), and dihedrals through a 176° angle that aren't torsions at all. A dihedral through a near-straight angle can't get a proper (R25), and the same motion has another quadruplet. |
| M50 | **When the rules see nothing left while a criterion fails, the language model is asked before the run ends (2026-12-20, user decision).** Whether a change is left is still judged by the RulesDecider's code (M43). When it finds none and a criterion fails, an `LLMDecider` gets D3 once more, with every stage open, and the digest says the run ends unless it proposes a change. A step the policy accepts runs as the next iteration and is judged as usual; `no_change` ends the run with M39's label, without another run. S10 and S16 bound it. With nothing failing (M38) the model isn't asked, and the RulesDecider is never asked, so its runs don't change. | M39, M43, M38, M45, S10, S16, `orchestrator.py` (`_plan`). `phase4-plan.md` decision M. | M43 let a model propose other allowed changes only while the rules still had one, so a model's own moves never came once the rules ran out. When TPP's exit run stopped under M39 after run 9, with 11 terms failing, the policy still accepted a 1-3 bond on the exempt close pairs PYR3–THA2 and PYR2–THA1, the proper D04, `remove_term` on most terms and several `scale_k`. Without this, Phase 4 can't measure what a model adds beyond the rules' targets. |
| M51 | **The summary names the itp to use: the last stable one, unless an earlier stable one is clearly better (2026-12-20, user decision).** Stable: no crash or LINCS warnings in its own run or its reruns, and not gone back past (M48). Clearly better, by the margins the criteria use (M33, C5): its SASA in the same band (within 5 %, within 10 %, beyond) or a better one, C4 not lost, and either more of the last stable run's failing terms at OC ≥ 0.67 than terms that fail only in it, or the same failing terms with a better SASA band or a mean overlap at least 0.01 higher. Of several, the fewest failing terms, then the highest mean overlap, then the later one. An accepted model's itp is its last. The label doesn't change. | `summary.json` (`itp_to_use` replaces `last_stable_itp`), the message, `criteria.py` (`itp_to_use`), `orchestrator.py`, M48, K part 1, `phase3-plan.md` "Which itp", `phase4-plan.md` U. SKILL.md step 6 (`rule-changes.md` RC25). | Neither the last itp nor the last stable one is checked against the earlier ones, so a late step that made the model worse, by the rules or by a model going on after them (M50), left the user pointed at the worse itp. The margins keep noise from choosing: TPP's exit had iteration 7 at mean overlap 0.679 against iteration 9's 0.676, with the same terms failing. |
| M52 | **Decision G and "an action on a failing term" don't bind a language model (2026-12-20, user decision).** One kind of fix per step (repairs alone after an unstable run, then additions, then refinements) stays the RulesDecider's way of applying R06, which is judgement. The D3 prompt gives it as the default, with its reason. The journal marks a model's step that mixes kinds, or that has no action on a failing term, and the score counts both (P13). No new policy code: the step-level rules (R10, R11, R20, R22, R41), S16 and going back (M48) still apply. | G (`phase3-plan.md`), R06, P13, `phase4-plan.md` N. | Enforcing them would refuse sensible combined moves (a 1-3 bond with the removal of the angle it replaces, a repair with another quadruplet for the dihedral) and narrow what Phase 4 can measure. |
| M53 | **What a language model sees: Phase 0's tagged digests, in the package, brought up to date, with a short history (2026-12-20, user decision).** The digest builders move from `evals/phase0/scenarios.py` to `shaker/agent/digests.py` and take a `Question`; the prompts move to `shaker/agent/prompts/`; the Phase 0 harness uses them, so there is one copy. Tagged only (the raw variant was Phase 0's control). Updated for G as the default, `add_bond` (R41) and no limit of 6 actions, S11 alternatives with code's reasons, the stage (M44, M45), S16's refusals, the undone runs and refused changes after going back (M48), multimodal dihedrals by OC only and the near-linear exemption (M49), and M50's last question. History: one line per iteration (step, C1–C5, mean overlap, failing terms) and each failing term's OC per run. About 2–6k tokens a digest, inside `num_ctx`; the truncation check stays (P3). | Roadmap 6, P1, P3, `phase4-plan.md` O, `evals/phase0/`. | Tags were worth 20–40 points of accuracy in Phase 0, more than the choice of model. Phase 0's digests come from frozen fixtures with one CG run; a live D3 at iteration 9 has eight runs behind it, and without them a model would repeat what S16 refuses. Two copies of the digests would drift apart, as two copies of the rules did before Phase 2 step 6. |
| M54 | **A language model gets Phase 0's re-asks, then the run ends `failed` (2026-12-20, user decision).** Amended by M60 (a refused step's valid part) and M61 (outages), 2026-12-22. Up to 2 re-asks for an answer that breaks the schema or the coverage checks and 1 for a step the policy refuses, each with the reasons; still refused, the run ends `failed`. No fallback to the RulesDecider: every decision in a run is the model's own. The RulesDecider keeps one re-ask, as a refusal is a bug in its code. Endpoint errors get bounded retries, then `failed`; a subscription usage limit pauses the run, which is resumed later. | Roadmap 6b (`failed`), P1, P4, `orchestrator.py` (`_ask`), `phase4-plan.md` P and T. | In Phase 0's run of 2026-12-18 every answer was valid on the first try, and every policy-refused answer on a tagged digest passed after one re-ask (gpt-oss 15 of 100 D3 answers refused, qwen4 3, Opus none). A fallback would keep a run going, but the run would no longer be the model's alone. |
| M55 | **Phase 4 runs all three models with Phase 0's settings, one local model at a time (2026-12-20, user decision).** qwen4:35b-a3b-bf16 and gpt-oss:120b on the system Ollama, claude-opus-5-5 through headless Claude Code on the subscription for our Phase 4 runs (cloud consent, M56). json-schema mode, the models' defaults for sampling and reasoning, `num_ctx` 16384 for gpt-oss and 32768 for qwen4 (raised only if the digests need it; raised 2026-12-21 after Phase 4 step 3 measured the exit states' digests: 32768 for gpt-oss, user decision, and 49152 for qwen4, by Q's rule), the seed recorded per decision. Simulations on CPU cores (I), models on the GPU; the two local models (about 65 and 74 GB) don't run at the same time, Opus alongside either. Higher reasoning effort for gpt-oss at D3 (P7) is a variant after the exit. | M12, P7, P10, decision I (`phase3-plan.md`), `phase4-plan.md` Q and T. The roadmap's Phase 4 exit named gpt-oss only. | M12 kept all three for every later phase and left the default to a full parameterization. Phase 0's settings keep its accuracy figures valid for the exit. Both local models together would leave the H200 almost no margin, and Ollama would reload them in turn. |
| M56 | **The package reaches models through LiteLLM only, and cloud use needs consent (2026-12-20, user decision).** The client parses every reply's JSON itself, validates it against the decision's schema and re-asks with the expected fields, whatever the backend; a provider's JSON-schema mode only makes a valid first answer likelier. A cloud provider, a `:cloud` Ollama tag or a non-loopback `api_base` needs `allow_cloud`. Users reach Opus through the Anthropic API with their own key. Our Phase 4 runs reach it through headless Claude Code on the subscription (M12): that client moves to `evals/phase4/` and is handed to the `LLMDecider`; the package doesn't ship it. After Phase 4 our runs move to the API too, and the Claude Code client is retired. A cloud model receives only the prompts and digests (names, types, statistics, tags, history), never trajectories, structures, files or paths. The consent and each call's endpoint are recorded. | M12, roadmap 3 ("Lessons from `efa4910`"), `phase4-plan.md` R. The CLI flag is Phase 6's. | Users won't run Claude Code: they give the agent a local model or a cloud API key. Phase 4's Opus runs stay on the subscription; moving them to the API after Phase 4 makes later tests take the path users take. |
| M57 | **No call, token or cost limit in Phase 4; a timeout per call, set per model (2026-12-20, user decision).** Calls are bounded by construction (10 iterations, two decisions each until M62 and one since, at most 4 attempts a decision, M54): about 80 at worst, about 20 in a normal run. Timeouts: 120 s for gpt-oss and Opus, 420 s for qwen4, with bounded retries, then `failed`; the smoke run checks them on live digests and a timeout goes up if latencies come close. Calls, tokens and model time are recorded per call and reported beside the simulation time. | Roadmap 3 (budgets; cost dropped), M54, M56, `phase4-plan.md` S. A limit for users who pay per token can come in Phase 6. | Slowest single calls in Phase 0: gpt-oss 22 s, Opus 18 s, qwen4 279 s (888 calls). A timeout only catches a hung endpoint; one that cuts off a slow valid answer wastes it and can end the run `failed`. Our Phase 4 Opus runs use the subscription, so no run costs tokens. |
| M58 | **Phase 4's exit (2026-12-20, user decision).** Baseline: the RulesDecider's labels on the current code (the Phase 3 exit, with step 8's 1MNA and TPP); run again first if Phase 4 changes code it uses. Labels compare as `accepted` > `accepted_with_caveats` > `not_acceptable` > `needs_*`/`failed`, a tie being no worse. Passed when at least one model, on all six molecules, has no label below the baseline, no run `failed`, and every number from code (P5); all three are reported and the default is chosen from them. One run per model and molecule; where a label differs from the baseline, that model and the RulesDecider run once more. The score adds model calls, tokens, model time, re-asks, mixed-kind steps and steps without an action on a failing term (M52), iterations after the rules ran out (M50) and the itp to use (M51). One model's six molecules at a time on 12 cores each, about 10 h for the three. | Roadmap 7 (the Phase 4 row: gpt-oss only, outcome ≥ RulesDecider per 7b), 7b, P5, P11, M12, `phase4-plan.md` T. | M12 left the default model to a full parameterization, so the exit compares all three. Single runs are noisy, so a differing label is checked once more. Running Opus alongside a local model would save about 3 h but needs 8 cores a molecule and 12 or more simulations at once, a load never measured. |
| M59 | **The hold-out guard in Phase 4: candidates, then one check (2026-12-20, user decision).** A rule change a Phase 4 comparison suggests is a candidate: logged in `rule-changes.md` and run from `evals/phase4/`, not applied in `shaker/`. At the end of Phase 4 the four hold-outs (SPER, CIT, GSH, FMN) run once with the model the exit proposes as the default, dev profile, under the current rules and under the current rules plus the candidates (8 runs). Candidates are dropped if they hurt (a lower label, or a `failed` run, on any hold-out; a differing label is run once more), and kept otherwise. The first arm is also the hold-out check of RC2–RC25, an absolute one that can't name the change at fault; with no candidate, the check is that arm alone. The user starts the check and sees its results first. | 7b (guard 3), M8, M28, P11, M58, `phase4-plan.md` V. | Comparisons 1–3 decide rule changes on one molecule each, the case guard 3 is for, and RC2–RC25 never ran the hold-outs. Checking after each change would look at the hold-outs several times and slowly tune to them; one batched check uses them once. |
| M60 | **Of a step the policy refuses twice, the part that passes is applied (2026-12-22, user decision; amends M54).** The kept actions are the model's own, tried in its order with the removals first; none comes from the rules. Two safeguards: a term the step both removes and changes keeps neither action; and if any other action is left out, no removal is kept, so a term isn't taken out without its replacement. The run ends `failed` only when nothing passes. A `step_split` event, the step in `state.json` and the summary's history name what was left out, so such steps are scored apart. | M54, `deciders.py` (`valid_part`), `orchestrator.py` (`_ask`), `phase4-plan.md` P. | All 7 `failed` runs of the three exit rounds (gpt-oss) ended on a second refusal, and 6 of the 7 steps had a part that passes. When a model corrected a refused step itself, it kept exactly that part in 12 of 15 cases; all 12 runs were stable, 7 with fewer failing terms, 4 with as many, 1 with one more. A split step can still be worse than the whole one meant: every itp is judged as usual, and the itp to use is chosen by M51. |
| M61 | **An outage stops the run without a label, and it can be resumed (2026-12-22, user decision; amends M54 and decision E).** When the model's endpoint gives no reply after its retries, or a simulation fails for a technical reason twice, `Orchestrator.run` raises `Stopped`; no summary is written, and a later `run` on the reopened folder goes on from the last completed step. `failed` is left for a decider without a usable answer (invalid after its re-asks, the prompt cut off, or a refused step with nothing that passes). | M54, roadmap 6b (`failed`), `orchestrator.py`, `phase4-plan.md` P. | Three refused connections, 6 s of waiting in all, ended a run of hours as `failed`, which a reopened folder keeps. Neither the molecule nor the model was at fault. |
| M62 | **A model is asked at D3 only (2026-12-22, user decision; ends M13's objections).** The RulesDecider answers D1 and D2 in every run, as the rules settle both. D4 is no longer asked: `outcome` decides, and the `judged` event has its reasons. With them go the objections, the D1, D2 and D4 prompts and digests, and Phase 0's scenarios for D4 and objections; its D1 and D2 scenarios now test the RulesDecider only. | M13, M53, `phase4-plan.md` ("What the model decides"), `deciders.py`, `digests.py`, `orchestrator.py`, `evals/phase0/`. | In 54 model runs, 80 of 81 first answers at D1 and D2 were the rules' own and the other was refused. D4 took 264 of 553 calls, and code ignores its answer. The three points took 63 % of the calls and about a third of the tokens, but only about 50 s a run. Five objections were raised, all on one TPP angle: 3 dismissed, 2 answered by a lower k, and the angle was never removed. |
| M63 | **The policy enforces M48's "one at a time" (2026-12-22, user decision).** A step may bring back one change of the runs gone back past, with any changes that weren't in them. A term that comes back counts as one with the removals that make room for it, and an angle type that code switches itself doesn't count. | M48, S16, `policy.py` (`_undone`). It holds for every decider. | The policy refused only all of an undone run's changes together, so 6 of 7 could come back at once, and the RulesDecider would have done that. gpt-oss's guard-2 run of 1MNA crashed four more times this way (iterations 5, 6, 7 and 10). On the saved runs, only those four steps are newly refused; no baseline run ever went back. |

## 1. Summary of recommendations

1. **Keep** the plan's safety core: deterministic tools, no shell/Python for the
   model, explicit cloud consent, honest outcome states, isolated parameterization folders.
2. **Change the control model.** The harness should run a *stage-gated state
   machine* (map → SASA → survey → iteration 1 → … → stop). Ask the model for
   bounded decisions only at defined decision points. Avoid a free-roaming
   agent that has to follow the 190-line SKILL.md over 50+ tool calls. Free
   agent mode can come later as an option for strong cloud models.
3. **Move every checkable rule and every calculation into code.** These
   include the k→constraint conversion, the 4-constraints/bead limit, stage
   gating, "no dihedral without its angles", type-10 switching, offset
   shifts, k·(σ_CG/σ_AA)² and unit conversion. The model chooses *what* to
   do. Code computes *how much*.
4. **Make Shaker return structured data.** Much of what the skill relies on
   is currently only printed or drawn: bead rings, per-term comparison,
   SASA marks, stage results, estimator caps and distribution shape. A
   text-only model needs these as JSON-serializable return values, never
   as parsed stdout or figures.
5. **Build a decision-level evaluation harness first (Phase 0).** Use frozen
   fixtures and expert gold answers. Without it, model choice and prompt
   changes are guesswork. The probes below showed failures that a "does a
   tool call round-trip" test would never catch.
6. **Add a rules-only baseline decider** that applies the skill mechanically.
   It tests the whole pipeline without an LLM. It also answers the key
   question: what does the LLM add over the rules?
7. **Defer** MLflow, MCP, generated notebooks, cost budgets, approval
   callbacks until after a first end-to-end flexible
   molecule works. Keep only the hooks for them.

## 2. Evidence from live probes (gpt-oss:120b, Ollama 0.40.11, LiteLLM-core 1.110.2, H200)

Scripts: `/local/pcardona/shaker_agent_work/` `probe.py` (A), `probe2.py` (B), `probe3.py` (C),
`probe4.py` (D). A-C and D2 use fake data on a 4-bead toy molecule. Small
samples: these show failure modes, not rates.

| probe | setup | result |
|---|---|---|
| A: tool calls, no argument validation | 3 tools, nested arrays | 0/4 usable: 3 ended in `KeyError: 'beads'` in the scorer, 1 in an HTTP 500 from Ollama's tool-call parser. Only the 500's raw text was captured there (`pair`, `r0`). |
| B: A + jsonschema validation + error feedback | same | 5/5 correct, each after exactly one rejected call; ~8 s per episode. The rejected calls used `pair` (and usually `r0`) instead of `beads`/`r0_nm`. Å→nm was right every time. |
| C: one `json_schema` decision | 5 candidates, one to be rejected | Parsed 6/6, expected set 0/6. B5 was rejected in 4/6, chosen in 2/6; one reply listed the same IDs as chosen and rejected. **Prompt confound:** the rule text discouraged pairs linked through an unmapped atom, and constraints vs "bonds" was ambiguous. |
| D1: schema vs. prompt conflict | prompt asks for other keys | schema followed 5/5 |
| D2: C with a per-candidate schema | still ambiguous: B5 is linked only through an unmapped atom | same answer 6/6 (B5 skipped), the literal reading of the rule; 1/6 replied with a **list instead of the required object** |
| D3: real survey (withdrawn reference molecule), 13 pairs, bond/constraint/skip | explicit `k > 25000` rule | 5/6 valid, all 5 follow the rule exactly; 1/6 a list instead of an object. The kinds differed from that molecule's reference, which the rule cannot produce. |

Takeaways:
- `response_format` json_schema through LiteLLM/Ollama/gpt-oss is **not a
  guarantee**: 2/17 replies in D broke the schema. Validate and re-ask in
  both interaction modes.
- The model applies explicit rules literally. Rule wording and completeness
  matter more than its "judgment", which these probes did **not** measure.
- Contradictory answers are possible with two free lists: use one
  decision per candidate, plus semantic validation.
- Code should still compute link provenance and defaults (S1).

## 3. Comments on the existing plan, section by section

| plan item | keep / change | why |
|---|---|---|
| Headless API + CLI (1) | keep | Correct. Report = markdown + JSON first; notebook generation later. |
| LiteLLM SDK, optional extra (2) | keep | Already in `pyproject` (`agent` extra, `litellm-core>=1.110.2`). Pin an upper bound tightly: LiteLLM's Ollama param translation (`reasoning_effort`→`think`, `response_format`→`format`, `num_ctx`) changes between minor versions. |
| Unattended + budgets (3) | simplify | Iterations, wall time, model calls, tokens: yes. **Cost budget: drop for v1.** It is unknowable for local models, and LiteLLM pricing tables are estimates. Approval callback: v2. |
| Cloud consent (4) | keep | Write it fresh (M7): gate cloud providers, `:cloud` Ollama tags and any non-loopback `api_base`. |
| Tools, not execution (5) | change emphasis | "Model selects actions and proposes parameter changes": restrict this to *stage-scoped* choices referencing **IDs** of candidates the harness generated. The model never types bead names or numbers that code could compute. |
| Skill as guidance (6) | change | Split into (a) policy-as-code, (b) short per-stage prompts with only the rules relevant to that decision, (c) worked examples from the tutorial. See section 5. |
| Rigid/fused later (7) | keep | Detection + `needs_review` stop is the right v1. |
| MCP/MLflow later (8) | keep | Fine. |
| Tools list (Tools 1–9) | restructure | Becomes harness stages + a few model-facing actions (section 6). Survey/measure/estimate/simulate/compare are **automatic** steps, not model choices. |
| Topology editing with round-trip preservation | change | Make a **structured topology model** (dataclasses with per-term provenance: iteration, reason, source) the source of truth and *render* the itp from it. A round-trip itp parser for arbitrary hand-edited files is a large, fragile job you don't need for v1. |
| Implementation sequence step 8 (evaluate at the end) | move to step 1 | See Phase 0. |
| Scientific stop criteria | revise | Encode the skill's criteria as policy code (6b): mapping gate, SASA ✓/⚠ vs AA with a checkable ⚠ justification (M1), unimodal terms ✓/⚠ and not `mean-off`, mean OC ≥ 0.50 (M3), plateau. Per-term noise must be reported (P11); `mean-off` needs an exemption for broad multimodal torsions (4b). |

**Lessons from `efa4910`** (its code is not reused, M7; these become
requirements for the new client): (1) consent gate for cloud models,
including `:cloud` Ollama tags and any non-loopback `api_base`; (2) retry
Ollama 5xx parser errors; (3) validation errors list the *expected* field
names; (4) a reply without a tool call at a structured decision point is
re-asked, not raised; (5) usage accounting and `prompt_eval_count` checks
(P3).

## 4. Shaker changes needed for text-only models

Principle: every number or classification the skill asks the agent to
*read* must be available as a return value. Nothing should require stdout
parsing or looking at a figure. Notebook behaviour stays unchanged: the
printing/plotting functions call the new structured functions.

| # | current | change | priority |
|---|---|---|---|
| S1 | `bead_neighbours` returns `{bead: [neighbours]}`. Rings only printed; **link provenance lost** (direct bond vs via unmapped atom X vs shared atom). | New `survey_beads(...)` → neighbours, per-pair link type and linker atoms, rings (`_bead_rings`), angle paths (3), dihedral paths (4), skip-bead triplets, and a default "hangs-from" bond set. Optionally RDKit-derived per-bead chemistry (aromatic, ring membership, element counts). `bead_neighbours` becomes a wrapper. | P0. **Done 2026-12-08:** `shaker.bead_neighbours(structure, mapping, resname)` (in `shaker/mapper.py`) now returns the survey as a dict (user decision: one function, keeping the name; the old `{bead: [neighbours]}` return is `["neighbours"]`, no wrapper, no `survey_beads`) → neighbours; links, one per neighbouring pair: beads, kinds (shared_atom / direct / via_unmapped) and linker_atoms (shared and unmapped atoms); rings; angles, dihedrals (chain paths) and skip_angles (consecutive beads one or two steps apart, at least one two, not folding back). Pairs and paths once each, first bead before the last in mapping order. Same neighbours as the previous `bead_neighbours` on 179 of the 183 `tutorials/param_examples` molecules (a regression check, old code vs new on the same inputs, not a check against the reference itps; `!` atoms left out of beads; skipped: SPER, CIT, GSH held out, and GUDP, whose .map names bead GYN3 missing from its `[ martini ]` section); the printout adds link counts, the beads joined through each unmapped group and candidate counts. Replaces `extras.link_provenance` and `build_fixtures.candidates()`; the survey reproduces the frozen 1MNA, GPC and TPP fixtures. **No default hangs-from set** (user decision, 2026-12-08): which beads joined only through unmapped atoms get bonds stays a D1 judgment (S03). No RDKit chemistry. `.map` atoms marked `!` (in the bead, not in its position) are unmapped for Shaker. |
| S2 | Per-term CG-vs-AA comparison (`_bonded_summary`, `_term_hints`) only reachable inside `plot_bonded_distributions`, which returns `fig`. | Public `compare_bonded(ref, cg, prev=None)` → list of dicts (mean, sd, Δ, OC, W, status, mean_off, hints, better/worse vs prev). Plot calls it. | P0. **Done 2026-12-08:** `shaker.compare_bonded(ref, other, prev=None, categories=...)` (in `shaker/plot.py`; `_bonded_summary` renamed and made public) → one dict per term: type, term, ref_mean, ref_sd, mean, sd, delta, oc, w, status, mean_off, hints, peaks; with `prev` also prev_oc, prev_status and change (better/worse/same by status). It raises if targets or bins differ (one check, shared with `plot_bonded_distributions`; `record_iteration`'s own bins check removed). `plot_bonded_distributions`, `record_iteration` and the phase-0 fixtures call it, and the report's better/worse lines use the same `_change` rule. Printed report byte-identical to before on 1MNA, GPC and TPP (AA, CG, Prev. CG). No mode flags on `plot_bonded_distributions`: the figure and print stay there, the data comes from `compare_bonded`. Per-term uncertainties (P11) not added. |
| S3 | Distribution *shape* judged by viewing a PNG (SKILL.md rule 3). | `describe_distribution(bins, hist)` → n_peaks, peak positions + weights, p1/p50/p99, skew, near-linear/flat/planar flags. Also an optional compact 16–24-bin quantized profile string for the model. This replaces vision. | P0. **Done 2026-12-08:** `shaker.describe_distribution(bins, hist, kind)` (in `shaker/plot.py`, next to the report statistics) → mean, sd, p01/p99, peaks (position, weight, sd per basin) and flags (multimodal, flat, planar, near-linear; near-linear is not the estimator's type-10 test, see M19). Smoothing σ = support/24 (15° for dihedrals; p01–p99 range otherwise); a peak counts if its prominence is ≥ 0.3 × its own height; peaks with < 10 % of the distribution are merged into their neighbours. p50 and skew left out (nothing uses them). It replaces `_n_peaks` everywhere: `_term_hints` returns its flags, and the bonded report shows the AA peak positions, e.g. `multimodal (-119, +121)`. Calibrated on all 135 AA bonds, angles and dihedrals of 1MNA, GPC, TPP and BasicParam (stable for σ 12–15°, own-height threshold 0.25–0.3). Profile string not added. |
| S4 | `bonded_estimator` returns **itp text**. k values, "capped from k=…", type-10 switches only in comments. | Refactor `_estimate_bonded_from_dict` to return term records (kind, indices, names, r0/θ0, k, func type, capped_from, notes). Then format text from them. | P0. **Done 2026-12-07:** `bonded_estimator(..., as_terms=True)` returns the records (kind, beads, funct, ref, ref_estimated, k, k_estimated, capped_from, notes, fourier); the text is formatted from them and is byte-identical on the 1MNA/GPC/TPP reference term lists. |
| S5 | `runSim` depends on cwd, **deletes `m.* r.* p.* pbc.* step* crash*` in cwd**, reports via print + `runSim.status` text. `prepare_setup_water`, `plot_sasa_dir(root="./SASA")` also cwd-based. | Add `run_dir=` (pass `cwd=` to subprocesses instead of `os.chdir`). Return a `RunResult` (per stage: finished, steps, Fmax (informational), LINCS warnings, stopped_early, ns/day; crash files; iter_dir; itp hash). `_stage_report` already builds most of it. Add an `mdrun_opts` profile (threads, `-nb`, pinning offset) for replicates (P10). | P0. **Done 2026-12-08:** `runSim(..., run_dir=)` and `prepare_setup_water(..., run_dir=)` (default: the current directory, so notebooks are unchanged). GROMACS gets `cwd=run_dir`; cleanup, logs, `runSim.status` and the checkpoint stay in `run_dir`; relative paths in other arguments are taken from it (`run_dir=X` behaves like `cd X`). `runSim` raises before deleting anything if `memion_2.gro` or `topol.top` is missing; `prepare_setup_water` raises if the structure or itp is missing. `runSim` returns a dict: `ok`, `stages` (the `_stage_report` numbers plus `crash_files` and `flags` per stage; crash files are now a stage flag, `N crash files`), `itp_sha256` (the `*.itp` in `run_dir` as the production stage's grompp read them; the checkpoint saves those bytes, so an itp edited during the run can't be mislabelled), `run_dir`, `iter_dir`. `ok`/`stages`/`itp_sha256` are saved as `iter_*/run.json` and returned by `iteration_history` as `run` (M20). Checked with real GROMACS 2023.5 (1MNA, short runs via `-nsteps`): called from an unrelated folder, one verbose run, then two runs at once in threads; all ✓, nothing written outside the run folders. Not done: the `mdrun_opts` profile (left to the phase-3 harness; `prodOPT` strings work), and a failed run returns nothing (it raises as before; stage and reason are in `runSim.status`). |
| S6 | `record_iteration` stores only ✓/⚠/✗ **counts**, mean OC, SASA %. Returns a path. | Also store per-term summary (from S2) and overlap per-bead/worst pairs. Return the metrics dict. Add `iteration_history(run_dir)` returning data. Stop criteria need per-term data. | P0. **Done 2026-12-08:** `record_iteration` also stores `overlap_beads` ({bead: mean OC}), `overlap_pairs` ({"A-B": OC}) and `terms` (the `compare_bonded` records), next to the existing counts. New `shaker.iteration_history(run_dir)` returns every iteration's metrics as a list of dicts (`iteration`, `dir`, plus what was recorded); the printed history table is built from it and is unchanged (checked on two real TPP iterations; the stored records give the same 6 status changes as the S2 report). `record_iteration` still returns the `metrics.json` path, not the dict: the tutorial cell shows the return value, and a dict with every term would flood it; the data comes from `iteration_history`. One history store for skill and harness, all iterations kept (M20). |
| S7 | `plot_sasa_dir` returns items but requires plotting; marks only printed. | `sasa_summary(root, reference="AA")` → name, mean, sd, %, mark. | P1. **Done 2026-12-08:** `shaker.sasa_summary(root="./SASA", reference="AA", xvg="SASA.xvg")` (in `shaker/plot.py`) → one dict per folder, sorted by name: name, mean, sd (nm²), delta (nm²), pct (% of the reference, as `record_iteration`'s `sasa_pct`) and status (✓/⚠/✗); the last three None for the reference and when it is absent. No figure; prints `plot_sasa_dir`'s report. One mark rule (`_sasa_status`) for the report, the summary and the history table (it was written out twice). `record_iteration(sasa=...)` takes the records or `plot_sasa_dir`'s items. `plot_sasa_dir` unchanged (still returns `(fig, ax, items)`); report byte-identical to before on 12 real SASA folders, history table identical. Marks are still judged on the unrounded deviation, not the 1-decimal % shown. |
| S8 | `assess_overlap_matrix` always builds a figure; worst beads/pairs only in report text. | `plot=False` path; return per-bead means and worst pairs in `oc`. | P1. **Done 2026-12-08:** no `plot=False` path (user decision: it duplicated `show=False, outfile=None`, which the agent uses; the figure costs ~0.1 s on 5–8 beads, and S9 handles closing figures). `oc["summary"]`: mean_oc; counts per mark; beads (bead, oc, status), worst first; pairs, worst first: pair, oc, status, ref_mean/ref_sd (AA, Å), mean/sd (CG), delta (CG − AA) and mean_off, from the same histograms with `compare_bonded`'s statistics (user request: the direction of a pair's error, so the agent needn't re-measure it). The printed summary is built from it (byte-identical to before on 1MNA, GPC and TPP), and then each worst pair also shows its delta, e.g. `PYR3-THA2 0.13 ✗ (+0.86 Å)` (user request, so the direction is visible in the printout too; tutorial notebooks' stored overlap outputs differ on re-run in this line and the footnote); worst-pair means, sd and OC equal `compare_bonded` within 1e-3 (the two distance routines differ in float32 rounding). `record_iteration` unchanged (still stores overlap_beads and overlap_pairs). |
| S9 | Global `set_options`, matplotlib figures created even when `show=False`. | Agent runs with Agg backend, closes figures, sets options in a context manager and restores them afterwards. | P1. **Done 2026-12-08:** `set_options(...)` also works as a context manager: `with shaker.set_options(show=False, ...):` applies the settings inside the block and restores the earlier ones on leaving it, even after an error (nested blocks restore their own start). Called plainly it behaves as before: the settings last for the session (only a `with` block restores), and the returned object shows nothing when the call ends a Jupyter cell (`_ipython_display_`; terminal IPython prints an empty `Out[n]:`). No separate function (a `shaker.options` function would shadow the `options` submodule). Figure audit: every matplotlib figure goes through `_finish_figure` (SASA, bonded, overlap, dihedral fits; `render_2dMapping` is RDKit SVG, `render_*` are nglview), and validation runs before figures are created; `_finish_figure` now closes the figure even if saving fails. One TPP analysis round with `show=False` (bonded, SASA, overlap, estimator with dihedral fits) leaves no figure open and restores the options. Figures are still built with `show=False` (S8 decision, ~0.1 s). The Agg backend is the agent process's setting (Phase 3), not Shaker's. |
| S10 | Mixed units (Å in measurements, nm in itp) and ✓⚠✗ glyphs. | Model-facing JSON: unit suffix in every field name (`mean_A`, `r0_nm`), statuses as words (`good/warn/bad`). Keep glyphs for humans. | P1 |
| S11 | MDAnalysis Universe reloaded per call; MDAnalysis bond guessing on first residue. | Cache universes per project; record the guessed bond list in the project for reproducibility. | P2 |
| S12 | Rigid units only described in the rules. The vsite generators take a hand-picked frame, check only the average structure, write no hinge terms and modify the caller's mapping in place. A bond to a vsite can come out of the estimator as a constraint, which grompp rejects. | Detection, frame scoring, mapping copy, estimator awareness of vsites. | M21. **Done 2026-12-08:** `rigid_units(u, resname, survey, beads=None)` (fused 3-bead rings sharing a bead; status `rigid`/`borderline`/`flexible` from raw pair-distance sds, ≤ 0.10 / ≤ 0.15 Å; attached beads; `inside_terms`; `beads=` measures any group). `vsite_frames(u, resname, beads, average, survey=None)` scores every hinge (4 beads, shared edge, 5 frame pairs + improper, `virtual_sitesn`) and triangle (`virtual_sites3`): worst-site reconstruction error over the trajectory (p95/max), frame-pair sds, shape, inside count, fold, attachment beads; same maths as the generators (refactored into `_vsites3_factors` / `_vsitesn_solver`; generator output byte-identical on 858 cases). Generators return a mapping copy (`mapping` untouched). `bonded_estimator(virtual_sites=)`: a bond to a site stays a bond, k capped at the constraint threshold with a comment (O7). grompp 2023.5 checked: a constraint on a vsite is fatal; two `[ constraints ]` sections are fine. |

**Is `plot_bonded_distributions(verbose=True)` enough?** From the code and the
AA data (the run-based evidence previously here used deleted `CG_WAT`
iterations and is withdrawn; new runs are summarised in 4b):
- The content is close to what D3 needs, but it is a print side effect of a
  plotting function. `compare_bonded` now returns it as dicts (S2).
- **Peak detection is unreliable both ways.** Default `_n_peaks` (5-bin
  smoothing, prominence 0.2) misses real minor states. Without smoothing at
  prominence 0.1 it reports 6-86 "peaks" for noisy dihedrals (1MNA, GPC, TPP).
  Use a physical-unit kernel or a statistical multimodality test, calibrated
  on labelled terms (S3).
  The R24 check (2026-12-07, `evals/phase0/results/2026-12-07_r24_flat_check.md`)
  shows the cost: the overall circular sd tags 8 dihedrals `flat`, but 5 of them
  have two clear peaks (1MNA D02; TPP D02, D03, D04, D06). `_term_hints` calls all
  8 `multimodal`, including the 3 that are flat. Smoothing in degrees (15°) with
  prominence relative to the uniform density separates the two on this set.
  The plan is to fix the peak detector in Shaker (S3). The check script
  (`/local/pcardona/shaker_agent_work/flat_check/check_flat.py`) is temporary,
  and is replaced by Shaker's detector once that exists.
  **Done (S3, 2026-12-08):** `describe_distribution` replaces `_n_peaks` and
  check_flat.py (which no longer runs, since `_n_peaks` is gone). On the 8 R24
  `flat` dihedrals it gives the same split: 5 multimodal, 3 flat (GPC D01, D02;
  TPP D07). On angles it also finds secondary populations the old detector
  missed (e.g. TPP PYR1-PYR3-THA1 113°/139°, C1-P1-P2 119°/155°; GPC
  P1-ALC1-ALC2 95°/135°). Work files: `/local/pcardona/shaker_agent_work/phase1/s3/`.
- The report has no topology: no "parameterized vs emergent", no current
  r0/k/funct. Prev-run changes are status flips only, without uncertainty.
- Nothing is printed for a single dataset (AA-only survey).

S1–S6 are small, self-contained refactors with existing tests to extend
(`tests/test_mapper.py`, `test_plot.py`, `test_estimator.py`,
`test_system_builders.py`). They also help notebook users.

## 4b. Reference set: `tutorials/param_examples` (2026-12-01)

187 Martini 3 metabolite topologies (`itps/`) with `.map` mappings and 1 µs AA
trajectories (5001 frames). The BasicParam molecule is no longer a reference;
its earlier results are withdrawn. **115 of 187 topologies use virtual sites**;
those stay out of scope until Phase 7 (M2), which leaves 72 candidates for
evaluation and hold-out. (M21, 2026-12-08: virtual sites are now in scope;
LTRP is the first virtual-site test molecule, 7b.) Eight folders lack an AA or map file under the
expected names (mostly amino acids).

Per M4/M5, the findings below where the references and the skill rules
disagree are documentation only. They don't change the rules, and the agent
isn't scored on reproducing the reference itps.

Tested (no virtual sites, chosen to differ): **1MNA** (aromatic ring + amide, 5
beads, all constraints; the tutorial molecule), **GPC** (flexible charged chain,
5 beads, bonds, type-10 angles), **TPP** (ring + charged chain, 8 beads,
bonds/constraints, impropers and propers). For each: the reference itp, a fresh
`bonded_estimator` on the reference's term list, and fresh bonds-only. Shipped
MDPs, 200 ns, one run each. Data and scripts: `/local/pcardona/shaker_agent_work/pe`.

| molecule | variant | mean OC | ✓/⚠/✗ | skill stop check (unimodal ✗ or mean-off) | SASA % AA / % mapped |
|---|---|---|---|---|---|
| 1MNA | reference | **0.883** | 8/2/0 | pass | 94.5 ⚠ / 100.0 |
| | estimate | 0.837 | 6/0/4 | 4 angle/dihedral terms | 94.6 / 100.1 |
| | bonds-only | 0.654 | 5/0/5 | 5 terms | 93.9 / 99.4 |
| GPC | reference | **0.859** | 7/2/0 | pass | 94.6 ⚠ / 99.5 |
| | estimate | 0.828 | 4/5/0 | pass | 93.9 / 98.8 |
| | bonds-only | 0.767 | 4/4/1 | 1 angle | 95.9 / 100.9 |
| TPP | reference | 0.573 | 8/4/6 | 5 terms, incl. PYR3-THA1 +0.47 Å | 103.7 / 102.6 |
| | estimate | **failed in 5 of 7 runs of 200 ns** (blow-ups at 11-86 ns; the user's run and 1 of mine completed) | | | |
| | bonds-only | 0.578 | 7/2/9 | 7 terms | 105.2 / 104.1 |

Block sd of mean OC (5 x 40 ns): 0.0015-0.005.

Findings:
- **Connectivity is never the hard part here.** In all three, `bead_neighbours`
  returns exactly the reference's bonded pairs. The judgement lies in kinds,
  angles, dihedrals and stiffness.
- **The k > 25000 constraint rule disagrees with the references** in 2 of 3:
  GPC's reference uses only bonds (the estimator constrains NC3-C1), and TPP's
  constrains pairs the estimator makes bonds.
- **Boltzmann inversion is too soft for 1MNA.** The reference beats the estimate
  by using angle k = 400/300, above the skill's 250 cap, and an improper with
  k = 24.8 vs the estimate's 2.96. Even at k = 400, the CG AMD1-CO1-ARO1 sd is
  4.7° vs 2.7° in AA. The cap rule blocks the fix the reference applies.
- **References use conventions the skill doesn't describe:** type-10 angles
  throughout (GPC, TPP), type-2 "impropers" with tiny k as chain torsions (GPC),
  `#ifdef FLEXIBLE` bond/constraint pairs, explicit masses. The policy must
  allow them, or the evaluation must accept deviations.
- **The TPP estimate is unstable, and one completed run does not show otherwise.**
  Same itp: the user's GPU run and 1 of my 5 reruns completed. My other runs
  failed at about 11, 28, 43 and 52 ns ("Bond length not finite", segfaults)
  plus one GPU hang at 86 ns, on CPU and GPU alike (2026-12-02). Not localised:
  frames are 20 ps apart. Candidates: weak type-1 angles (PYR2-PYR3-THA1 k 9.4
  reaches 150-167°, with an improper across it; THA2-C1-P1 k 11.8 with a proper
  across it; the AA reaches 170° and 180°), and distortion of PYR3-THA1-THA2 /
  THA1-THA2-C1 to 108-133° (AA max 85/92°). The reference uses type-10 angles
  throughout and had no failures in 2 runs. Policy: the estimator should use
  type 10 by angle *range*, not θ0 > 140°; and 'stable' needs more than one
  completed run, or the agent will accept unstable topologies by luck.
  **Fixed (2026-12-03):** with the estimator's type-10 rule changed to "any AA
  population at θ >= 140°" (user's change), PYR2-PYR3-THA1, THA2-C1-P1 and
  C1-P1-P2 become type 10, and 7 of 7 runs completed 200 ns (5 CPU, 2 GPU
  defaults), with no LINCS warnings.
- **The TPP reference does not reproduce this AA** (6 ✗; no better than
  bonds-only). The map conversion was checked (atom names, shared O4). Probably
  built against other data or for other targets. Under M4 it is a comparison
  point only, never a gold answer.
- **A stale itp invalidated a manual TPP run (2026-12-03).** The notebook
  writer cell skips writing when `initial_CG.itp` exists, so the user's run
  simulated the Dec 2 old-rule itp although the cell above printed the new
  type-10 footer. It failed the old way (PYR2-PYR3-THA1 at 176.8°,
  THA2-C1-P1 at 175.0°, then a GPU-side hang at 39 ns). The harness must render
  the itp from the topology model every iteration and store its hash with the
  run (Phase 2/3); never skip on "file exists".
- **SASA vs AA is limited by the mapping:** the mapped models are 94.4 % (1MNA)
  and 95.0 % (GPC) of AA, while the references are ~100 % of mapped. Under M1,
  SASA is still judged vs AA: 1MNA's mapped model is ⚠ (passes the mapping
  gate), so its final model can only end at ⚠ via the C2 justification path.
  That makes 1MNA the natural test for C2. GPC sits on the 5 % boundary
  (noise matters, P11). TPP is ✓.
- **Under M3, all three references clear the 0.50 floor** (0.883, 0.859, 0.573),
  and so do the bonds-only runs (0.654, 0.767, 0.578). The floor rejects
  broken models; it doesn't separate good ones. Stages still matter because of
  the per-term criterion C3.
- `mean-off` is misleading for broad multimodal dihedrals. GPC C1-P1-ALC1-ALC2
  is flagged (circular means -9° vs -177°, sd ~97°) although OC is 0.81.
- grompp warns about the unused `-DFLEXIBLE` define for every itp without an
  `#ifdef`, which `maxwarn=1` absorbs. A second real warning would then fail
  the run, and a first unexpected one would be hidden.
- In the tutorial notebook, cell [18] still holds BasicParam targets (it was not
  re-run), and `render_ensemble` selects BasicParam bead names.
- `runSim`'s ✓ on a stage means the stage completed, not that minimisation
  reached the force target (by design). The harness can store Fmax for the
  report but must not gate on it.

## 5. Skill changes

1. **Split by audience.** `SKILL.md` stays as the Claude Code + Jupyter skill
   (it works there). Agent-mode prompts move to `shaker/agent/prompts/`, one
   file per decision point. Drop notebook mechanics: Jupyter MCP, cell
   timeouts, scratch PNGs, "end cells with `_ =`".
2. **Classify every rule in `martini_rules.md`**, with a domain expert, as:
   - *invariant* → policy code (e.g. ≤4 constraints/bead, no angle inside a
     constraint triangle, no dihedral without its angles or the 1-3
     substitute, no angles in iteration 1, no skip-bead terms before
     iteration 3, k_θ cap, no tabulated potentials);
   - *calculation* → code (offset shift, k scaling, constraint conversion,
     type-10 switch, "close non-neighbour pair < 5.5 Å" detection);
   - *pre-classification* → code tags candidates (obvious angle: sd ≲ 15°
     and unimodal; near-linear; flat; planar; multimodal; already reproduced
     by CG within ✓). The prompt then says "choose among `obvious` angles";
   - *judgment* → stays in the prompt (chemically meaningful bonds, diagnosis
     of a mismatch, which of several valid fixes, when to give up on a term).
3. **Rewrite vague quantifiers as code-computed tags.** "≲", "reasonably
   stiff" and "roughly right" are where small models diverge.
4. **Add 2–3 worked examples per decision point** (input digest → correct
   decision + reasons). For 5B-active-parameter models, few-shot examples are
   worth more than rules. Take them from molecules **outside** the test set
   (7b): examples from 1MNA/GPC/TPP would leak the answers into the
   evaluation. Each example's "correct decision" is the skill-rule answer
   (M5), not the reference itp's choice.
4b. **Done 2026-12-03 in the skill:** mapping gate (✗ beyond 10 % → stop and
   tell the user), SASA ⚠ only after no rule-compliant bonded change helps,
   mean OC ≥ 0.50 floor, "rules win over existing topologies". The type-10
   wording in SKILL.md step 3 was aligned with the estimator's new rule.
5. **Fill `references/README.md`** with open-access versions; the harness
   should never send PDFs to the model.

## 6. Proposed architecture (v1)

```text
CLI / Python API
  └─ Project (dir, state.json versioned, journal.jsonl, inputs hashed, lock;
             iteration metrics only in run_dir/iter_*/{metrics,run}.json, M20)
      └─ Orchestrator: deterministic state machine
          ├─ automatic steps → Shaker structured APIs (S1–S8), GROMACS
          ├─ Policy engine (invariants, calculators, stop criteria)
          ├─ Topology model → render itp per iteration (provenance per term)
          └─ Decider interface
               ├─ RulesDecider     (mechanical baseline, no LLM)
               ├─ LLMDecider       (LiteLLM: tool calls or json_schema)
               └─ ReplayDecider    (recorded decisions → deterministic tests)
```

Decision points (each one model call or a short tool episode, all IDs
pre-generated). Since M62 (2026-12-22) a model is asked at D3 only: the rules answer D1 and D2, code
decides D4, and the objection flow below is gone:

| decision point | input digest | model output (schema) |
|---|---|---|
| D1 confirm bonds | survey (S1) + AA stats + default bond set | per-candidate include/exclude + reason |
| D2 choose angles (iter 2) | tagged angle candidates with AA and CG stats | per-candidate include/exclude (the iteration-2 set is binding, M13), optional objections `{id, code, reason}` |
| D3 diagnose + fix (iter ≥3) | `compare_bonded` flagged terms, close pairs, SASA, overlap worst pairs, history, open objections with evidence | list of `{action: add_term \| shift_ref \| scale_k \| set_type10 \| add_1_3_bond \| add_exclusion \| remove_term, target_id, reason}`. Code computes values and policy checks. One resolution per open objection: `acted` (a policy-passing action on that term) / `dismissed` / `keep_open`. |
| D4 stop / continue | stop-criteria evaluation (computed), open issues, open-objection count | `continue` with a hypothesis, or `stop` with a per-issue explanation. Code decides the outcome label; the model only writes caveats. Open objections never block stopping. |

**Objection flow (M13).** The orchestrator writes each D2 objection to `journal.jsonl` and to
`state.json` (`open_objections`), so the topology still follows the rules. After the next run, code
attaches evidence to each open objection: the term's CG vs AA comparison (OC, mean offset), capped k,
reproduced or C3 status, the dihedrals running through it, and the actions the policy allows on it. D3
resolves every open objection. `acted` needs a policy-passing action on that term in the same answer, so
an objection never overrides an invariant (e.g. removing an angle a dihedral needs, R22). Resolutions are
journalled; `keep_open` objections reappear at the next D3. The final report lists all objections and
how each was resolved.

Each digest stays at about 2–6k tokens. The conversation is rebuilt from
`state.json` and `iteration_history` each decision, so there is no long-history dependency and
context exhaustion doesn't happen. The probe used ~1.7k prompt tokens per
call.

## 6b. Gates, stop criteria and outcome labels (policy code)

All computed by the policy engine from stored data; the model never asserts
them (P5). "Missing data" makes a criterion `unknown`, never `pass`.

**Gates (stop before spending simulation time):**

| gate | when | check | on failure |
|---|---|---|---|
| G1 mapping SASA | after mapping + `run_SASA` | mapped-CG SASA vs AA: ≤ 5 % ok, ≤ 10 % ok with a report note, > 10 % fail (M1) | outcome `needs_mapping`; message to the user that a better mapping should be provided. Continue only with an explicit user override flag, recorded in the report. |
| G2 rigid unit | after the survey (S1) | `rigid_units` finds a unit that counts (`rigid`, or `borderline`: largest pair sd 0.10–0.15 Å); if the mapping has dummies (type U), each one's frame is exactly one fragment (a 3-bead ring or a fused unit) of at most 4 beads, and no bead is in two frames (X07) | build it in iteration 1 (M21): frame chosen from `vsite_frames`, sites from the generators. `needs_review: rigid unit` only if no frame is buildable. A borderline unit is a report caveat, and the frame's reconstruction error is reported (M27). Dummies that fit: divide and conquer, in iteration 1 (X08). A dummy that doesn't fit: `needs_review: dummy` before any bonded work (O11, O12) |
| G3 inputs | start | AA trajectory whole (no PBC jumps in mapped bead distances), mapping atoms all present | `needs_review` with the reason |

**Per-iteration criteria** (evaluated on the production profile only, P15):

| id | criterion | pass | notes |
|---|---|---|---|
| C1 | stability | every stage finished (`runSim` ✓ means the stage completed; reaching the minimisation force target is not required), no LINCS warnings, no crash files | one clean run is necessary, not sufficient; see "replicates" below |
| C2 | SASA vs AA | ≤ 5 % pass; ≤ 10 % `pass_justified` only if the justification test holds; > 10 % fail | **Justification test (M1):** after C1, C3 and C4 first held, at least 2 iterations changed the bonded model, every change passed policy, and neither of the last 2 brought SASA more than 0.5 points (of % AA) closer to AA than the iteration before it (M33); D4 lists those changes. Also justified, once C1, C3 and C4 have held, when no allowed change is left to make (M41). Bond-length scaling for SASA is forbidden by policy, so it can't be one of them. |
| C3 | terms | each unimodal candidate ✓/⚠ (OC ≥ 0.65) and not `mean-off`, whether or not the itp has a term for it (M37); each multimodal dihedral ✓/⚠ by OC only (M49) | exempt, and listed in the report: multimodal angles and distances handled per the rules; dihedrals with a near-linear angle of their own, ✗ only (M49); terms with every bead inside a built rigid unit, except a hinge's improper (M32); angles inside a triangle of three constraints (M40); alternatives measured for S11 while the itp has no term on them (M47). A pass with OC < 0.67 gets a caveat (M33) |
| C4 | global shape | mean OC of the overlap matrix ≥ 0.50 (M3) | floor; a pass below 0.51 gets a caveat (M33) |
| C5 | plateau | mean OC improved by < 0.01 vs the previous iteration, or no change is left to make (M38) | never overrides an open C3 failure (skill step 6) |

**Replicates (M10):** before the final outcome, rerun the final itp N times on
separate CPU cores (P10); C1 must hold in all of them.
- `dev` profile (development, testing, evaluation): N = 3.
- `production` profile (end users): N = 1. The old TPP estimate passed C1 in
  2 of 7 runs, so one run would accept a model like it about 30 % of the time.
  The report says so. This is why the type-10 rule and the other stability
  invariants must be in policy code, and why evaluation uses `dev`.

**G1 override (M11):** `force_mapping=True` lets bonded work continue on a
mapping beyond 10 %. The outcome is then at best `accepted_with_caveats`, with
the mapped SASA in the caveats.

**Outcome labels:**
- `accepted`: C1–C5 pass with SASA ✓;
- `accepted_with_caveats`: as above but SASA `pass_justified`, or multimodal
  exemptions, or failing terms inside a built rigid unit (M32) or angles
  inside a constraint triangle (M40), or an alternative measured for S11
  that has no term (M47), or a pass within the margin of its limit (M33);
  caveats listed;
- `not_acceptable`: iteration or time limit reached with a criterion failing,
  or a criterion failing with no allowed change left to make (M39); states
  which one and what was tried;
- `needs_mapping` (G1), `needs_review` (G2/G3; oscillation is refused by the policy
  instead, M42);
- `failed`: the decider gave no usable answer. A technical failure (GROMACS, model endpoint) after retries stops
  the run without a label, and it can be resumed (M61).

## 7. Roadmap

| phase | content | exit criterion |
|---|---|---|
| **0. Eval harness & interaction choice** (≈1 wk) | Freeze 1MNA/GPC/TPP fixtures (survey, AA/CG measurements, one CG comparison) as JSON. Write 8–12 decision scenarios with acceptance sets derived from the skill rules (D1–D4, incl. traps: shared-atom spurious pairs, near-linear angle + dihedral, multimodal term, capped angle, mapped SASA > 10 % (G1), SASA ⚠ with/without a valid justification (C2)). Runner: model × prompt × interaction mode (tool calls vs json_schema) × N=10 seeds → accuracy, validity, retries, latency. Run gpt-oss:120b + 2–3 alternatives (section 9). | Chosen interaction mode and baseline model with measured accuracy per decision point. |
| **1. Shaker structured APIs** | S1–S6 (then S7–S9), no behaviour change for notebooks; tests. | `uv run pytest` green; notebooks reproduce tutorial output. |
| **2. Topology model + policy engine** | Dataclasses, itp renderer, invariants, calculators, gates G1–G3 and criteria C1–C5 (6b) with explicit "missing data → unknown". Virtual sites, masses and exclusions in the topology model; X04/X05 as invariants (M21). Pure Python, no LLM/GROMACS. | High unit-test coverage, incl. one test per gate/criterion and per outcome label; renders a known itp equivalently. |
| **3. Orchestrator + RulesDecider** | Parameterization folder (`Parameterization`), state, journal, resume-from-verified-state, run_dir-isolated `runSim`, itp re-rendered and hashed each iteration (4b), smoke vs production profiles, final replicates. | The 7b test set (1MNA, GPC, TPP, LTRP, NAPH, 2T) end-to-end with RulesDecider, scored per 7b (all six since 2026-12-19, user decision: the baseline for Phase 4's exit). |
| **4. LLMDecider** | New LiteLLM client and decision loop (M7, lessons in 3); retries on Ollama 5xx; semantic validation; budgets; consent; `num_ctx` + truncation detection; journal of prompts/outputs. | Test set end-to-end with gpt-oss:120b; outcome ≥ RulesDecider per 7b; no fabricated metrics. |
| **5. Scientific evaluation** | Held-out molecules (7b), replicate runs to measure metric noise (P11), human baselines where available. | Documented outcome table vs RulesDecider and, as context, vs reference itps. |
| **6. CLI, report, docs, packaging** | `shaker-agent run/status/resume/report`; markdown report; docs on privacy, hardware, models. | Wheel installs with and without `[agent]`; CI with Replay/Fake deciders. |
| **7. Extensions** | Multimodal handling (rigid units/virtual sites moved forward by M21), free-agent mode for strong cloud models, MCP server, optional MLflow tracing, notebook report. | Per feature. |

## 7a. Phase 0 status (2026-12-04)

Harness built in `evals/phase0/` (see its README): fixtures for 1MNA/GPC/TPP from real 200 ns runs, 20
scenarios (D1 ×3, D2 ×6, D3 ×6, D4 ×5; D2/D3 in "tagged" and "raw" prompt variants), json and tool
modes, schema + semantic validation with re-ask, rule-derived acceptance. Models installed in the system
Ollama (0.40.18): gpt-oss:120b, qwen3.5:122b (122B-A10B), qwen3:30b-a3b. GLM-4.5-Air could not be pulled
(Q4 is a sharded GGUF, unsupported by Ollama's registry pull; needs a manual merge + `ollama create`).
Full run (3 models × 2 modes × 20 × N=10) done 2026-12-04; analysis in
`evals/phase0/results/2026-12-04_full_run.md`. **Phase 0 outputs:** interaction mode = json schema with
validation (tool mode as fallback; accuracy difference within noise, json 100 % first-try valid);
baseline model = gpt-oss:120b (98 % accepted on tagged D2/D3, median 5–6 s per decision; qwen3:30b-a3b
equally accurate at ~3× the latency, qwen3.5:122b less accurate and slowest). Code-side tags are worth
20–40 points of accuracy versus raw statistics, far more than the choice of model. Remaining tagged
failures are mostly actions the policy would reject; the harness should feed policy rejections back as a
re-ask, as the pipeline will.
Added 2026-12-05: **nemotron-3.5-super** (Nemotron 3.5 Super VL, 123.6B-A12B): json mode 99 % accepted
(198/200), 100 % even on raw prompts where the others reach 65–77 %; equal to the others on tagged
prompts. Costs: median 21 s per decision, D3 ~67 s, ~7k output tokens; reasoning overflowed `num_ctx`
16384 in 23 calls (recovered by re-ask). Tool mode unreliable with Ollama's Nemotron parser. Decision:
gpt-oss:120b default (speed), nemotron-3.5-super the high-accuracy option. Nemotron 3 Ultra (550B-A55B)
doesn't fit the H200.
Added 2026-12-05: **qwen3.8:27b-q8_0** (json only): 99.5 % accepted (199/200), 60/60 tagged, 59/60 raw;
statistically equal to nemotron, better than the other three (p ≤ 2e-4). Valid on the first try in 199/200,
~2k output tokens (a third of nemotron's), median 26 s, D3 ~68 s. Phase 0 is now saturated at the top: it
cannot separate the two best models; harder scenarios (hold-out molecules, Phase 1+ data) are needed.
Added 2026-12-05: **qwen4:35b-a3b-bf16** (user Ollama 0.40.21 server) 194/200, median 7 s, D3 37 s; tied with
the top two, faster on easy decisions. **claude-opus-5-5** (headless Claude Code on the subscription) 184/200,
median 7 s; all 16 failures are one item: it drops the TPP angle A02 in the bond + two-constraint triangle as
redundant, overriding the code tag (R18 allows it). Answered by M13 (2026-12-07): the D2 set is binding
in the prompt, and the model may attach objections that later steps resolve.
Decision 2026-12-05 (M12): keep qwen4:35b-a3b-bf16, gpt-oss:120b and claude-opus-5-5 for all further tests; choose
after a full parameterisation. (Measured GPU memory at `num_ctx` 16384: gpt-oss 61 GiB, Qwen4 bf16 69 GiB.)

Early observations from smoke runs (n = 1 per cell, not rates):
- gpt-oss:120b: all answers valid; tagged prompts accepted in every D1/D2/D3/D4 case, raw prompts failed
  most D3 cases (shift_ref on terms not mean-off, shifting a multimodal term, re-adding an existing
  angle). First sign that code-computed tags and allowed-action lists carry much of the accuracy.
- A harness bug inflated tool-mode retries (the system prompt asked for plain JSON); fixed before the
  full run.
- No reference molecule without virtual sites has unmapped-atom links, so that D1 trap isn't tested.

## 7a2. Phase 1 status (2026-12-08)

S1–S9 done (section 4 table); `uv run pytest` green (266 tests). S10 and S11 are not part of the exit
criterion and remain open.

**Notebook check (exit criterion), 2026-12-08, commit e1263b3.** The tutorial notebook
`tutorials/1_BasicParameterization/Parameterize_with_Shaker_Tutorial.ipynb` was executed in full
(`jupyter nbconvert --execute`) on a copy in an empty folder (`../AA_references` linked to the repo's),
so no earlier `CG_WAT`, SASA or `cg_mapped` data was used. `runSim` used the shipped MDPs: minimisation
converged (2551 steps, Fmax 8.2), relaxation 10 ns, production 200 ns, no LINCS warnings; ~16 min in all
on the H200. No cell raised an error or wrote non-progress stderr. Text outputs compared cell by cell
with the saved ones:
- **Identical:** imports, mapping and its report, 2D render, nglview widgets, estimator cell, folder
  setup, target lists.
- **Changed by design:** the estimator's type-10 comment wording (M18; same parameters, 145.71°, k 69.0);
  the bonded report's hints (S3: peak positions such as `multimodal (55, 71)`, new legend text, and the
  new detector drops `multimodal` from R2-P1-R4-R6 and adds it to R3-R2-P1-R6, both AA-side); the overlap
  report's worst pairs with their delta and the new footnote (S8).
- **Changed by the new run and the fresh folder:** CG statistics, overlap values and simulated SASA
  (−8.4 % vs −8.5 %) from the new trajectory; the saved output's stale `CG_Simulated` SASA entry,
  Prev. CG comparison and iterations 0–3 are absent; run timings and the minimisation differ (the saved
  run stopped at 5001 steps with Fmax 71.6).

Exit criterion met for this tutorial. Tutorials 2 (complex mapping) and 3 (virtual sites) were not
re-run. The tutorial's saved outputs were left as they are (user decision): they predate S3, S8 and M18.
Executed copy and diff: `/local/pcardona/shaker_agent_work/phase1/nbcheck/` (`executed.ipynb`,
`compare.txt`), outside the repo.

## 7a3. Rigid units status (2026-12-08, M21)

S12 done (section 4); `uv run pytest` green (301 tests). **LTRP iteration 1**, built by script with the
agent workflow's calls (the notebook's cells give the same itp), shipped MDPs, 200 ns, fresh `CG_WAT`.
Bead types and charges are the only inputs taken from the reference (as user mapping inputs, M4):
- G1: mapped SASA 103.6 % ✓.
- `rigid_units`: SC1–SC5 (rings SC1-SC2-SC3 and SC3-SC4-SC5 share SC3), `borderline` (largest pair
  sd 0.140 Å, SC1-SC5); BB0 attached to SC1, flexible (0.53 Å).
- `vsite_frames`: 6 buildable hinges, all on SC1 SC2 SC4 SC5 with SC3 as the site (worst error
  p95 0.18 Å, max 0.33 Å); the best triangle gives 0.53 / 0.88 Å with neither site inside it.
  Chosen: hinge SC1 [SC2 SC4] SC5, the only one whose frame pairs leave out SC1-SC5, with the
  attachment bead SC1 on the frame. AA fold −0.3 ± 6.0° (both wings on the same side of SC2-SC4).
- itp: SC3 as `virtual_sitesn` (weights 0.19 / 0.32 / 0.30 / 0.19), exclusions within the unit,
  mass 45 on each frame bead. Estimator: BB0-BB1 and 4 hinge pairs as constraints, BB0-SC1 and the
  hinge pair SC1-SC4 as bonds (k 24 706 and 22 792, just under 25 000), improper −0.35°, k 225.
- Run: every stage ✓, no LINCS warnings (production 14 216 ns/day, 20 min).
- **Unit reproduced:** all 10 unit pairs ✓ (OC 0.85–1.00), fold ✓ (OC 0.96, CG −0.4 ± 6.2°).
  SC3-SC5 is also marked `mean-off`: its AA distribution fits in one 0.2 Å bin (histogram sd
  0.004 Å), so a 0.004 Å shift trips the test (O8; fixed by M30).
- Rest of the molecule, as expected for bonds only: BB1-BB0-SC1 is 68.5 ± 2.9° in AA and
  130.6 ± 18.1° in CG, so BB1-SC1 sits 1.81 Å too far apart (OC 0.00). The iteration-2 angle spans
  it. SASA 108.0 % ⚠, mean overlap 0.73, bonded 13 ✓ / 13 ⚠ / 20 ✗.

Not done: iterations 2+, replicates, the hold-out molecule (FMN, M28). Data:
`/local/pcardona/shaker_agent_work/vsites/` (`ltrp/build/`, `chol/`, `grompp_test2/`), outside the repo.

Second check of the functions on tutorial 3's cholesterol data (78 copies, no box): ROH R1 R2 R3 R4
form one `rigid` unit (0.084 Å); R5, R6 and C1 are attached, `borderline`. The tutorial's 8-bead
core (all but C2) measures `flexible` (R5-R6 sd 0.190 Å), so under the current rules only the
5-bead unit would be built. The tutorial's frame C1 R2 R1 ranks 2nd of 56 triangles for the
8-bead set; no hinge is buildable there (some site always falls outside 4 beads).

## 7a4. Hinge and divide-and-conquer status (2026-12-08, M22)

Rule changes RC1 (hinge) and RC2 (divide and conquer) in `rule-changes.md`, with their justification,
test-set check and before/after tables; `uv run pytest` green (314 tests). AA references: our own
OPLS-AA (LigParGen) runs of NAPH and 2T, TIP3P, 200 ns, 2501 frames (MDPs and scripts in
`/local/pcardona/shaker_agent_work/strategies/aa/`); mappings from the paper's cgbuilder index files.
Iteration 1 built by script with the SKILL recipe's default choices, shipped MDPs, 200 ns:
- **NAPH:** first `vsite_frames` line = diagonal hinge with the central bead as site, the paper's
  construction. Every pair and the fold ✓, SASA 102.4 %, mean overlap 0.96.
- **2T:** dummies, bond, linking angles, torsion and exclusions as in the paper. The first test had a
  free mode (the other dummy swung out of each ring's plane: overlap 0.54); the per-fragment impropers
  of the paper's Construction 3 fixed it (RC2). Full data: torsion and impropers ✓, SASA 100.5 %,
  overlap 0.78; the linking angles stay too wide because their k is capped (250 vs ~1 450).
  Those builds have the RC2 terms. Without the impropers (RC4; 500 ns AA, 2026-12-16): overlap 0.54, the
  dummies swing out of plane and the torsion's angles reach 147°. **Current rule (RC5, the torsion with
  its own angles):** torsion ✓, its angles below 98°, SASA 100.9 %, overlap 0.80, bonded 19/15/7. The
  dummies still swing more out of plane than in AA (29° against 11°).
- **LTRP rebuilt with RC1:** fold ✓ but SC1-SC5 (its floppiest pair, a side of the frame) is now
  constrained (✗) and overlap 0.71 vs 0.73: the 7b-2 check fails, accepted by M23 (the paper's
  workflow is kept; `rule-changes.md`).
- **Coverage (geometry only, single LigParGen structures) of the paper's 21 virtual-site molecules:**
  15 get the paper's construction (14 bicyclic hinges incl. NAPH, and 2T), XNAPH probably (its
  structure is too non-planar for the strict cutoff; a relaxed one gives the paper's hinge). Not
  covered: TECE and CAFF (rings of more than 3 beads, O9), ANTH (sites outside every hinge, O10),
  NDMBI/TDMBI (bespoke constructions). The paper's Construction 3 (ring systems linked through an
  sp² carbon, example PMCD) has no model in the database, so this check doesn't cover it. A guard
  stops on dummies that don't fit divide and conquer (`rule-changes.md` RC3, O11).

Data: `/local/pcardona/shaker_agent_work/strategies/` (`NAPH/`, `2T/`, `geomcheck/coverage.json`),
`vsites/ltrp/build_v2/`, outside the repo.

**AA references extended to 500 ns (2026-12-09)**, to match the project's other references (500 ns,
200 ps per frame). The runs wrote a frame every 80 ps, so 200 ps can't be kept exactly; post-processed
every 160 ps (3126 frames; `DT=160 postprocess.sh`, folders `aa500/`, builds `iter1_500/`). Same
constructions and results as with 200 ns (`rule-changes.md`). New AA references: write every 200 ps
(or 40 ps) from the start.

## 7a5. Phase 2 status (2026-12-19)

All six steps of `phase2-plan.md` are done. `shaker/agent/` has six modules: `topology.py`, `tags.py`, `build.py`,
`constructions.py`, `policy.py` and `criteria.py`. `uv run pytest` is green (606 tests, 288 of them for
`shaker/agent`) and ruff is clean. Decisions taken along the way: M32–M37. The existing Shaker modules are
unchanged, except that the estimator also writes a proper dihedral's notes.

**Exit criterion, checked 2026-12-19:**
- **Every I, C, T and G row has a test.** These are the rows that `phase2-plan.md` assigns to a module
  (`rule-classification.md`). Checked by rule ID:
  - 14 rows were covered by tests that didn't name them: R01, R04, R09, R12, R14, R15, R23, R27, R29, R37, R39, S01,
    S04 and S05. Those tests now name them, as the others do.
  - Left to later phases: R06, R26, R38, X06 (choice) and X09 (choice) go to the prompts; S13 is replaced by
    rewriting the itp; S14 is for notebooks only.
- **Every gate and criterion has a test.** G1–G3 and C1–C5 have one test each, each with a missing-data case that
  must give `unknown`.
- **Every outcome label has a test, except `failed`.** `accepted`, `accepted_with_caveats`, `not_acceptable`,
  `needs_mapping` and `needs_review` have one each. `failed` and oscillation (P6) are left to the orchestrator
  (Phase 3), as step 5 decided. *Since then (2026-12-19):* oscillation became a policy rule instead (M42, rule S16).
- **Known itps.** The test suite writes the BasicParam estimator itp, the NAPH hinge and 2T again, term by term.
  Checked once outside the suite:
  - NAPH, 2T and LTRP built from their AA data match the runs line by line (constraint lengths to 0.001 nm);
  - the iteration-1 topologies of 1MNA, GPC and TPP come out of the policy as in the fixture runs;
  - `gmx grompp` accepts the written files.

Exit criterion met.

**Phase 0 on the agent's rules.** Since step 6, the Phase 0 harness takes its tags, policy, C3 and G1 from
`shaker/agent`. The `later` snapshots were rebuilt by the agent and run again for 200 ns. A fresh run of the three
models (2026-12-18, `evals/phase0/results/2026-12-18_phase2_rerun.md`) gave Opus 250/250, qwen4 246/250 and gpt-oss
230/250. D2 tagged, D3 tagged and D3 objections are 100 % for all three, apart from one gpt-oss D3 objection answer.
After a wording fix in the raw D2 prompt, raw D2 reached 24/30 for gpt-oss and 29/30 for qwen4.

**Still open, none of it blocking Phase 3:**
- O9–O12;
- type 10 triggered by the CG angle distribution (M18 candidate);
- the `multimodal` hints of the Phase 0 fixtures, which come from the old peak detector.

Next: Phase 3, orchestrator and RulesDecider.

## 7b. Evaluation protocol and over-fitting guard

**Sets** (without virtual sites until M21; virtual-site molecules added 2026-12-08):
- *Test set:* 1MNA (rigid aromatic + amide, constraints), GPC (flexible
  charged chain), TPP (ring + charged chain, impropers and propers). Used
  during development, in Phase 0 fixtures and in Phases 3–4. Virtual sites
  (M21): **LTRP** (7 beads; two 3-bead rings sharing a vertex form one
  5-bead unit, `borderline`; a flexible charged backbone of 2 beads).
  Constructions (M22): **NAPH** (5 beads, the paper's hinge) and **2T**
  (8 beads with 2 dummies, divide and conquer); their AA data are our own
  OPLS-AA (LigParGen) runs, and the paper's itps are comparison points.
- *Hold-out set (fixed 2026-12-04, M8):* **SPER** (5 beads, long linear
  flexible charged chain), **CIT** (5 beads, branched, Y-shaped), **GSH**
  (6 beads, branched tripeptide, many dihedrals in its reference). Chosen from
  bead/term counts and chemistry only; their AA data, mapped distributions and
  reference parameters have not been inspected and must not be until Phase 5
  or a rule-change check (below). Nobody tunes rules or prompts on them.
  Virtual sites (M28, 2026-12-16): **FMN** (13 beads; 8-bead rigid core, flexible
  charged tail), under the same rules. Its relatives RBF, DRBF, DFMN, FAD and
  DFAD share the core and stay out of development too.
- *Few-shot source:* a third, separate set for prompt examples (5.4).

**Score = the skill's own criteria, not similarity to the reference itp (M4):**
the outcome label (6b), C1 in all replicates, SASA % vs AA, C3 counts, mean
OC, iterations used, model calls and wall time. The reference itp's metrics
(4b table) are reported as context only. No metric rewards matching the
reference's term list, constraint choices or k values. Deviations from the
references on the k > 25 000 rule or on unstated conventions are expected and
not penalised.

**Expected results under the current rules** (to catch harness bugs, not
targets): TPP should pass C1 with the new type-10 rule; 1MNA can end at best
`accepted_with_caveats` (mapped SASA already 5.6 % off, angle cap below the
reference's k); GPC sits near the 5 % SASA boundary, so its label may depend
on noise.

**Over-fitting guard for rule and prompt changes:**
1. A rule change needs a general justification (physics, stability, Martini
   literature, a failure mode seen on more than one molecule). "Moves 1MNA
   closer to its reference" is not one.
2. Every rule or prompt change is rerun on the whole test set: no outcome may
   get worse (within noise, P11).
3. Before Phase 5, and after any rule change that affects stage choices, run
   the hold-out set once. A change that helps the test set but hurts the
   hold-out is reverted.
4. Log each change with its justification and before/after table in
   `plans/rule-changes.md`.

## 8. Likely pitfalls

**Model interaction**
- P1 *Schema drift* (observed): renamed fields, copied result keys. → jsonschema validation, error messages listing expected keys, identical key names in results and arguments, IDs instead of free strings.
- P2 *Ollama server-side tool-call parse failures* (observed HTTP 500). → bounded retry; fall back to json_schema mode for that decision.
- P3 *Silent context truncation*: Ollama truncates the prompt if it exceeds `num_ctx`, without an error. → always set `num_ctx`; compare returned `prompt_eval_count` with the expected token count; keep digests small.
- P4 *Semantically invalid but well-formed output* (observed: same ID in both lists), and *json_schema replies that break the schema* (2/17). → schemas that make contradictions impossible + semantic validator + bounded re-ask.
- P5 *Narrated success*: the model says "SASA is within 5 %" without data. → reports and outcome labels are produced only from computed data; model text goes to clearly labelled "rationale" fields.
- P6 *Oscillation / looping*: shifting r0 back and forth, re-adding a removed term. → a policy rule (M42, rule S16): a term's reference or k may change direction once, a removed term isn't added again, and a term whose last two refinements had no effect isn't refined again (M46); a failing term left with no move ends the run through M39.
- P7 *gpt-oss/harmony specifics*: reasoning cannot be fully disabled; `reasoning_effort` must go through LiteLLM's translation; previous-turn reasoning handling is template-dependent. → pin Ollama/LiteLLM versions in the eval record; test `low/medium/high` effort in Phase 0 (high may be worth it at D3, given ~5 s per call).
- P8 *Nondeterminism*: identical prompts give different decisions. → seed where supported, N-sample evaluation, record everything; optional self-consistency (majority of 3) at D1/D2, which are cheap.

**Shaker / execution**
- P9 *cwd and global state*: `runSim` deletes files by glob in cwd; `plot_sasa_dir` and `prepare_setup_water` are cwd-relative; `set_options` is global. → S5/S9, one project per process. S5 done: `runSim`/`prepare_setup_water` take `run_dir` and never use the cwd when it is given; `run_SASA`/`plot_sasa_dir` already take `dir_out`/`root`.
- P10 *Resource contention* (measured 2026-11-25, GROMACS 2023.5, H200, 639 particles): one run on the GPU 20.8k ns/day with `runSim`'s default `-nt 8`, 26.3k with `-nt 1`; CPU-only 22-24k with 1-6 threads, except 19.8k at 2 and 14.9k at 8 (single short benchmarks, noisy). Six concurrent runs: 1.28k each on the shared GPU (also with Ollama unloaded), 16-19k each on CPU with `-nt 4` and separate cores. 65 % of the default run is GPU launch overhead. → never share the GPU between small runs; run replicates on separate CPU cores; make `-nt`/pinning a harness profile. Ollama's effect on a running simulation was not measured. `runSim`'s default `-pin on -nt 8` has no `-pinoffset`, so every run pins to the same 8 cores: seen 2026-12-08, a CG run on cores 0–7 next to an AA run pinned at offset 0, both slowed. Parallel replicates need distinct offsets (`minOPT`/`relOPT`/`prodOPT`).

**Science**
- P11 *Metric noise vs thresholds*: block sd of mean OC at 200 ns is 0.0015-0.005 (s.e. of a whole run ~0.001-0.002), so the 0.01 plateau test is usable. Single terms: block sd mostly 0.005-0.02, up to 0.03 for broad torsions. At 10 ns it is not usable. → fixed margins near the limits (M33); no per-term uncertainties in `compare_bonded`.
- P12 *Many valid answers*: matching the human itp term by term is the wrong metric. → evaluate on emergent observables and stability; gold answers in Phase 0 are acceptance sets, not single answers.
- P13 *Over-parameterization*: models like adding terms; redundant angles/dihedrals cause instability. → policy forbids redundancy (same-DOF and constraint-network checks); the D3 prompt asks for one logical group per iteration, as guidance rather than a hard limit (R06 is judgement, `rule-classification.md`), and the journal flags iterations that changed more.
- P14 *Out-of-scope inputs*: bad mapping (SASA ✗ at mapping stage), rigid fused units, strongly multimodal molecules, PBC-broken trajectories (`measure_bonded_terms` has no PBC handling). → detect early, stop with `needs_review` and a specific reason.
- P15 *Smoke runs passing as validation*: → run profile recorded in metrics; stop criteria require the production profile.

**Packaging**
- P16 `litellm-core` vs `litellm` both providing the `litellm` namespace; heavy transitive deps; `uv sync` with/without `--extra agent` changes the env (observed: `uv run --extra agent` reinstalled a package). → document; CI matrix for both installs.

## 9. Model choice

Target hardware here: 1× H200 (141 GB). gpt-oss:120b (MXFP4, 65 GB, ~5B
active, 128k context, Apache-2.0, native tool and reasoning training) is a
sensible **baseline**. It was fast (~1.5–2 s per call), ordered actions
correctly and fixed its own schema errors. Public multi-turn tool benchmarks
place it below the best open models, e.g. τ²-bench ≈ 66 % vs ≈ 77 % for
GLM-4.6 (see sources). The probes above do not test that difference. GLM-4.6 has been retired it is suggested to consider other alternatives.

Candidates to run through the Phase 0 harness (verify current Ollama tags and
quantizations before pulling; downloads are large and affect shared disk/GPU):

| model | why | fits 141 GB? |
|---|---|---|
| **Qwen3.5-122B-A10B** (or Qwen3-235B-A22B at ≤Q3) | Qwen3 line is the most consistently recommended open family for function calling; 2× gpt-oss active params | yes at Q4 (~75 GB); 235B only at aggressive quant |
| **GLM-4.5-Air** (106B-A12B) | GLM family leads open τ²-bench results; Air is the size that fits | yes at Q4 (~70 GB) |
| **Qwen3-30B-A3B / Qwen3-Coder-30B-A3B** | fast; shows whether the decision-point design works with a smaller model | yes, easily |
| gpt-oss:20b, Gemma-4-26B-A4B | small reference points (optional) | yes |
| GLM-4.6 / Qwen3-Coder-480B / DeepSeek / Kimi K2 | strongest open models, but don't fit at sane quantization on one H200; reachable via cloud endpoints (then the consent gate applies) | no |

Recommendation: keep gpt-oss:120b as the default target, but treat model
choice as an empirical Phase 0 output. The interaction design (decision
points, IDs, code-side calculation, validation) is likely to matter more than
the model; the probes already show a 0/4 → 5/5 swing from validation alone.
None of these models knows the Martini 3 bonded rules reliably. The rules
must come from prompts and policy code regardless of model.

## 10. Open questions for the maintainers

Answered: M1–M5 (2026-12-03), M6–M11 (2026-12-04), M12 (2026-12-05), M13–M18 (2026-12-07; O2 → M15, O3 → M17, O4 → M16), M19–M22 (2026-12-08), M23–M24 (2026-12-15), M25–M31 (2026-12-16; O1 → M26, O5 → M27, O6 → M28, O7 → M29, O8 → M30).

Open (O9–O10 raised by M22, 2026-12-08; O11–O12 by M22, 2026-12-15):

| # | question | where it came from |
|---|---|---|
| O9 | **Fused units mapped with rings of more than 3 beads.** `rigid_units` joins only 3-bead rings, so a fused system whose mapping gives 4- or 5-bead rings is missed or cut: TECE's outer rings are 4-bead rings (only its 5 inner beads form a unit), CAFF has a 5-bead and a 3-bead ring (no unit), NDMBI/TDMBI's imidazoline is a 4-bead ring. The paper builds all of them as hinges. Join bead rings of any size that share a bead and judge them by the same sd thresholds (a flexible group still fails)? No test-set molecule changes (single rings only); needs the 7b check. | M22 coverage check (7a4). |
| O10 | **Hinge with sites outside its four beads.** `generate_virtual_sitesN` builds a site only inside the frame, so a unit with beads beyond every four (ANTH's end beads, CAFF's oxygens) gets no buildable hinge, and the rules fall back to the rigid triangle the paper discourages. The paper builds such sites with `virtual_sites2`/`virtual_sites3` on the hinge. Let a hinge build an outside site with `virtual_sites3` from the frame triangle that reconstructs it best, with `vsite_frames` scoring it? Adds code to `vsites.py` (generator and scorer, with tests). | M22 coverage check (7a4). |
| O11 | **Ring systems linked through an sp² carbon (the paper's Construction 3, "molecular turn").** Not built. M22 named NAPH and 2T, and the paper's example (PMCD) is not in the released database (no files in M3-Small-Molecules; of its 21 virtual-site models only 2T has dummies), so there is no published mapping or topology to test against. The rotation axis runs through one ring system's centre and the linking carbon, so divide and conquer (a bond between the two centres) would put it in the wrong place. A guard now stops before bonded work when a dummy isn't at the centre of one fragment (RC3); in Phase 2 it becomes a G2 condition (`needs_review`). Implement the construction? It needs a rules section (three dummies: the two centres and one on the linking carbon, built with `virtual_sites3` from beads of its ring system; a bond between the first centre and the linker dummy; an angle over the three dummies; the torsion dihedral on that bond; two impropers); survey support for the linker dummy; our own mapping of PMCD or a similar molecule with a 500 ns AA reference; and the 7b check. Worth it if such molecules (e.g. organic electronics) are in scope. | Alessandri 2022, Construction 3; RC3. |
| O12 | **Dummy at the centre of a fused unit of more than 4 beads.** The survey takes a dummy's frame to be every bead it shares atoms with, so a dummy at the centre of a fused fragment (divide and conquer with a fused unit, e.g. a naphthalene linked to a thiophene) gets all the unit's beads as its frame. With more than 4, `generate_virtual_sitesN` refuses it (at most 4 frame beads), so iteration 1 stops with an error: no wrong model, but no model either. The RC3 guard lets it through, since the frame is exactly one fragment. No database molecule has one (only 2T has dummies), so there is no test case or reference. Build such a dummy from the unit's hinge frame (its four frame beads, which are real particles) with `generate_virtual_sitesN` and the usual reconstruction check? It changes the rules and the SKILL step only, not Shaker; it needs a test molecule (mapping and AA reference) and the 7b check. | RC3 follow-up. |

## Sources

- [gpt-oss-120b & gpt-oss-20b model card (arXiv 2508.10925)](https://arxiv.org/pdf/2508.10925)
- [τ²-bench leaderboard (modelgrep)](https://modelgrep.com/benchmarks/tau2-bench)
- [τ²-bench rankings (tokencost)](https://tokencost.app/rankings/tau2)
- [GLM-4.6 vs gpt-oss-120b (SiliconFlow)](https://www.siliconflow.com/models/compare/glm-4-6-vs-gpt-oss-120b)
- [Open-weight function calling and tool use 2026 (presenc.ai)](https://presenc.ai/research/open-weight-function-calling-tool-use-2026)
- [Local Agent Bench: 21 open-weight models on tool calling](https://mikeveerman.be/blog/github-2026-02-06-tool-calling-benchmark/)
- [Ollama tool-calling models (localaimaster)](https://localaimaster.com/blog/best-ollama-models-tool-calling)
