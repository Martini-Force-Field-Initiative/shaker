# Phase 3 plan: orchestrator and RulesDecider

Written 2026-12-19; decisions E–J taken the same day. Context: `shaker-agent-roadmap.md` sections 6, 6b, 7 and
7b, and section 7a5 (Phase 2 status); the workflow it automates: `agentic_automation/SKILL.md`; the building blocks:
`phase2-plan.md`.

## What Phase 3 delivers

A whole parameterization run unattended, from the user's inputs to an outcome label, with no language model. It
covers the six steps of SKILL.md:
- mapping and the mapping SASA gate;
- the survey, the rigid units and iteration 1;
- each iteration's run and comparison;
- the decisions D1–D4 and the policy check of every step;
- the stop criteria, the final reruns and the label.

At every decision point, a **RulesDecider** applies the rules mechanically: the baseline that Phase 4's language
model has to match or beat (roadmap 1.6).

Three things come with it:
- **a parameterization folder** (`Parameterization`) that can be resumed after an interruption, with every event
  in a journal;
- **run profiles:** smoke, dev and production;
- **the parts of 6b left over from Phase 2:** the `failed` label and the objection flow (M13). Oscillation (P6)
  became a policy rule, S16 (H).

Phase 3 calls the structured APIs of Shaker (S1–S9) and the Phase 2 modules. It changes Shaker twice: `runSim`
keeps crashed runs (E), and `gmx_loc` means the same in every function (a bug fix, below).

## Inputs

The same as a Shaker notebook:
- the AA structure and trajectory;
- the residue name;
- the mapping, as a Shaker mapping dict with bead types (S01: the user's, never changed).

Options:
- the profile (I);
- for `smoke` and `dev`, the cores the parameterization may use;
- mdrun options, to replace the profile's defaults;
- `force_mapping` (M11).

The input files are read only. The parameterization folder keeps their paths and sha256, and a copy of the mapping.

For the test molecules, a small script outside the package builds the inputs: for 1MNA, GPC, TPP and LTRP from
`tutorials/param_examples` (the AA files, the `.map` file, and the bead types of the database itp), for NAPH and 2T
from our own AA runs and their mappings. Only the types are taken from an itp; its bonded terms are not used (M4,
M14).

## Parameterization folder

```text
<folder>/
  parameterization.json  inputs (paths, sha256), resname, profile, cores, mdrun options, hardware (CPU model,
                         cores, GPU), versions (Shaker commit, GROMACS, Python)
  state.json             stage, every iteration's topology, open objections, outcome; versioned schema
  journal.jsonl          one line per event (below)
  mapping.json
  lock                   pid and host of the running process; a second process refuses to start
  aa/                    cg_mapped.gro/.xtc, SASA/AA and SASA/CG_Mapped, average structures for the constructions
  cg/                    runSim's run_dir: memion_2.gro, topol.top, initial_CG.itp, iter_*/ (run.json,
                         metrics.json), failed_*/ (run.json, itp, logs; E)
  replicates/r1…         one run_dir per rerun of the final itp
  summary.json           written when the run ends (below)
```

- **Iteration history.** Each iteration's scores live only in its `iter_*` folder, as now (M20). No folder is ever
  pruned.
- **State.** `state.json` keeps what `iteration_history` doesn't hold:
  - the topology of every iteration (only the last one can be replaced, before it runs);
  - the open objections and the outcome;
  - the targets of the candidates added after the survey, in order: the terms the constructions measure, and the
    alternatives of M43. Candidate IDs are numbered in the order of measuring, and topologies, decisions and
    objections refer to them (*added 2026-12-19, final check before step 4*);
  - the stage, and the number of journal lines it covers.
  - *Added in step 4:* the gates' results, the topology before any action (`start`), the run folders that have a
    water box, each iteration's run folder and status (and whether it passed C1–C5 in its own run, and the rerun
    that crashed, if one did), the step that made each topology, the sets of reruns, the iteration whose D4 is
    answered, and the wall time so far.

  The decisions themselves are in the journal.

  It is written atomically (temporary file, then rename) after each completed step.
- **Journal.** One line per event:
  - a stage reached;
  - each decision, with the decider, its input in short, its output, the policy verdict and any re-ask;
  - each change applied, as the `Change` records of `apply_step`;
  - each run started and finished, with the itp hash, profile, mdrun options, wall time and result;
  - each analysis summary, criteria and outcome;
  - each error and retry.
- **AA measurements.** They are not stored: they are deterministic, so a resume measures them again from the
  hash-checked inputs: the survey's targets, then the added ones in their order, so every candidate gets its ID
  back.
- **Every run is compared on every candidate.** A candidate added after runs exist (an alternative, M43) is
  measured in AA and in every finished run so far, whose trajectories are kept, not only in the last one. C3 judges
  every candidate (M37; an alternative once the topology has a term on it, M47), and C2 checks C1, C3 and C4 on every earlier run, so a run without the new candidate would
  turn `unknown` and move the point where they first held. These extra comparisons aren't in the runs'
  `metrics.json`, so a resume measures them again (*added 2026-12-19, final check before step 4*).
- **Nothing is overwritten.** Creating a parameterization in a folder that isn't empty is an error;
  resuming it is a separate call.
- **Summary.** `summary.json`: the label, its message, caveats and notes, the checks, the profile, the number of
  iterations, one row per iteration, the reruns, the terms still failing with why each alternative was rejected
  (S11), the objections, the number of decisions and re-asks, and the wall time. It is written before the outcome
  goes into `state.json`, so a parameterization with an outcome always has it.
  - **Which itp** (*decided 2026-12-19, user decision*): the itp of the last run, and also the last itp that passed
    C1–C5 in its own run when that is a different one. They differ when the reruns of a passing itp crashed and
    what followed didn't pass. *Changed 2026-12-20 (M51, `phase4-plan.md` U):* `itp_to_use` names the itp to
    use, the last stable one unless an earlier stable one is clearly better; it replaces `last_stable_itp` (K).


## The run, stage by stage

| stage | what happens | Shaker / agent call | stops with |
|---|---|---|---|
| map | AA mapped to CG; SASA of AA and of the mapped model | `map_aa2cg`, `run_SASA`, `sasa_summary` | G1 → `needs_mapping` (unless `force_mapping`) |
| survey | neighbours, rings, dummies; rigid units; inputs whole | `bead_neighbours`, `rigid_units`, `check_inputs`, `check_units` | G2, G3 → `needs_review` |
| measure AA | every target of the survey on the mapped trajectory | `targets`, `measure_bonded_terms`, `Candidates` | |
| iteration 1 | units and divide and conquer built, then D1 | `start_topology`, D1, `Policy.check`, `apply_step` | |
| run | itp written from the topology and hashed; water box once; `runSim` with the profile's mdrun options | `Topology.write`, `prepare_setup_water`, `runSim(run_dir=cg/)` | technical failure → `failed` |
| analyse | CG measured on the same targets; comparison with the previous run; SASA; overlap; history entry | `measure_bonded_terms`, `compare_bonded`, `run_SASA`, `assess_overlap_matrix`, `record_iteration` | |
| judge | C1–C5, outcome | `criteria`, `outcome` | a label, or go on |
| decide | iteration 2: D2; from 3: D3 (with objection resolutions); then D4 | decider, `Policy.check`, `apply_step` | |
| reruns | the final itp N times (M10); in `dev`, side by side on separate cores (I) | `runSim` per `replicates/r*` | |

After "decide", the loop goes back to "run".

- **The itp is checked against its topology.** Every run starts from an itp written from the topology, never from
  a file that happens to exist (4b). The run's `itp_sha256` must equal the hash of the written itp.
- **Re-asks.** A decision the policy rejects is re-asked once with the reasons, as in Phase 0. For the
  RulesDecider a rejection is a bug, so it ends the run with `failed` and the reasons in the journal.

## Decisions

**E. How a crashed run is recorded.** Today `runSim` raises on a crash and keeps nothing. It writes no `iter_*`
folder and no `run.json`, and the next call's cleanup deletes the crash's logs and crash files. Three things need the
crash as a failed run, not as an error: C1, the `set_type10` repair, and a manual user's history.
*Decided 2026-12-19 (user decision):* `runSim` keeps crashed runs, in their own folders.
- **Kept:** when mdrun fails (a crash, a fatal error, or a hang that `runSim` kills), `runSim` saves
  `failed_<N>_<stamp>/` in the run folder before it raises. So it does when the `grompp` of relaxation or
  production fails (*added 2026-12-19, user decision*, after the step 2 smoke run): a run that blows up often ends
  its mdrun with exit status 0, crash files and coordinates that aren't numbers, and the next `grompp` fails on
  them. The folder holds:
  - a `run.json` with `ok: false`, the stages so far, and the failed stage with its reason, which ends with the
    first line of GROMACS's fatal error;
  - the itp the run used;
  - the stage logs and the crash files, but not the partial trajectory.

  `N` continues the iteration numbers, so the folders read in order: `iter_0`, `iter_1`, `failed_2`, `iter_3`.
- **Raised as now:** the error is raised exactly as before. The message and `runSim.status` also name the folder.
  A notebook still stops before its analysis cells reach a trajectory that doesn't exist.
- **In the history:**
  - `iteration_history` lists failed runs in order, with `run` and no metrics, and the history table shows them as a
    crashed row.
  - `list_iterations`, `record_iteration` and the tutorial's "previous iteration = `iters[-2]`" cell see only
    `iter_*` folders, which always hold a trajectory, so they don't change.
- **Not kept:** nothing is saved for minimization's `grompp` error, which comes from the inputs and reproduces on
  rerun, nor for the trajectory cleanup or Ctrl-C. A missing `memion_2.gro`, `topol.top` or MDP file raises before
  anything is deleted.
- **The orchestrator:**
  - **a `failed_*` folder means a crashed iteration.** The orchestrator reads it from `iteration_history` like any
    other iteration. It counts towards the 10 iterations, C1 fails, and D3 may repair with `set_type10`. The next
    iteration's C5 is `unknown`, since the crash has no overlap to compare with, so the plateau is measured one
    iteration later.
  - **No folder means a technical failure,** retried once and then `failed`.

  The crash is on disk before the orchestrator does anything else, so a resume can't run it again and lose it.
- **Documented:** in `shaker_reference.md` and SKILL.md step 4, with tests in `tests/`. Apart from the
  `gmx_loc` fix (see Files), it is the only Shaker change in Phase 3.
**F. When nothing is left to change.** The decider can propose no change after a run. That happens, for example,
when C1–C4 pass but C5 doesn't yet, because the last change still gained more than 0.01. Running the same itp again
would only repeat the result.
- **Nothing fails** (*decided 2026-12-19, M38*): the plateau counts as reached. The orchestrator calls `outcome`
  with `changes_left=False`, so C5 passes and the final reruns follow. No extra run of the same itp. Done in
  `criteria.py`.
- **A criterion still fails, but no allowed change is left that could fix it** (*decided 2026-12-19, M39*): end with
  `not_acceptable` at once, rather than running on to iteration 10. It is the label iteration 10 would give (S12),
  and a new stop condition in rule S10. Done in `criteria.py`: `outcome` with `changes_left=False` gives it.
  - **Checked in code, not on the decider's word** (*amended 2026-12-19, user decision, M43*). The orchestrator
    passes `changes_left=False` only when no failing term, none of its alternatives (S11) and no S08 term has an
    allowed action in the skill's fix order, the order the RulesDecider uses (R38: the missing term, `shift_ref`
    for a mean offset, `scale_k` for a width that's off), and every alternative is measured: one that isn't a
    candidate yet is measured in AA and in every finished run (`Candidates.add`) before D3 is asked. Code writes why each
    alternative was rejected (the policy's finding against its action, or that the run reproduces it), for the
    report and for `Policy.unfixable`. The fix order, not everything `Policy.allowed` lists, is the measure: a
    `scale_k` on a term the run reproduces, or on a term whose mean is off, is accepted but isn't a fix, and
    counting it would leave the RulesDecider proposing nothing while the check sees a change left. The check is the
    RulesDecider's own D3 code, so the two can't disagree. A decider that proposes no change while something is
    left gets the list and is re-asked.
  - **The same holds for the other criteria:** a crash or LINCS warnings with no `set_type10` repair, C4 below 0.50,
    or SASA beyond 10 % with no allowed change left.
  - **A rerun that crashes** (*decided 2026-12-19, user decision*). When C1–C5 pass, the final itp is rerun; a
    rerun that crashes or has LINCS warnings counts as the last run's stability, so D3 can repair it with
    `set_type10` (G: on every type-1 angle a dihedral runs through, outside a rigid unit). The repaired itp is a new
    iteration, and the reruns start over once C1–C5 pass again. With no such angle, nothing can repair it and the
    run ends `not_acceptable` at once (M39). The rules' other remedy, another quadruplet for the dihedral, needs
    `remove_term`, which the RulesDecider never uses; a language model may. Done in step 4.
  - **The report** names what fails, what was tried (from the journal) and why each alternative was rejected.
  - **A borderline torsion as the last change** (*decided 2026-12-19, user decision, M44*). R24 allows its proper
    from iteration 4; at iteration 3 too when nothing else is left, so the run doesn't end one iteration before the
    change is allowed.
  - **The next stage early** (*decided 2026-12-19, user decision, M45*; M44 is one case of it). When nothing is
    left at an iteration's stage, the next stage's changes are allowed at once: at iteration 2 (an empty
    iteration-2 set) iteration 3's, at iteration 3 the borderline torsions of iteration 4, and at iteration 2 with
    nothing at iteration 3's stage either, iteration 4's. A repair after an unstable run follows iteration 3's
    rules. The orchestrator asks the RulesDecider's D3 code at the iteration's own stage first, then at the next,
    up to stage 4; "no change left" means none at any of them. *Done in step 4:* `Policy(stage=…)`, whose rules
    for what can enter (R05, R24, R28, R32, R02, S06, S07) follow the stage, while S10 counts iterations. In SKILL.md step 3 and rule R05 (`rule-changes.md` RC20).
- **SASA within 10 % with no allowed change left** (*decided 2026-12-19, M41*): C2 counts it as justified once C1,
  C3 and C4 have held, so it doesn't end the run under case 2; it is a caveat. Done in `criteria.py`.
- **Angles inside a triangle of three constraints** (*decided 2026-12-19, M40*) don't count in C3, as M32 for built
  units. Without it 1MNA could never pass C3: its ring angles are ✗ and `mean-off` in every run and nothing allowed
  can change them, so case 2 would end it `not_acceptable`. Done in `criteria.py`.

**G. How many fixes per iteration.** "One logical group at a time" (R06) is judgement, so it can't be applied
mechanically. One term per iteration is too slow: D3 has iterations 3–10, eight steps, and TPP's later run alone has
more than ten actions to take. Everything in one step mixes fixes that interact.
*Decided 2026-12-19 (user decision):* one kind of fix per step, the skill's fix order (R38) applied across the
molecule. R06 itself counts "one kind of fix applied together" as a logical group.
- **Repairs first.** After a crash or LINCS warnings, the step is the repair alone: `set_type10` on every angle it
  applies to.
- **Then additions, then refinements.** The failing terms choose the kind. If the first allowed action of any of
  them adds a term (the term itself, a dihedral's missing angles, a spanning angle, a 1-3 bond, an exclusion), the
  step holds only additions, all of them. Otherwise it holds every `shift_ref` and `scale_k`, computed from a run
  that already has all the terms.
- **S08 terms join a step of the same kind,** and choose the kind only when no term fails. So every step acts on
  a failing term while one can be acted on, as the Phase 0 scorer requires.
- **Within a step:** failing terms before S08 terms, worst OC first, ties by id. Each action is kept only if the
  policy still passes the whole step, as some rules judge only the step as a whole (R10, R11, R20, R22, R41). An
  action that is dropped is tried again in the next step.

Why: in TPP's later run, 4 of the 5 1-3 bonds to add span an angle that a single step would also shift or scale
(P09 and A05, P15 and A06, P24 and A08, P27 and A09). The angle's new value would come from a run without the bond,
and the next run couldn't tell which change helped. On the later runs this gives TPP a step of additions (the five
1-3 bonds, A02, and proper dihedrals on D01, D02 and D03; the policy accepts all nine together) and then
refinements. 1MNA and GPC start with refinements; 1MNA's D02 proper waits until no term fails. It costs about one
more iteration when there are additions to make.

**H. Oscillation (P6).**
*Decided 2026-12-19 (M42):* a policy rule, not a label: rule S16, in SKILL.md step 5. Done in `policy.py`.
- **A term's reference or k may change direction once.** The `shift_ref` or `scale_k` that would take it back a
  second time is refused: up and then down is allowed, up again isn't. Moves count from the term's last values from
  AA (added, or estimated again when its type changed).
- **A removed term isn't added again** in a later step. Replacing it within one step (remove and add) stays allowed.
- **Computed from the stored topologies** of the runs, so the journal isn't needed.
- **The label follows from F.** A failing term with no move left falls under M39, and the report says it
  oscillated; a passing term is left as it is. A decider that proposes the move gets the policy's reason and is
  re-asked, like any rejection.

Why: the likeliest cause is noise, not a decider undoing its own work. Near the target σ_CG/σ_AA is about 1 and its
sign is set by the run (TPP's A03: k 58.7 → 59.3), and D3 now refines the S08 ⚠ terms. Ending the run with
`needs_review` would throw away a run that could be accepted over a 1 % up-down-up on a term that passes C3.

*Added 2026-12-19 (M46), after the step 5 run:* **a refinement that had no effect isn't repeated.** A `shift_ref` or
`scale_k` is refused on a term whose last two refinements each moved its OC by less than 0.02 (to 3 decimals),
counted like the moves above; one whose run has no OC for the term doesn't count as without effect. Finding S16 in
`policy.py`; SKILL.md step 5 and rule-classification S16 (`rule-changes.md` RC21). On the 1MNA smoke run it refuses A11–A13 after run 9, and the run ends there with nothing left (F)
instead of at the limit.

**I. Profiles and cores.**
*Decided 2026-12-19 (user decision):* `smoke` and `dev` are for developing and evaluating the agent; `production` is
for end users, whose machines won't be like ours.

| profile | for | runs | reruns of the final itp | can be accepted |
|---|---|---|---|---|
| smoke | development: plumbing checks (step 5) | shipped MDPs, production cut to 10 ns with mdrun's `-nsteps 500000` | none | never: C1 reads the override from the mdrun log and is `unknown` below 200 ns (P15) |
| dev | development: evaluation and the exit (step 6) | shipped MDPs, 200 ns | 3 (M10) | yes |
| production | end users | shipped MDPs, 200 ns | 1 | yes, with the report note of M10 |

- **No reruns in smoke.** Reruns start only once C1–C5 pass, which never happens in smoke. The rerun path is tested
  with the fake runner (step 4) and for real in the exit.
- **Where runs go:**

  | | development (`smoke`, `dev`) | end users (`production`) |
  |---|---|---|
  | runs at once | several: the reruns, and several molecules | one: iterations run one after another, the decider is called between runs, one rerun |
  | default mdrun options | `-ntmpi 1 -nt 4 -nb cpu -pin on -pinoffset <n>`, each run at its own offset inside the core set the caller gives the parameterization | `-ntmpi 1 -nt 4 -nb cpu`, no pinning, so a run can't clash with programs pinned to the first cores |
  | override | the caller's own mdrun options | the caller's own mdrun options |

  Several molecules at once need separate core sets. The exit's six molecules in `dev` run at most 18 simulations
  at once, 72 cores.
- **Why 4 CPU threads, on any machine.** Our systems are small (a few hundred to a few thousand particles), so
  GROMACS gains little from more than a few threads, and on a GPU much of the time goes to launch overhead. On our
  machine (P10: 2 × 64 cores, 256 hardware threads, one H200; 639 particles) one run alone gets 22–24k ns/day on
  1–6 CPU threads, 15k on 8, and 21–26k on the GPU, so the GPU gains nothing. Six runs sharing the GPU got 1.28k
  each; six on separate CPU cores got 16–19k each. A CPU run also never competes with Phase 4's local model, which
  runs on the GPU. A user with a big machine or a GPU can pass their own options, as `runSim` already allows.
- **Run times here:** a 200 ns production takes 12–13 min alone and 15–18 min with six side by side, plus 1–2 min for
  the 10 ns relaxation. A `dev` parameterization of up to 10 iterations takes about 3–3.5 h plus analysis, then about 20 min
  for its reruns; a smoke iteration about 3 min. Other machines will differ: wall time is recorded, not limited.
- **Recorded:** `parameterization.json` keeps the CPU model, the core count, the GPU and the mdrun options, so results from
  different machines can be compared.
- **To check in the smoke run (step 5):** how `-pinoffset` maps to physical cores here (logical CPUs 0–127 are one
  per physical core and 128–255 their second threads, but GROMACS counts offsets in its own order; the mdrun log
  prints the pinning), and the speed with more than six runs at once, which wasn't measured. Keep a parameterization's runs on
  one NUMA node.
  *Checked 2026-12-19 (step 2 smoke run):* GROMACS lists the cores as `[0 128] [1 129] …`, so a run from CPU c takes
  `-pinoffset 2c`; with the stride it picks (2), its four threads ran only on CPUs c to c+3, one per physical core.
  Two runs side by side took 134–140 s against 102–108 s alone (smoke profile). More than six at once: still to
  measure.
- **End-user defaults get a second look in Phase 6** (CLI and packaging), once the agent runs on other machines.
  `runSim`'s own default for manual users, `-pin on -nt 8` without an offset, has the same clash problem (P10) and
  stays as it is in Phase 3.

**J. Which molecules the exit is scored on.**
*Decided 2026-12-19 (user decision):* all six molecules of the 7b test set: 1MNA, GPC, TPP, LTRP (virtual sites),
NAPH (the hinge) and 2T (divide and conquer). The hold-outs (SPER, CIT, GSH, FMN) are not run before Phase 5.
- **Why all six.** The scores are the baseline that Phase 4's language model must match or beat, and the Phase 4 exit
  compares on the whole test set. Without NAPH and 2T it would have no baseline for them. 2T is the only
  divide-and-conquer molecule and has decisions to make after iteration 1. NAPH has little to decide (its five beads
  are one rigid unit; only the hinge's improper can be refined), but it checks the construction path end to end.
- **The roadmap's Phase 3 exit** named only 1MNA, GPC and TPP, written before the other three joined the test set
  (M21, M22); it now names all six.
- **A score isn't an acceptance.** A `not_acceptable` label is a valid result; the exit needs the runs done and
  documented. From the existing runs, 1MNA and GPC may end `accepted_with_caveats` (SASA within 10 %, M41), TPP
  likely `not_acceptable` (8 failing pairs with no allowed action and no alternative, M39), NAPH accepted quickly; LTRP and 2T are open.
  These come from snapshots, not RulesDecider runs.
- **Cost:** the six side by side in `dev`, at most 18 simulations at once (72 cores), about 3.5–4 h.

**K. A crash that nothing repairs.**
*Decided 2026-12-20 (user decision, M48): both parts, type 10 first, no smaller steps (see the end).* Found after
the exit, on 1MNA with the ARO2 and ARO3 bead types swapped (`shaker_agent_work/phase3/swap_1mna`).
- **What happened.** The run matched the exit's up to iteration 3. It then took the same steps in another order:
  - by iteration 8 it had the exit's final terms (mean OC 0.800), stable over 200 ns;
  - at iteration 9 it lowered k on two S08 ring angles (CO1-ARO2-ARO3 37.6 → 23.7, CO1-ARO3-ARO2 36.1 → 23.3);
  - that run crashed at 76.6 ns (the ring constraints blew up).
- **Why it couldn't recover.** After a crash the only repair is `set_type10` (G). No dihedral runs through these
  angles, so nothing was left (M39).
- **What the user got.** The run ended `not_acceptable`, and `summary.json` names the crashed itp as `itp`.
  `last_passing_itp` is null, since no run passed C1–C5. Iteration 8's stable itp isn't named anywhere.
- **Not specific to 1MNA.** Any step can make a run unstable: a refinement, as here, or an addition (1MNA test E
  added a skip-bead angle and crashed at 68 ns). Type 10 repairs only an angle a dihedral runs through.
- **One 200 ns run is noisy evidence.** 1MNA test D ran stable once and crashed at 132 ns once. Still, F already
  treats any crash as a property of the itp (a rerun that crashes counts), and K keeps that.

*The fix:* two parts. Part 1 is code only. Part 2 changes a rule.
1. **The result is never an unstable itp.**
   - `summary.json` gets `last_stable_itp`: the newest itp with no crash or LINCS warnings in its own run or its
     reruns.
   - When the run ends with its last run unstable (M39 or the iteration limit), the label and checks stay those
     of the last run, as now. The message names the last stable itp as the model to use. *Since 2026-12-20
     (M51), the itp to use: the last stable one unless an earlier stable one is clearly better.*
   - Part 1 is needed even with part 2: a crash at iteration 10 leaves no iteration to go back in.
2. **Go back when no repair applies.**
   - After an unstable run, the repair comes first, as now (`set_type10`, G).
   - When no repair applies, or when the unstable run was itself a repair, the orchestrator goes back to the last
     stable run. D3 then plans from that run's topology and comparison.
   - The unstable itp isn't built again. Each run gone back past is one attempt, with its changes counted from
     the run gone back to: a term added or removed, a reference or k moved up or down, a term made type 10. From
     then on, no step may give the model all the changes of one attempt again, compared with that same run
     *(changed 2026-12-20, user decision: the combination, not each change; see the decisions below)*:
     - an attempt with one change: that change isn't made again;
     - an attempt with several: some can come back, one at a time, but not all together. The RulesDecider builds
       its step one action at a time and drops what the whole step would refuse, so it tries them one by one, and
       one that is unstable alone becomes an attempt of its own;
     - a direction counts from the run gone back to: after a lower k is undone, the k can't go below that run's
       value again.
     It is computed from the stored topologies, as S16 is. *(Step 7: `state.json` needs one field after all. Each
     run gone back past gets `undone`, the iteration the run went back to, so that a resume and the policy know
     which runs are out of the history. A step's topology alone doesn't say which run it was planned from.)*
   - The undo needs no run of its own, since the last stable itp has already run. The unstable run still counts
     towards the 10 iterations.
   - If nothing is left after the undo, the run ends `not_acceptable` (M39), with the last stable itp as the
     result (part 1).
   - If there is no stable run to go back to (the first run was unstable), it ends as now.
   - A rerun that crashes (F) makes the itp that passed count as unstable, so the undo goes back to the run
     before it.
   - In the skill, step 5, item 4 gains: "if the run became unstable and no near-linear angle explains it, undo
     the change that made it so, and don't make it again". Rule-classification R16 or S16 changes, and
     `rule-changes.md` gets RC23.

   On the swapped 1MNA run this goes back to iteration 8. Iteration 9 lowered k on A11 and A12 together, so they
   can't come back together. Iteration 10 lowers A11's k alone, the last iteration, so the run ends there either
   way. If it is stable, the label stays `not_acceptable`: C3 still fails on AMD1-ARO2, AMD1-ARO3 and
   ARO2-CO1-ARO3, as in the exit's 1MNA. If it crashes, iteration 8's itp is the result. *(Before the change to
   the combination, the run ended at iteration 9 with iteration 8's itp.)* None of the exit's six runs crashed,
   so their results don't change.

*Considered and not proposed:*
- **A floor on k in R36:** it covers only this path and not a crashing addition, and any value would be arbitrary.
- **Running the crashed itp again with another seed:** an itp that crashes about once in 200 ns would often pass the
  second run, and its instability would go unseen.
- **A `revert` action for the decider:** it would add a schema action and a prompt for Phase 4. The orchestrator
  can go back by itself, the same for every decider.

*Decided (user decision, 2026-12-20):*
- **Both parts.** Part 1 alone would name iteration 8's itp here, but would lose the chance of another change
  after the undo.
- **Type 10 first,** as R16 and G say. The undo comes only when it doesn't apply.
- **No smaller steps.** After an undo, a refinement doesn't move the same way again, not even by a smaller step.
  The size of a step is set by the run (R35, R36), not by the decider.
- **The combination, not each change** (added during step 7). A crash doesn't say which change caused it:
  LINCS warnings and crash files show where the molecule blew up, not why (test G changed AMD1-ARO1-ARO2 and broke
  AMD1-CO1 and ARO2-ARO3; 1MNA's A11 and A12 are on the same three beads), and `runSim` keeps only their number.
  Refusing every change of a crashed step would also refuse the ones that help. So only the unstable itp itself
  can't be built again, and the runs find the culprit, one iteration per change tried.

**L. Dihedrals in C3: multimodal ones count, those with a near-linear angle don't.**
*Decided 2026-12-20 (user decision, M49): both conditions, condition 2 for every dihedral, OC-only in
`compare_bonded`, and 1MNA and TPP rerun after step 7 (see the end).* Found with the 1MNA tests outside the rules
(`shaker_agent_work/phase3/skip_tests` and `swap_1mna/skip_tests`).
- **What happened.** The torsion AMD1-CO1-ARO1-ARO2 (D01) ends the exit at OC 0.35 and `mean-off`: the CG run sits
  at the wrong geometry. The agent never acted on it, for two reasons:
  - C3 exempts every multimodal candidate, so D01 never counted as failing;
  - S08 targets an exempt term only if its widest peak has sd ≤ 40°. D01's small peak (12 % of the frames) has
    42.5°.

  The policy allows its proper at the end of the exit: AMD1-CO1-ARO1 is there, and the CO1-ARO2 bond stands in for
  the other angle (R22). Test C added it, and both runs (the exit's types and the swapped ones) were stable:

  | | D01 | D02 | AMD1-ARO2 | AMD1-ARO3 | mean OC |
  |---|---|---|---|---|---|
  | exit, iteration 8 | 0.35 `mean-off` | 0.52 `mean-off` | 0.41 `mean-off` | 0.55 | 0.805 |
  | test C | 0.93 | 0.81 | 0.68 | 0.68 | 0.841 |

  The database's 1MNA itp restrains the same torsion, with an improper at 180°.
- **Where the exemption came from.** The skill exempts multimodal terms "left with a mean/sd term" (step 6, R33):
  one harmonic can't reproduce several peaks, so their overlap stays low by construction (`martini_rules.md`,
  "Multimodal distributions", for angles and distances). M35 (RC13) then settled that a proper dihedral *can* fit
  several sharp peaks, so R32 covers only angles and distances. C3 was never brought in line:
  - `criteria._exempt`, Phase 2 step 5, exempts every multimodal candidate, dihedrals included;
  - since M37, a multimodal dihedral with no term at all is measured but exempt.
- **Two things still hold for dihedrals.** Both come from NAPH
  (plot: `shaker_agent_work/phase3/plots/naph_mean_off.png`):
  - **Its mean says nothing.** NAPH's four multimodal dihedrals have two peaks of equal weight at ±90°. Their
    circular mean is undefined: the mean resultant length R is 0.003–0.065. CG reproduces all four (OC 0.87–0.90),
    yet two are flagged `mean-off` and two aren't, by chance. This is the same reason RC9 judges flat torsions by
    OC only.
  - **Some aren't torsions at all.** NAPH's virtual site R3 sits where the diagonals cross, so R1-R3-R5 and
    R2-R3-R4 are nearly straight (176° on average, never below 164°). Each of the four dihedrals contains one of
    them, so its value is set by tiny deviations from a straight line. The ±90° peaks come from that geometry, and
    no term can describe them.

*The change:*
1. **A multimodal dihedral counts in C3, by OC only.** It is ✓/⚠ at OC ≥ 0.65 and never `mean-off`.
   - **Mean-off:** one condition in `compare_bonded`, as RC9 did for flat torsions: "the mean of a flat or
     multimodal torsion means nothing". So the report and C3 agree.
   - **Angles and distances keep R33's exemption.**
   - **The other exemptions don't change:** rigid units (M32), constraint triangles (M40) and alternatives without
     a term (M47).
2. **A dihedral with a near-linear angle of its own doesn't count in C3, whatever its shape** (*decided 2026-12-20,
   user decision*). That is S05's tag: mean > 150° or p99 > 170°, measured in AA. Such a dihedral is exempt (a
   caveat if ✗), and it isn't an S08 target either.
   - **Why every dihedral, not only the multimodal ones:**
     - **It can't be fixed within the rules.** R25 forbids a proper across a near-straight angle, and its remedies
       are type 10 or another quadruplet. Type 10 caps the reference at 150°, which bends the angle (1MNA test G).
       So if such a dihedral failed, the only allowed answer would be another quadruplet. C3 judges that one
       directly.
     - **The same motion has another quadruplet.** 1MNA's D04 (CO1-ARO1-ARO3-ARO2) measures CO1's position out of
       the ring plane, and so does D03 (CO1-ARO1-ARO2-ARO3, its improper in the itp, OC 0.93). D02 duplicates D01,
       and LTRP's D03 duplicates D02 and D04.
     - **It is one rule,** with no exception for the shape.
   - **Through a 158–167° angle a dihedral isn't meaningless, only noisier.** The noise grows roughly as 1/sin θ:
     about 2.7 times at 158°, 14 times at 176°. The reasons above are the two remedies, not the noise.
   - **A motion can be left unjudged.** If its only quadruplet runs through a near-straight angle, C3 doesn't judge
     it. That happens only when the middle bead has no other neighbour to define a plane, and then the rotation is
     poorly defined anyway.
   - **Not R16's 140° rule.** That rule is about the stability of a term, not about whether the coordinate means
     anything. It would also drop 1MNA's D01: CO1-ARO1-ARO2 reaches 140° in 12 % of the frames, but its p99 is
     164°.
   - **Where the angles come from:** the two angles are measured with the dihedral when they aren't candidates.
3. **Nothing else changes.** A failing multimodal dihedral follows the fix order like any term:
   - the missing term: a proper, with R22, R24, R25 and R16 as they are;
   - then S11's alternatives.

   A failing type-9 proper with several Fourier terms has no single k to scale (R36), and OC-only means no
   `shift_ref`. So it is stuck, and M39 counts it as nothing left to change.

*On the exit's final runs* (`shaker_agent_work/phase3/dihedral_check/proposal_l.py` for the multimodal dihedrals,
`all_dihedrals_near_linear.py` for every dihedral with a near-linear angle):

| molecule | multimodal dihedrals with clear peaks | under L |
|---|---|---|
| 1MNA | D01 (no term), D02 (no term) | D01 fails (0.35). D02 exempt: CO1-ARO1-ARO3 is 158° |
| TPP | D01, D02, D03, D06 (propers), D04 (no term) | D01 (0.59), D03 (0.41) and D06 (0.58) fail; D02 passes; D04 passes with a caveat (0.65, M33) |
| LTRP | D01, D02, D04, D03 | D01, D02, D04 pass (0.70–0.74). D03 exempt: SC1-SC3-SC4 is 161° |
| NAPH | D01, D04, D06, D07 | all four exempt: a 176° angle each (they are inside the rigid unit too) |
| GPC, 2T | none | – |

| molecule | unimodal dihedrals with a near-linear angle | today | under L |
|---|---|---|---|
| 1MNA | D04 CO1-ARO1-ARO3-ARO2 (sharp; 158°) | counts, passes (0.86) | exempt; its motion is judged through D03 (0.93) |
| LTRP | D08, D09, D11, D14 (sharp, three planar; 161–167°) | exempt, inside the rigid unit | exempt by condition 2 too; D11 (0.64) stays a caveat |

- **Labels on the same runs:** they don't change. 1MNA and TPP are `not_acceptable` already. LTRP and NAPH are
  untouched: NAPH's four are exempt under condition 2, and with OC-only its two random `mean-off` flags leave the
  report too.
- **Paths:** these would change on 1MNA and TPP.
  - On 1MNA, D01's proper is allowed from iteration 4 (R24, borderline), or at iteration 3 when nothing else is left
    (M44). Test C suggests the run would end close to it: still `not_acceptable`, because ARO2-CO1-ARO3 fails in
    every run, but with the torsion right.
  - On TPP, the three failing propers bring S11 alternatives.

*Decided (user decision, 2026-12-20):*
- **Condition 2 covers every dihedral,** not only the multimodal ones.
- **OC-only goes in Shaker's `compare_bonded`,** as RC9 did. It is one condition, and the report then shows no
  meaningless flags to manual users either.
- **Both 1MNA and TPP are rerun,** after step 7, so one rerun checks K and L.

## RulesDecider

The skill's rules applied without judgement. Its answers use the Phase 0 output schemas, so Phase 4's language model
fits the same interface. One difference: D3 has no limit on the number of actions (Phase 0's schema allowed 6), as a
step holds every fix of its kind (G); TPP's first D3 step has nine.

| point | rule |
|---|---|
| D1 bonds | Every neighbour pair joined directly or through a shared atom (S03, as Phase 0's required set). Pairs joined only through unmapped atoms are added only if the molecule would otherwise be in pieces (R41), shortest AA distance first. No test molecule has such pairs, so this rule is only tested on a made-up case. |
| D2 angles | Exactly the iteration-2 set (`Candidates.iteration2`), with R21's choice for two angles on the same geometry. No objections. |
| D3 fixes | For each term that fails C3 (in its place, if it has nothing allowed left, its alternatives: S11, below), then for each S08 term (below), the first allowed action in the skill's order (R38): (1) the missing term: the term itself if its stage allows it, for a dihedral an improper if the AA torsion is `planar` and a proper otherwise; if a dihedral's angles are missing, only its angles, and the dihedral in a later step only if it still fails (below); for a close pair that nothing holds, the spanning angle, then a 1-3 bond once the angle failed or was capped (R19), and an exclusion last (R02); (2) `shift_ref` for a mean offset; (3) `scale_k` for a width mismatch; (4) `set_type10` only after a crash or LINCS warnings, on an angle a dihedral runs through. The step then holds one kind of these (G): the repairs after an unstable run, else the additions, else the refinements. Never `remove_term`. No objections to resolve, since it never raises any. |
| D4 stop | Stop when `outcome` gives a label (F's labels included), or when C1–C5 pass and the reruns of the final itp follow; otherwise go on, with the terms that fail C3 as the focus. |

- **D3 also acts on the S08 terms** (*decided 2026-12-19, user decision*). Rule S08 makes a term a candidate from
  iteration 3 on if it is ⚠, ✗ or `mean-off` in CG and stiff enough in AA (the `stiff_enough` tag: an angle with
  sd ≤ 25°, a dihedral whose widest peak has a circular sd ≤ 40°). The S08 terms are those that don't fail C3: the
  ⚠ ones, which pass it, and the ✗ or `mean-off` ones C3 exempts (multimodal terms, angles in a constraint
  triangle). A decider that fixed only failing terms would leave them all. For example TPP's D02 and D03 are
  multimodal with sharp peaks, so clear minima that call for a proper dihedral (R24), ✗, and without a term. Acting
  on them follows S08 in full, and gives C2 the changes its justification needs (M1, M33); with fewer than two, M41
  applies once none is left.
- **Dihedrals** (*decided 2026-12-19, user decision*):
  - **Angles first.** A dihedral whose angles are missing gets only its angles in a step; it is added in a later
    step of additions only if it still fails. The policy would accept both in one step (R22 is checked on the
    topology after the step), but the two angles alone often give the out-of-plane preference (R26).
  - **Proper or improper.** An improper when the AA torsion is tagged `planar` (R23), a proper otherwise (R24: never
    on a flat torsion, a borderline one from iteration 4). The references agree where they follow the rules: the
    `planar` 1MNA D03 and TPP D05 are impropers, and TPP's multimodal, sharp D06 is a proper. Their impropers on
    GPC's flat torsions are a convention the rules don't ask for (M4).
- **Checked against Phase 0.** Its D1–D3 answers on the Phase 0 fixtures must be accepted by the Phase 0 scorer.
- **Testing the objection flow.** The RulesDecider never raises objections, so the flow (M13) is tested with a
  scripted decider that does. Objections another decider raised, as in Phase 0's objection scenarios, the
  RulesDecider keeps open for the report: no rule judges them.
- **S11's alternatives** (*decided 2026-12-19, user decision, M43*). When a failing term has nothing allowed left,
  its alternatives (up to 3, skip-bead first) are targets right after it, in the same order. An alternative in the
  topology that the run reproduces gets nothing. On 1MNA's later run, with A02, A03 and D01 exhausted, this gives
  propers on D02 and D04.
- **Not the terms the policy flags in the topology** (*decided 2026-12-19, user decision*). No decider's topology
  can break a rule, since the policy checks every step, and the fix for most rules is removing a term, which the
  RulesDecider never does. The one rule fixed by an addition, a dihedral without its angle (R22), is covered by
  "angles first".
- **Neighbouring beads that D1 left apart** (joined only through unmapped atoms, R41) get their bond in D3 if the
  pair fails: for them the missing term is the bond.

## Files

| file | content | reuses |
|---|---|---|
| `parameterization.py` | `Parameterization`: the folder, `parameterization.json`, `state.json`, journal, lock, resume checks | `Topology` save and load |
| `operations.py` | What needs no decision: mapping, SASA, survey, G3's inputs, AA and CG measurements, the candidates added after the survey (measured in AA, then compared in each run), itp writing and hashing, `runSim` with a profile, crashed or technical failure (E), analysis, reruns | Shaker's structured APIs; `start_topology` |
| `shaker/system_builders.py` | `runSim` keeps crashed runs in `failed_*` folders; `iteration_history` lists them (E) | `_checkpoint`, `_stage_report` |
| `shaker/helper.py`, `shaker/sasa.py` | `gmx_loc` is the folder of `gmx` everywhere (`_gmx`). `run_SASA` used it as a prefix, so a folder without a trailing "/" broke it while `runSim` accepted it (*fixed 2026-12-19, user decision*) | |
| `deciders.py` | The decider interface (`Question`, D1–D4 answers in the Phase 0 schemas, `actions`), `RulesDecider`, `ReplayDecider` (recorded answers or a journal's, for tests) | `Candidates`, `Policy`, `criteria` |
| `policy.py` | The stage an iteration's rules follow (M44, M45); the oscillation and no-effect findings are S16 (M42, M46). A rerun that crashed needs no change here: the orchestrator gives the last run its result (F) | |
| `orchestrator.py` | The stages above, policy checks and re-ask, criteria and outcome, F, the reruns, the objection flow, resume, `summary.json`; the alternatives it measures are tagged `alternative` (M47) | `Policy`, `apply_step`, `criteria`, `outcome`, the deciders, `operations` |

## Resume

Resuming checks the inputs' hashes against `parameterization.json`, measures the AA again (the survey's targets, then
the added ones from `state.json`), rebuilds the runs with `Run.from_history` and the stored topologies, and compares
them again on the candidates added after them. Then it continues from the last completed step:
- **A run started but isn't recorded:** if its `iter_*` or `failed_*` folder exists with a `run.json` whose itp hash
  equals the topology's, it is used, crash included. Otherwise the run starts again; `runSim` clears its own partial
  files.
- **The analysis didn't finish:** it runs again; it is deterministic.
- **The reruns didn't all finish:** each replicate folder is searched the same way, and only the missing reruns run.
- **Water boxes** are recorded in `state.json` once built; a box that isn't recorded is built again.
- **D4** is asked again if its answer isn't recorded; the journal keeps both answers.
- **Never on trust:** nothing is skipped because a file exists. Each step either has its record in `state.json` or
  runs again.

## Order of work

Each step ends with its tests passing, for you to review.

1. **Parameterization folder, state and journal.** Create, refuse to overwrite, lock, atomic writes, schema version,
   reading back. Unit tests only. *Done 2026-12-19:* `shaker/agent/parameterization.py`,
   `tests/test_agent_parameterization.py`.
2. **Automatic steps.** Each wrapper is tested with a fake for the unit tests. Real GROMACS is used in a short smoke
   run on 1MNA, outside the default test suite, as the Phase 1 checks were. The `runSim` change (E) comes first, with
   its own tests and a crash forced in the smoke run.
   *Done 2026-12-19:* `runSim` keeps crashed runs (`shaker/system_builders.py`, `tests/test_system_builders.py`);
   `shaker/agent/operations.py`, `tests/test_agent_operations.py`. The smoke run (`shaker_agent_work/phase3/smoke_steps.py`)
   went from the inputs to an analysed iteration, a run after a failure and two reruns side by side. Its forced
   crash (an impossible constraint triangle) blew up with mdrun's exit status 0, and production's `grompp` failed;
   that is now kept too (E). A real mdrun failure was kept as `failed_1`, after `iter_0`.
3. **Deciders.** The interface, the RulesDecider and the ReplayDecider. The RulesDecider's D1–D3 answers are scored
   with the Phase 0 scorer on all fixtures, and its steps follow G.
   *Done 2026-12-19:* `shaker/agent/deciders.py` (`Question`, the schemas and `actions`, `RulesDecider`,
   `ReplayDecider`), `tests/test_agent_deciders.py`. The Phase 0 scorer accepts every D1–D3 answer on the fixtures,
   the objection scenarios included, and the policy check behind the re-ask finds nothing. D3 gives 1MNA `scale_k`
   on A02, D01 and A03; GPC, where nothing fails, `scale_k` on its S08 terms A03 and A01; TPP one step of nine
   additions (1-3 bonds P15, P09, P24, P27 and P20, propers D03, D02 and D01, angle A02), as G predicted. Only
   Phase 0's limit of 6 actions doesn't hold for TPP (see the RulesDecider). Made-up chains test the rest: unmapped
   links (R41), repairs after an unstable run, angles before their dihedral, the angle and then the 1-3 bond across a
   close pair, and an action that the policy refuses with the rest of the step (R30).
4. **Orchestrator.** The stages, re-ask, F, `failed`, the objection flow (scripted decider) and resume, tested
   with a fake runner that returns stored results. These tests give the `failed` label its test, the one Phase 2
   left open.
   *Done 2026-12-19:* `shaker/agent/orchestrator.py`, `tests/test_agent_orchestrator.py`; `Policy(stage=…)` (M45),
   the RulesDecider's `step` (repairs alone after an unstable run) with `stuck`, `missing_alternatives` and
   `rejections` (S11), and `operations.measure_targets`, `compare_missing` and `inputs_whole`. The fake runner
   writes `iter_*` and `failed_*` folders with a `run.json` and a `metrics.json`, so the real `iteration_history`
   reads them back. Tested on a made-up chain: accepted after the reruns; `not_acceptable` with nothing left (a
   stuck proper whose alternative is measured in AA and in every run, then rejected by R30) and after a crash with
   nothing to repair; `needs_mapping`, `force_mapping` and `needs_review`; `failed` after two technical failures
   and after an answer refused twice; a re-ask that succeeds, and `no_change` refused while a change is left; a
   crash and LINCS warnings repaired with `set_type10`; a crashed rerun repaired, the reruns started over, and the
   summary's two itps; an empty iteration-2 set (D3 at stage 3) and a borderline torsion at iteration 3 (stage 4);
   objections raised, shown with evidence, kept open by the rules, dismissed, and `acted` refused without an action;
   resume after interruptions at nine points, with the same summary as a run without them, a run found by its itp
   hash, and the added candidates measured again with their IDs. The Phase 0 scorer still accepts every D1–D3 answer.
5. **Smoke end to end.** 1MNA with the smoke profile, including a kill and a resume in the middle of a run. Checks
   the plumbing, not the science: it can't be accepted (P15).
   *Run 2026-12-19* (`shaker_agent_work/phase3/smoke_e2e.py`, CPUs 16–23): `not_acceptable` after 10 iterations,
   C1 unknown as expected, 20 decisions and no re-ask, about 2.5 min per iteration. The plumbing held:
   - **a kill in the middle of a run** (SIGKILL to the orchestrator and to mdrun, 31 s into iteration 2's
     production): the resume took over the stale lock, found no folder for the killed run and ran the same itp
     again; the `iter_*` folders have no gap, and no journal line was cut;
   - **a resume after an error:** the first launch failed on a relative folder (`prepare_setup_water` reads paths
     from its run folder); fixed (the parameterization's folder is made absolute), and the same folder resumed;
   - **the alternatives** (S11): two out-of-plane dihedrals measured in AA and compared in every run.

   Found and fixed: the summary's reasons for the terms left failing all read "S10" after the 10th run; they are
   now the rules' own (mostly R30 on 1MNA), with the failing term's own reason too.
   Questions from it:
   - (1) iterations 7–10 repeated one refinement step (A13's reference 29.4° → 23.1°, k of A11 and A12 250 → 17)
     with their OC unchanged at about 0.45, so a change was always left and the run went to the iteration limit.
     *Decided 2026-12-19 (M46):* a refinement that had no effect isn't repeated (H);
   - (2) an alternative measured for S11 counted in C3 like any candidate (M37), so one the run doesn't reproduce
     became a failing term (D05). *Decided 2026-12-19 (M47):* it counts once the topology has a term on it, and is
     a caveat until then (SKILL.md step 6, rule-classification S11, `rule-changes.md` RC22);
   - (3) could a kill leave mdrun running (it runs in its own session), so that a resume starts a second mdrun in
     the same folder? *Closed 2026-12-19, no change (user decision):* no. mdrun writes its output into a pipe that
     `runSim` reads, and with `-v` it writes several times a second; once the caller is dead, the next write kills
     it (SIGPIPE). Tested with `runSim`'s `_run_mdrun` on a real run, killing only the caller: with SIGKILL and with
     SIGTERM, mdrun was gone within 1 s, its log cut off mid-run with no checkpoint. Only an mdrun that has hung
     and prints nothing would outlive the caller (its watchdog dies with it); it writes no files, but holds its
     cores until killed.

   With M46 and M47, replayed on the same runs: after run 9 nothing is left, so the run ends there `not_acceptable`
   (C3 fails on AMD1-ARO2, AMD1-ARO3 and ARO2-CO1-ARO3; D05 is a caveat).
6. **Exit.** The molecules of J with the dev profile, scored per 7b:
   - the label and C1 in all reruns;
   - SASA % of AA, C3 counts and mean OC;
   - iterations, wall time and the number of decisions.

   The reference itps' metrics are given as context only. The results go in
   `evals/phase3/results/` with the input script.
   *Run 2026-12-19* (`evals/phase3/results/2026-12-19_exit.md`, scripts in `evals/phase3/`; commit `0812d97`,
   the six side by side, 18:55–21:16):

   | molecule | label | iterations | mean OC | wall time |
   |---|---|---|---|---|
   | NAPH | `accepted` | 1 | 0.962 | 0:43 |
   | GPC | `accepted` | 4 | 0.836 | 1:15 |
   | LTRP | `accepted_with_caveats` | 5 | 0.871 | 2:01 |
   | 2T | `not_acceptable` | 2 | 0.825 | 0:40 |
   | TPP | `not_acceptable` | 9 | 0.676 | 2:15 |
   | 1MNA | `not_acceptable` | 8 | 0.805 | 2:20 |

   - **No run failed:** every run was stable (29 iterations, 9 reruns), with no re-ask.
   - **The three `not_acceptable` labels come from M39.** None reached the iteration limit, because M46 ended 1MNA
     and TPP early.
     - 1MNA and TPP: R30 blocks the terms left failing. 1MNA's are the three of the step 5 replay.
     - 2T: the link torsion's two angles are twice as wide as in AA, with k at the cap (R17) and no alternative.
   - **A real interruption:** the launchers inherited the remote session's display, and matplotlib used Tk. When
     the session closed, TPP, LTRP and 1MNA died at their next plot.
     - Each resumed from its state and analysed its last run without running it again.
     - The launchers now unset `DISPLAY` and set `MPLBACKEND=Agg`.
     - For Phase 6: the CLI should set a non-GUI backend too.
7. **A crash that nothing repairs (K).** *Added 2026-12-20; K decided (M48); done 2026-12-20 (see the end of this
   step).* This comes before Phase 4, because the
   RulesDecider's runs are Phase 4's baseline.
   - **Code.**
     - Part 1: `last_stable_itp` in `Orchestrator._summary`, and the message when the last run is unstable.
     - Part 2:
       - `Orchestrator._plan` goes back to the last stable run when `RulesDecider.step` has no repair;
       - `Policy` plans from that run;
       - a new policy finding refuses the undone changes (S16's pattern, from the stored topologies).
   - **Tests, with the fake runner:**
     - a crash with no repair, then the next step planned from the stable run;
     - nothing left after the undo, so `not_acceptable` with `last_stable_itp`;
     - a crash in the first run;
     - a type-10 repair that is unstable too;
     - a rerun that crashes;
     - the iteration limit reached on a crash;
     - resume right after an undo.
     The Phase 0 scorer must still accept every D1–D3 answer.
   - **Check.** Replay the swapped 1MNA run's stored runs. It should end at iteration 9 with iteration 8's itp. The
     six exit molecules aren't run again, since none of them crashed.
   - **Documents.**
     - SKILL.md step 5;
     - the R16 or S16 row in rule-classification (with your approval);
     - `rule-changes.md` RC23;
     - the roadmap's decision (M48);
     - the Phase 4 note below.
   - **Done.**
     - `Run.undone` holds the iteration the run went back to. `Policy` plans from the last kept run
       (`Policy.kept`, `Policy.repairing`). The history checks (R19, R02, S16) read only the kept runs. The new
       finding S16 (M48) refuses a step that would give the model all the changes of an itp gone back past again,
       counted from the itp it went back to.
     - `Orchestrator._plan` tries the repair first, unless the unstable run was itself a repair, then goes back
       (`_go_back`, journal event `went_back`, `undone` in `state.json`).
     - `summary.json` has `last_stable_itp` and an `undone` column in its history. A run that ends on an
       unstable itp names the last stable one in its message, or says that none was stable.
     - C2 and C5 compare with the run a step was planned from. `_unfixable` and D3's targets come from the last
       kept run.
     - Tests: 18 new. With the fake runner: going back, and two angles that crashed together coming back one at a
       time (the one that crashes alone is refused, the other kept); nothing left after going back; a crash in
       the first run; an unstable repair; a crashed rerun; the iteration limit on a crash; three resume points,
       one right after going back. For the policy: each refusal, the combination, the direction counted from the
       itp gone back to, and the history. Also C5 and the decider. 794 pass, ruff clean, Phase 0 scorer 19 of 19.
     - Check: the swapped 1MNA run judged again from run 9 on a copy (`shaker_agent_work/phase3/step7`). It goes
       back to iteration 8, and iteration 10 lowers A11's k alone (scale_k A11 and A12 together is refused). The
       replay stops there, as it doesn't simulate. With the first version (each change refused), it ended
       `not_acceptable` at iteration 9 with iteration 8's itp as `last_stable_itp`.
     - Documents: SKILL.md steps 5 and 6, rule-classification S16 (approved 2026-12-20), RC23, the roadmap's
       M48 and the Phase 4 note.
8. **Dihedrals in C3 (L).** *Added 2026-12-20; L decided (M49); code, tests, the judging of the exit runs and
   the 1MNA and TPP reruns done 2026-12-20. Two questions from the reruns are open (see the end of this step).*
   Before Phase 4, for the same reason as step 7.
   - **Code.**
     - `criteria._exempt`: a multimodal dihedral is no longer exempt; any dihedral with a near-linear angle of its
       own is;
     - `deciders._targets` (S08): no S08 target from such a dihedral;
     - the dihedral's two angles measured in AA, with the survey;
     - `compare_bonded` (Shaker): no `mean-off` on a multimodal torsion.
   - **Tests:**
     - a multimodal dihedral judged by OC only;
     - a multimodal and a unimodal dihedral with a near-linear angle, both exempt and not S08 targets;
     - a multimodal angle or distance, still exempt (R33);
     - `compare_bonded`'s flag on a two-peaked torsion.
     The Phase 0 scorer must still accept every D1–D3 answer; its fixtures keep their old hints.
   - **Check.**
     - Judge the six exit runs again: only 1MNA and TPP change.
     - Then, after step 7, rerun 1MNA and TPP in `dev`, side by side (about 2.5 h).
   - **Documents.**
     - SKILL.md step 6;
     - `martini_rules.md` ("Multimodal distributions": dihedrals);
     - rule-classification R33, S08 and S05 (with your approval). S05 says an angle in a dihedral uses R16's 140°
       rule; that is for a term's stability, and L uses the 150°/170° tag to decide whether the dihedral counts;
     - `rule-changes.md` RC24;
     - the roadmap's C3 row and its decision (M49);
     - `shaker_reference.md` (`compare_bonded`).
   - **Done so far.**
     - `Candidates.near_linear_angle` gives a dihedral's own near-linear angle (S05). `criteria._exempt` exempts
       such a dihedral (checked last, so a term that another exemption covers keeps its reason) and no longer a
       multimodal dihedral. C3 judges multimodal terms and those dihedrals by OC only. `deciders._targets` drops
       them from S08. `compare_bonded` never flags a flat or multimodal dihedral `mean-off`, and its report
       legend says so.
     - No new measurement was needed. A survey dihedral's two angles are survey angles, the S11 alternatives are
       measured with theirs (M43), and a construction's out-of-plane dihedral has the linking angle (measured)
       and a frame corner chosen closest to 90°, which can't be near-linear.
     - Tests: 7 new (C3 by OC only, both kinds of dihedral with a near-linear angle exempt, the angle itself still
       counting, S08, `compare_bonded` on a two-peaked torsion and angle), and the TPP Phase 0 D3 order updated
       (the same nine actions). 801 pass, ruff clean, Phase 0 scorer 19 of 19.
     - The six exit runs judged again on copies (`shaker_agent_work/phase3/step8/rejudge.py`): GPC, NAPH, LTRP
       and 2T keep their path and label; 1MNA diverges after run 4 (`add_proper D01` with `add_improper D03`),
       TPP after run 3 (`add_proper D04` joins the step).
     - Documents: SKILL.md steps 3 and 6, `martini_rules.md`, `shaker_reference.md`, RC24, the roadmap's C3 row.
       Rule-classification R33, S08 and S05 (approved 2026-12-20).
     - 1MNA and TPP rerun in `dev` (`shaker_agent_work/phase3/step8/dev`), 2026-12-20, 15:38–18:10. Both
       reached the 10-iteration limit and ended `not_acceptable`.
       - 1MNA took the predicted step at iteration 5 (`add_proper D01`, `add_improper D03`). After that run both
         dihedrals passed, and so did AMD1-ARO2 and AMD1-ARO3, which the exit never fixed. From run 6 on only the
         skip-bead angle ARO2-CO1-ARO3 failed: AA 29.41 ± 0.82°, CG 30.53 ± 0.92°, OC 0.46, `mean-off` by 1.1°.
         Its k is capped at 250 (from 12 159), and two `shift_ref` steps (29.41 → 28.28 → 27.16) moved the CG mean
         by 0.02°, so S16 stopped them. The exit ended at iteration 9 with three failing terms (M39). SASA is 94.4 %
         of AA, so C2 holds once C3 does.
       - 1MNA's iteration 8 (`scale_k A12` alone) crashed. Iteration 9 was the type-10 repair on A01
         (AMD1-CO1-ARO1) and was stable. This is the first real crash the step 7 handling repaired. Iteration 10
         lowered A12's k again (30.3 → 18.8); its OC stayed 0.49. The no-effect check (S16) can't see the first of
         these two refinements, because the run that measured it crashed.
       - TPP took `add_proper D04` at iteration 4, as predicted. The same 11 non-dihedral terms as the exit's
         still fail. Two dihedrals now count and fail (PYR2-PYR1-PYR3-THA1, THA1-THA2-C1-P1); three others passed
         from run 8 on. Iterations 6–10 lowered the k of two S11 alternatives (R36), both type 10: A03
         (PYR1-PYR3-THA1) went from 64.6 to 2.2 and A08 (THA2-C1-P1) from 13.0 to 0.4. S16 stopped A03 after
         two changes under 0.02 (−0.004, −0.009). A08's changes alternated above and below 0.02 (+0.057, +0.002,
         +0.023, −0.005), so it was never two in a row. Since iteration 3 the 1-3 bond THA2-P1 (P24, 0.516 nm)
         and the THA2-C1 and C1-P1 bonds hold A08 near 104°, whatever its own k: its CG mean stays at 102–104°.
         Lowering k from 13.0 to 0.4 only widened it (sd 15 → 21°, OC 0.60 → 0.68). The AA has a peak at 87° and
         a plateau up to 170° (mean 108°), and no CG run had that peak (plot:
         `shaker_agent_work/phase3/plots/tpp_tha2_c1_p1.png`).
       - TPP's last stable itp has a lower mean OC than the exit's (0.660 against 0.676, iteration 9 in both).
         The only real difference between the two itps is the proper PYR2-PYR3-THA1-THA2 (D04), added at
         iteration 4 because M49 made it count (OC 0.61 then); the k values differ little. Most of the loss is in
         two pairs: PYR2-C1 (0.55 → 0.33) and PYR2-THA2 (0.37 → 0.20).
         - With D04, the rotation about PYR3–THA1 spends 81 % of the time in the 180° state (AA 67 %, exit 57 %)
           and switches state four times less often.
         - In that state the CG puts PYR2 about 0.1 nm too far from THA2 and C1, because of the PYR3–THA2 LJ wall
           (Phase 4 notes). So the more time there, the worse those distances.
         - D04 itself went from 0.65 to 0.69 and D02 from 0.85 to 0.80.
         - Likely cause, not tested: D02 (PYR1-PYR3-THA1-THA2) is on the same bond and moves with D04 in AA
           (correlation of the cosines 0.63, mean offset −3°). Each term was fitted alone from AA, so with both,
           the preference for 180° counts about twice. To test in Phase 4 (see "Not in Phase 3").
       - TPP's iteration 10 (A08's k 0.7 → 0.4, the step's only change) crashed at 32.04 ns ("Bond length not
         finite"). Its 32 ns before the crash look like iteration 9's (THA2-C1-P1 between 47° and 165°), and the
         frame 20 ps before the crash is normal. In the first crash frame only C1 has gone (about 15 nm away), the
         other seven beads in place. C1 is A08's vertex and an inner bead of the proper THA1-THA2-C1-P1 (D06), which
         is undefined when A08 reaches 180°. As it was the last iteration, the run ended naming iteration 9's itp
         (M48).
       - Test outside the rules (`shaker_agent_work/phase3/step8/angle_test`): iteration 10 again from iteration
         9's itp, with A08 removed instead of its k lowered. The policy allows the removal, because R22 accepts the
         1-3 bond THA2-P1 in place of the angle. Built with `apply_step`, run in the dev profile, judged as
         iteration 10:
         - A (A08 removed, D06 kept): crashed at 149.4 ns. Before the crash A08 matches iteration 9 (OC 0.68,
           mean 102.6 ± 21.2°) but goes past 170° (0.17 % of frames, up to 177.7°), which iteration 9 never did
           (at most 168°). Again only C1 has gone in the first crash frame.
         - B (A08 and D06 removed): stable for 200 ns, though A08 reaches 179.9°. C1, C2, C4 and C5 pass, C3
           fails on 16 terms (iteration 9: 13): A08 now fails (OC 0.56), and so do PYR2-P2 (0.64) and
           PYR3-THA2-P1 (0.44, `mean-off`). D06 fails worse without its term (OC 0.33; 0.58 in iteration 9).
         - Taken together, D06 crashes the run once nothing keeps A08 away from 180°. A08's type 10 is that guard
           (R16, R25), and with k 0.7 it still held (iteration 9). At k 0.4 the run crashed at 32 ns, and with no
           angle at all at 149 ns. Each is one run: one 200 ns run is a noisy stability verdict.
     - Questions from the reruns:
       - R36 has no lower bound on k. It lowered TPP's A08, a type-10 angle that a proper runs through (R16) and
         that a 1-3 bond across it already sets, from 13.0 to 0.4. That weakened the guard at 180° that keeps the
         proper defined (angle test above). *Answered 2026-12-20: no change.*
       - A `mean-off` angle with a very narrow AA distribution (1MNA: 1.1° off, σ 0.82°) fails C3 although
         nothing allowed can move it. Is that the intended verdict? *Deferred 2026-12-20: to decide after
         Phase 4's results (see "Not in Phase 3").*
     - Results per 7b: `evals/phase3/results/2026-12-20_step8.md`, with the scorer's full output and the judging
       of the six exit runs again (`evals/phase3/rejudge_step8.py`).
     - Messages, after the reruns: a run that stops at the iteration limit now says so first, "the limit of 10
       iterations is reached (S10); …", as one that stops under M39 does. C3 says "1 term", and M10 "rerun the
       final itp once". SKILL.md: the report says why the run stopped. Tests updated; 801 pass, ruff clean,
       Phase 0 scorer 19 of 19.

## Not in Phase 3

- **Phase 4:** the language model, its prompts and digests, consent, and token and call budgets. Its prompts and
  schemas start from Phase 0's, which predate G, M43, M44 and S16: D3 has no limit of 6 actions any more and may add
  a bond (R41); code, not the model, writes why an alternative was rejected; and Phase 0's `D3_raw.md` still says a
  borderline torsion waits for iteration 4 without the exception of M44.
  - **A crash that nothing repairs** (found 2026-12-20; K, step 7). On 1MNA with the ARO2 and ARO3 types swapped, a
    `scale_k` step on two S08 ring angles crashed at iteration 9. Type 10 didn't apply, so the run ended
    `not_acceptable`, and its summary named the crashed itp. Since step 7 the orchestrator goes back to the last
    stable itp (M48). Phase 4 inherits this:
    - D3's digest must say when the orchestrator went back to an earlier itp (`went_back` in the journal,
      `undone` in the history), and which changes are refused (S16, M48);
    - the model has remedies the RulesDecider doesn't use (`remove_term`, another quadruplet; R16, F), so it may
      repair some of these crashes itself;
    - one 200 ns run is a noisy stability verdict (1MNA test D: stable once, crashed at 132 ns once). A model
      shouldn't read a stable run as proof that a borderline change is safe.
  - **Dihedrals in C3** (L, M49, step 8). Phase 0's prompts and scenarios exempt every multimodal term. D3's digest
    must show a failing multimodal dihedral as failing, judged by OC only, and say why a dihedral with a near-linear
    angle of its own is left out.
  - **An exempt pair that causes failing terms** (found 2026-12-20 in TPP's step 8 rerun; to compare in Phase 4).
    PYR3–THA2 is a 1-3 pair through THA1, two SC2 beads (σ 0.41 nm, ε 2.35 kJ/mol), with `nrexcl 1` and no
    exclusion. In AA it sits at 0.327 ± 0.029 nm (main peak 0.31 nm, a small one at 0.39 nm), where the LJ costs
    about 105 kJ/mol, so every CG run with the angle PYR3-THA1-THA2 holds it at about 0.41 nm. That angle (62.9°,
    k 126) sits at 79.5°, the AA's minor peak. The opening at THA1 moves the pyrimidine away from the thiazole, and
    accounts for most of TPP's 13 failing terms (PYR1-THA2, PYR1-C1, PYR2-C1, PYR3-C1, PYR1-THA1-THA2,
    PYR1-THA1-C1, PYR3-THA1-C1). The mapping causes this: the CH₂ bridge is in PYR3, two bonds from C4 in THA2.
    - The pair is multimodal, so C3 exempts it (R33, OC 0.13).
    - At iteration 10 the policy allows `add_1_3_bond P15` (the angle was tried and the pair stayed off). An
      exclusion only after that bond fails (R02).
    - The RulesDecider never acts on it: its D3 targets are the terms failing C3, the S08 terms and the S11
      alternatives.
    - Phase 0's D3 prompt wouldn't lead a model to it either. It says "Terms marked multimodal-exempt need no fix;
      don't chase their overlap", and its close-pair rule covers only a pair pulled together, not one pushed apart.
    - **To compare in Phase 4:** TPP with the D3 prompt as it is, and with a prompt that says an exempt pair can
      cause failing terms, and that a close 1-3 pair held apart by LJ (CG at about σ, AA below it) gets a 1-3
      bond (R02's path). Compare the path, the label and the failing terms.
    - Phase 0's TPP D3 fixtures keep older hints, in which P15 isn't multimodal. There P15 fails C3, and the
      RulesDecider's first action is `add_1_3_bond P15` (Phase 0 scorer, 2026-12-20). Whether the bond comes
      depends on that tag alone.
    - Evidence: `shaker_agent_work/phase3/plots/tpp_pyr3_tha2.png` (distance, LJ, angle), `tpp_mapping.png`,
      `tpp_tha2_p1.png`, and the policy's answers in `shaker_agent_work/phase3/step8/angle_test/policy_check.py`.
  - **Two propers on one central bond** (found 2026-12-20 in TPP's step 8 rerun; to test in Phase 4). Step 8's last
    stable itp scores lower than the exit's (mean OC 0.660 against 0.676) because of D04, PYR2-PYR3-THA1-THA2,
    added at iteration 4 once M49 made it count. D02, PYR1-PYR3-THA1-THA2, is in both itps on the same bond
    PYR3–THA1 (step 8 notes above).
    - Each proper was fitted alone from AA, and the two move together in AA (cosines correlate at 0.63, mean offset
      −3°, but circular sd 72°, so not locked). With both, the rotation spends 81 % of its time near 180° (AA 67 %,
      exit 57 %), where the CG puts PYR2 too far from THA2 and C1. PYR2-C1 falls from 0.55 to 0.33, PYR2-THA2 from
      0.37 to 0.20.
    - R27 says to pick the sharpest quadruplet for a rotation, so one proper per central bond. Nothing in the code
      checks it: angles have one per geometry (R20, `_one_per_geometry`), dihedrals have no such check, and the
      RulesDecider adds any failing dihedral.
    - **To test in Phase 4:** step 8's iteration 9 itp run again as iteration 10, once without D04 and once without
      D02 (dev profile, as the angle test). Compare the mean OC, PYR2-THA2, PYR2-C1, the time near 180° and both
      dihedrals. Then TPP with the D3 prompt as it is, and with one that says a second proper on a central bond
      already holding one can count its preference twice (R27). Compare the path, the label and the failing terms.
    - **Also to test in Phase 4: one proper per central bond enforced in code.** The policy would refuse a second
      proper on a central bond that already has one, as R20 does for angles. Run TPP with and without the check,
      for both the RulesDecider and the model, and compare as above. If it is kept, R27's row in
      rule-classification.md moves from T + J to I, which needs approval.
    - It touches the exempt pair above: PYR2 sits too far in the 180° state because of the PYR3–THA2 wall, so
      with a 1-3 bond on that pair D04 may do less harm. Test both with and without that bond.
  - **A narrow `mean-off` angle that nothing can move** (step 8, deferred 2026-12-20). 1MNA's skip-bead angle
    ARO2-CO1-ARO3 is 1.1° off with σ 0.82° in AA (OC 0.46). Its k is capped (R17), and two `shift_ref` moved it by
    0.02°, so S16 stopped them. It is the only term failing in the step 8 rerun. Whether C3 should fail such a term
    is to be decided from Phase 4's results.
- **Phase 6:** the CLI, the markdown report and notebook, and packaging. Phase 3 ends with the outcome and a JSON
  summary.
- **Phase 5:** the hold-out molecules.
- **Budgets:** none other than the 10 iterations and `runSim`'s hang timeout. Wall time is recorded, not limited.
- **Still open:** O9–O12, and the M18 candidate.

## Done when

- every stage, resume case, crash and technical failure and the objection flow has a test, and so has the `failed`
  label;
- the RulesDecider's D1–D3 answers pass the Phase 0 scorer on every fixture;
- the molecules of J have run end to end with the RulesDecider in the dev profile, and the results are documented
  per 7b;
- the full test suite and ruff pass.
