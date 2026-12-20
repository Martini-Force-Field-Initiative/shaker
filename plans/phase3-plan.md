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
    what followed didn't pass.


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

## Not in Phase 3

- **Phase 4:** the language model, its prompts and digests, consent, and token and call budgets. Its prompts and
  schemas start from Phase 0's, which predate G, M43, M44 and S16: D3 has no limit of 6 actions any more and may add
  a bond (R41); code, not the model, writes why an alternative was rejected; and Phase 0's `D3_raw.md` still says a
  borderline torsion waits for iteration 4 without the exception of M44.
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
