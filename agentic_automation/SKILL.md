---
name: martini-param-with-shaker
description: Parameterize Martini 3 coarse-grained bonded terms for a small molecule with the Shaker package - choose bonds/constraints/angles/dihedrals from a mapped atomistic (AA) trajectory, run CG simulations in GROMACS, and iteratively refine against the AA reference. Use when the user asks to parameterize, refine, or validate Martini 3 bonded parameters, or to run/continue a Shaker notebook routine.
---

# Martini 3 bonded parameterization with Shaker

The input is a Shaker notebook with a finished mapping (usually one notebook per molecule).
The output is a validated `CG_WAT/initial_CG.itp`, a documented notebook, and a short report.
The user owns the mapping and bead types. **Trust them as given and do not change them.**

Supporting files in this skill (read them when the step says so):
- `martini_rules.md`: the Martini 3 bonded rules to apply. **Read before choosing terms.**
- `shaker_reference.md`: Shaker API, return shapes, report formats, gotchas. **Read before the first
  Shaker call.**
- `references/README.md`: index of papers, if any. Open a PDF only for the pages the index points to.

Use Shaker's own functions and reports. Avoid writing helper modules; a few lines in a scratch cell
are fine for one-off checks.

## Operating rules

1. **Edit only the notebook (through the Jupyter MCP tools) and the CG `.itp` file** unless the user says
   otherwise. Check the local `CLAUDE.md` or the user's instructions for permissions and for how notebook
   paths are resolved (often relative to the Jupyter root `/`, not the working directory). Reading any
   file is fine.
2. **Keep cell output small.** Right after the imports, run
   `shaker.set_options(show=False, progress=False)`. Figures are then saved (SVG) but not displayed,
   and progress bars are off; Shaker's text reports still print. Read those reports instead of figures.
3. **Figures: SVG for the user, PNG only for your own look.** Keep the default SVG outputs. When the
   *shape* of a distribution matters, `shaker.describe_distribution(bins, hist, kind)` gives its peaks
   (position, weight, sd) and flags without a figure; to look at it, re-plot to a scratch PNG
   (`outfile="_agent_<name>.png"`), `Read` it, then delete it, so only SVGs remain. Whenever you
   point the user at a figure, say which iteration it's from.
4. **Long cells** (`map_aa2cg`, `run_SASA`, `runSim`) outlast the ~10 s run_cell timeout. Execution
   continues in the kernel and later cells queue behind it. For simulations:
   - GROMACS output goes to `CG_WAT/gmx_run.log`; the cell prints one line per stage when it's done.
   - Watch `CG_WAT/runSim.status` (see step 4) with a background watcher if one is available.
   - A 200 ns single-molecule run typically takes 5–10 min on a GPU. A failed or hung run raises an
     error with the last lines of GROMACS output; read it before retrying. If it failed after
     minimization's mdrun started, the run is kept as `CG_WAT/failed_N_<stamp>/` (see step 4).
5. **Order matters.** The notebook reuses global names between steps. Re-run the cell that defines the
   comparison targets before re-measuring, or give step 3 and step 5 different variable names.
6. Keep scratch cells to a minimum, end them with `_ = ...` so nothing renders into the output, and
   delete them at the end. Put reusable analysis in proper cells.


## Workflow

### 0. Orient
Read the notebook (`read_notebook`), the mapping, and the AA paths. Run the import and setup cells,
then `shaker.set_options(show=False, progress=False)`. Note the bead order, which fixes the itp indices.

### 1. Map
Run `map_aa2cg`. Trust the mapping as given: unmapped atoms, repeated atoms and included hydrogens are
deliberate. Don't write checks for them. Run the 2D render cell for the human (it writes
`cg_overlay.svg`).

### 2. SASA of the mapped model
Run the SASA cell. `plot_sasa_dir` prints each entry vs AA with a mark: ✓ within 5 %, ⚠ within
10 %, ✗ beyond (`shaker.sasa_summary()` returns the same as data, one `status` per entry). This checks the mapping itself, before any bonded term exists:
- **✓ (within 5 %)**: proceed.
- **⚠ (5–10 %)**: proceed, and mention it in the report. Bonded terms can't add much SASA back, so
  the simulated model will likely land near this value too.
- **✗ (beyond 10 %)**: **stop and tell the user** before any bonded work. The mapping or bead sizes
  don't capture the molecule's shape, and a better mapping should be provided instead; bonded
  parameters can't fix it. Continue only if the user explicitly asks you to.

The mapping is the user's (see above): report the problem, don't change the mapping yourself.

### 3. Survey and choose the bonds
Run `survey = shaker.bead_neighbours(GRO, mapping, resname)`. It returns:
- `neighbours`: the candidate bonds.
- `links`: how each neighbouring pair is joined. `kinds` lists `direct` (an AA bond between the two
  beads), `shared_atom` and `via_unmapped` (through atoms in no bead, named in `linker_atoms`).
- `rings`: bead rings. A 3-bead ring is a triangle (bonds/constraints on all three sides), except as
  below.
- `angles`, `dihedrals`, `skip_angles`: the candidate angles and dihedrals for later iterations.
- `dummies`, `dummy_links`: dummy beads (type U, virtual sites with no interactions) with their frames,
  and the links between two dummies' frames. Dummies and those links are left out of everything above;
  they mean a divide-and-conquer construction (`martini_rules.md`; iteration 1 below), but only if
  each sits at the centre of one fragment. Otherwise stop and tell the user (iteration 1 below).

Beads joined only through the same unmapped atoms (`kinds == ["via_unmapped"]`; the printout names
them per atom group) all appear as mutual neighbours, and as a 3-bead ring that is not a triangle.
That is expected with a deliberate mapping; don't bond every such pair. Pick the pairs that reflect
the chemistry (usually each bead to the one it hangs from), and check the rest in the comparison.

**Rigid units.** Then run `units = shaker.rigid_units(u_aa, resname, survey)` (`u_aa`: the mapped
trajectory). It joins 3-bead rings that share a bead (an edge or a vertex) into units and marks each
from the raw AA pair distances: `rigid` (every pair sd ≤ 0.10 Å), `borderline` (largest ≤ 0.15 Å)
or `flexible` (some pair above 0.15 Å). Rigid and borderline units count as fused rigid units
(`martini_rules.md`, "Rigid and fused systems"; the rules exclude only pairs above 0.15 Å); mention
a borderline one in the report. A flexible unit doesn't count: its rings are ordinary triangles.
For a unit that counts:
- Its pairs get no bonds of their own: the frame and the virtual sites hold them (iteration 1 below).
- `attached` lists the beads bonded to it, with the same marks for their distances to the unit. For a
  large rigid core, only beads that aren't flexible may join it ("everything except the flexible
  parts"); measure the enlarged group with `rigid_units(u_aa, resname, survey, beads=[...])`. It
  must still count, every pair included.
- `inside_terms` are its candidate angles and dihedrals, which the construction fixes. They never get
  terms.

Measure the candidate bonds on the mapped trajectory with `shaker.measure_bonded_terms`, and get
stiffness estimates from a trial `bonded_estimator` run (its comments show k values and constraint
conversions). For each distribution note its sd and whether it's unimodal.

Also measure the non-neighbour bead pairs (as `dist_tgts` in the same call). Pairs closer than
~5.5 Å feel full LJ, since `nrexcl = 1` excludes only bonded pairs.

**Terms are introduced in stages, one stage per iteration** (see `martini_rules.md`). An iteration is
one `runSim` and its analysis.

1. **Iteration 1: bonds only.**
   - Every neighbour pair picked above gets a bond, or a constraint when it's very stiff (the estimator
     converts k > 25 000 automatically). Keep to at most 4 constraints per bead.
   - Close non-neighbour pairs get no term yet; they are comparison targets only.
   - No angles, no dihedrals, no explicit `[ exclusions ]`.
   - Exception: a fused rigid unit (see `martini_rules.md`, "Rigid and fused systems") is built in full
     now: frame constraints, virtual sites, the generator's exclusions and, for a hinge, its improper.
     1. With `unit` the unit's beads (`units[i]["beads"]`, plus any attached beads that joined it),
        `shaker.align_mol_to_single_traj("cg_mapped.gro", "cg_mapped.xtc", selection=f"resname
        {resname}", align_selection="name " + " ".join(unit))` writes `average_molecule.gro`
        (`avg = md.Universe("average_molecule.gro")`).
     2. `frames = shaker.vsite_frames(u_aa, resname, unit, avg, survey=survey)` scores every hinge
        and triangle frame for the unit. For each it gives the worst site's reconstruction error
        over the AA (p95 / max, Å), the sd of the frame pairs, the attachment beads on the frame or
        as sites, and its shape: how equilateral it is and its largest angle. It also gives the
        hinge fold and whether its shared edge is a diagonal, or how many sites fall inside a
        triangle. The list puts buildable hinges first, those sharing a diagonal first among them,
        then sorts by error and side sd: the first line is the rules' choice unless a criterion
        there rules it out. `f = frames[k]`. There is no limit on the error: note the chosen frame's
        `worst_p95` and `worst_max` for the report.
     3. Generate with the unit as `selection`:
        `vs_lines, itp_mapping = shaker.generate_virtual_sitesN(avg, f["frame"], selection="name " +
        " ".join(unit), include_constraints=True, mass_split="equal", mapping=mapping,
        resname=resname)` for a hinge (it writes the five frame constraints);
        `generate_virtual_sites3` (same arguments, without `include_constraints`) for a triangle,
        which writes the triangle's constraints. `itp_mapping` is a copy with the masses (each frame
        bead keeps its own plus an equal share of the sites', sites get 0); `mapping` stays as it is.
     4. Estimator: a hinge's `f["improper"]` goes in the improper targets; no pair inside the unit is
        a target. Pass `virtual_sites=f["sites"]`, so no bond to a site becomes a constraint
        (GROMACS refuses that).
     5. Write the itp from `itp_mapping` with `footer=[footer, *vs_lines]`.
   - Exception: dummies (`survey["dummies"]`) mean a divide-and-conquer construction (see
     `martini_rules.md`), also built in full now. First check that they fit: each dummy's frame is
     exactly the beads of one fragment (a 3-bead ring in `survey["rings"]` or a unit from
     `rigid_units`), and no bead is in two dummies' frames. If not (for example, a dummy on the linking
     atom of ring systems joined through an sp² carbon, the paper's "molecular turn"), **stop before
     any bonded work and tell the user** that the mapping needs a construction these rules don't
     cover. They can give a mapping without dummies or build it by hand. For each dummy `D` with frame
     `fr = survey["dummies"][D]`:
     1. Align on the frame (`align_selection="name " + " ".join(fr)`, as above), then `lines, _ =
        shaker.generate_virtual_sitesN(avg, fr, selection="name " + " ".join([*fr, D]),
        include_exclusions=False)` builds the dummy. No mass split: the dummy is written with mass 0,
        the frame beads keep theirs. Collect the lines of all dummies into `vs_lines`.
     2. For each `dummy_links` entry (dummies `Da, Db`, linking beads `a, b`), the estimator targets
        are: the bond `Da-Db`; an angle `x-a-Db` and an angle `y-b-Da`, with `x` and `y` the frame
        beads that make them closest to linear (measure the candidates); and, if the AA torsion has
        clear minima, the dihedral `i-Da-Db-j` together with its two angles `i-Da-Db` and `Da-Db-j`,
        with `i` and `j` the frame beads that make those angles closest to 90°. Leave out for now, but
        compare: a borderline torsion (widest peak sd 40–60°; from iteration 4, or 3 if nothing else
        is left to change, with a reason) and any of these angles that is `multimodal` (from iteration
        3). The dihedral and its two angles go in together: if one waits, all three do. A torsion with several sharp peaks goes in now. No other
        term between the two frames in this iteration. Pass `virtual_sites=list(survey["dummies"])`.
     3. Exclusions between every bead of one frame and every bead of the other go into `vs_lines` as
        an `[ exclusions ]` section (one line per bead of one frame, listing the other frame's beads
        by itp index).
     The frames themselves are ordinary rings (triangles) or rigid units (above).
2. **After iteration 1: survey angles and dihedrals.** Take the candidate angles (paths of 3) and
   dihedrals (paths of 4) from the survey's `angles` and `dihedrals`, plus its `skip_angles`:
   triplets whose consecutive beads are one or two neighbour steps apart (measured now, added no
   earlier than iteration 3). Measure them on both the mapped AA and the CG trajectory with
   `measure_bonded_terms`. For each AA histogram, `shaker.describe_distribution(bins, hist[i], kind)`
   (`kind` = `"angle"` or `"dihedral"`) gives its sd, peaks and flags; note them per term. The flags
   are `multimodal` (two or more peaks, positions in `peaks`), `near-linear` (angle mean > 150° or
   p99 > 170°), `flat` (dihedral with no clear peak) and `planar` (one dihedral peak near 0/180°
   with sd < 20°); a term without `multimodal` is unimodal. Anything the CG run already
   reproduces from bonds and non-bonded interactions needs no term. Leave out a rigid unit's
   `inside_terms`: the construction fixes them.
3. **Iteration 2: the first angles.** Add the obvious angles among those the CG run misses: stiff
   (sd ≲ 15°), unimodal, along connected beads. A near-linear one is fine if no dihedral is planned
   through it. When two angles fix the same geometry, take the one further from 180° if either is
   near-linear; otherwise take the stiffer one (smaller sd). A close non-neighbour pair that the
   bonds-only run distorts gets the angle spanning it, stiff or not, if that angle is unimodal.
   Multimodal angles wait for iteration 3, whatever they span. Still no dihedrals. If nothing goes in
   by these rules, iteration 2 follows iteration 3's rules at once (and iteration 4's if those give
   nothing either).
4. **Iteration 3 onward: more complex angles and dihedrals**, only where the CG run shows they're
   needed. Candidates are terms the bonded report marks ✗/⚠ or `mean-off` while they are reasonably
   stiff in AA, except a dihedral with one of its own angles `near-linear` (step 6). Add one logical
   group at a time. This is also where **terms off the bonded frame**
   come in (`martini_rules.md`): skip-bead angles chosen from the survey, a second angle aimed at a
   region an existing angle already targets, and, more rarely, skip-bead dihedrals to set the relative
   plane of two rigid parts. Measure such candidates with `measure_bonded_terms` before choosing.
5. **No dihedral without its angles** (proper or improper). Before adding i-j-k-l, i-j-k and j-k-l
   must each be present as an angle term, **or** be replaced by a bond/constraint between the angle's
   outer beads (i-k or j-l), which closes a triangle. No other substitute counts. A dihedral needing
   a near-linear angle gets type 10 on that angle, or a different quadruplet. The estimator sets type
   10 on any angle in a listed dihedral with at least 1 % of its AA distribution at ≥ 140°. That test
   is broader than the `near-linear` flag, so an angle can get type 10 without being flagged.
   When no dihedral runs through a type-10 angle any more (its dihedral was removed), set it back to
   type 1 in the same edit: run the estimator on that angle alone (no dihedral in its targets) and
   paste its line, so the reference and k are the plain harmonic estimates (type 10 raised k and may
   have moved the reference to 150°).
6. Flat torsions never get a proper dihedral. Multimodal terms follow the order in `martini_rules.md`
   ("Multimodal distributions").

Put the targets and a short comment explaining each choice (and what was deliberately left out) in the
estimator cell, run `bonded_estimator`, and print the footer. Keep `show=False` on the estimator; its
per-dihedral fit figures are saved as `dihedral_fit_<quadruplet>.svg`.

The itp is written from the footer once, in iteration 1. From iteration 2 on, use the estimator only to
get values for new terms (list just those in its targets), and paste them into
`CG_WAT/initial_CG.itp` by hand with a comment, as in step 5.

### 4. Build and run
- Write the itp. `shaker.write_initial_CGitp()` writes an initial .itp. You can apply further changes
  manually by opening and editing the file.
- Build the water box once (`shaker.prepare_setup_water(..., run_dir="CG_WAT")`), then run
  `run = shaker.runSim(run_dir="CG_WAT")`. Always pass `run_dir` and never `os.chdir` for a run:
  `runSim` deletes the previous run's files in that folder first, and it refuses to start (deleting
  nothing) if `memion_2.gro` or `topol.top` isn't there. Relative paths in the other arguments are
  taken from `run_dir`.
- Every run is checkpointed to `CG_WAT/iter_N_<stamp>/`. Keep all of them: don't pass `keep_last`
  (the default, -1, keeps everything) and never delete an `iter_*` folder. Their `run.json`
  (stability, written by `runSim`) and `metrics.json` (scores, step 5) are the iteration history.
- A run that fails once minimization's mdrun has started is kept too, as `CG_WAT/failed_N_<stamp>/`
  (N continues the numbering: `iter_0`, `iter_1`, `failed_2`, `iter_3`), and `runSim` still raises:
  an mdrun that crashes, hits a fatal error or hangs, or a later `grompp` that fails on what a
  blown-up stage left. It holds the itp, the logs, `gmx_run.log`, the crash files and a `run.json`
  with `ok` false and `failed` (stage and reason). It counts as an iteration whose stability failed
  (step 6): read its logs, fix the itp (step 5, near-linear instability) and run again. Don't
  analyse it; it has no trajectory. `iteration_history` lists it, `list_iterations` doesn't. An
  error in minimization's `grompp` leaves no folder: fix the input and rerun.
- `run` holds the result: `run["ok"]` (every stage ✓), `run["stages"]` (per stage: finished,
  steps, LINCS warnings, stopped early, crash files, flags) and `run["itp_sha256"]` (the itp the
  production read, also saved in the `iter_*` folder). Don't edit the itp while a run is going.
- **Before each run**, check the close non-neighbour pairs from step 3 against the itp: any pair
  closer than ~5.5 Å that is neither bonded nor spanned by an angle feels full LJ. In iteration 1
  that's expected, and in iteration 2 as well if the angle spanning it is multimodal; include those
  pairs in the comparison targets and check them first.
- Watch `CG_WAT/runSim.status`. Its first line is `runSim · running <stage>`, `runSim · done` (with the
  new `iter_*` folder) or `runSim · failed <stage>` (with the reason and, for a crash, the
  `failed_*` folder), plus a timestamp; the finished
  stage lines follow. Note the time before starting the `runSim` cell and only trust a status written
  after it: until the queued cell actually starts, the file still shows the previous run. A `running`
  line whose timestamp and `gmx_run.log` stop changing means the kernel died.

### 5. Compare and refine
- After each run, re-measure AA and CG with the **comparison** targets (parameterized terms plus
  emergent observables such as end-to-end distances and unparameterized dihedrals). From iteration 1
  on, include all candidate angles and dihedrals so the next stage can be chosen from their CG
  distributions. For a rigid unit, also include its pairs and a hinge's improper (the fold). They
  are fixed, so a ✗ or `mean-off` there points at the frame or at the unit itself, not at a missing
  term. For a divide-and-conquer construction, include its terms, a few pairs between the two fragments
  and each dummy's position relative to the other frame's plane: the dihedrals `p-x-a-Db` and
  `q-y-b-Da`, with `p` and `q` another bead of that frame. The survey doesn't list these, because they
  run through a dummy. Decide from this whether the link needs another term (`martini_rules.md`).
- Run `plot_bonded_distributions(AA_bonded, CG_bonded, prev_bonded, labels=["AA", "CG", "Prev. CG"])`
  and read its report: per term mean ± sd, Δ, OC, W, a ✓/⚠/✗ mark, `mean-off`, hints (with the AA
  peak positions for `multimodal`), and for Prev. CG which terms got better or worse.
  `only_flagged=True` lists only the problem terms.
- Recompute SASA (`run_SASA("CG_Simulated", ...)`, `plot_sasa_dir()`) and the overlap matrix
  (`assess_overlap_matrix`, which prints the mean OC, the worst beads and the worst pairs; its
  `oc["summary"]["pairs"]` gives each pair's AA and CG mean distance, so `delta` > 0 means the CG
  beads sit too far apart). For the data alone, pass `outfile=None, show=False` and ignore `fig`.
- Record the iteration:
  `shaker.record_iteration("CG_WAT", note="<what changed>", overlap=oc, bonded=(AA_bonded, CG_bonded), sasa=sasa_values)`.
  It prints the history table (SASA %, mean overlap, bonded ✓/⚠/✗ counts, note) for every iteration.
  `shaker.iteration_history("CG_WAT")` returns the same history as data, including each term's
  status and OC and each bead's mean overlap per iteration. Use it to see which terms a change moved
  (the counts can hide a term that got worse while another got better), and for step 6.

Diagnose before changing anything. Typical fixes, in order of preference:
1. **Missing term.** A 1-3 pair pulled together by LJ gets the angle spanning it. Switch to a 1-3
   bond/constraint only if the angle doesn't hold it (still ✗ or `mean-off` in the next run) or the
   estimator capped that angle's k (`capped from k=…` comment). Explicit exclusions are a last resort:
   use them sparingly, only when neither can fix the problem, and justify each one in a comment.
   An unmatched angle or torsion that is stiff in AA gets its term at the matching stage from step 3
   (obvious angles in iteration 2, other angles and dihedrals from iteration 3, dihedrals only once
   their angles are in place).
2. **Systematic offset.** When the CG mean is off, shift the reference value by the offset and keep k.
3. **Width mismatch.** Scale k by (σ_CG/σ_AA)².
4. **Near-linear instability.** When a run shows it (crash, LINCS warnings) or a dihedral is added
   through a near-linear angle, move that angle to restricted bending (type 10) or choose another one.
   If the run became unstable and no such angle explains it, or type 10 didn't help, go back to the
   last itp whose run was stable (it has run already, so plan from its results), and don't build the
   unstable itp again. If it differed from that itp by one change, don't make that change again, not
   even by a smaller step. If by several, a crash doesn't tell which one caused it: bring them back one
   at a time, and leave out any that is unstable on its own. The unstable runs still count toward the
   10 iterations.

Don't let a term oscillate: its reference or k may change direction once (up, then down), never back
a second time, and a term removed in an earlier iteration isn't added again (replacing a term within
one change is fine). Nor refine a term again when its last two refinements each moved its OC by less
than 0.02: something else holds it. A failing term with no move left counts as nothing left to change
(step 6).

Make manual changes **directly in `CG_WAT/initial_CG.itp`**, with a comment on each edited line giving
the iteration, the observation, and the fix. One logical change per iteration where possible.
The writer cell only writes when `initial_CG.itp` is missing. To regenerate from the notebook, delete
the file first; that discards all hand edits (earlier versions stay in `CG_WAT/iter_*`).

### 6. Stop and report
Stop when all of these hold, or after **10 iterations**, or as soon as one of them still fails and
these rules leave no change that could fix it (in the last two cases, report what's left and what you
tried):
- every stage line of the last `runSim` (in `CG_WAT/runSim.status`) ends in ✓, i.e. `run["ok"]`: no
  LINCS warnings, no early stop and no crash files;
- CG SASA ideally ✓ (within 5 % of AA), at most ⚠ (within 10 %). ⚠ is acceptable **only** once you
  have seen that no further change to the bonded parameters improves SASA while still following
  every other rule in this skill and in `martini_rules.md` (stages, caps, no dihedral without its
  angles, no bond-length scaling for SASA, unimodal terms ✓/⚠ and not `mean-off`). That includes
  having no change left to try under these rules. Say so in the report, with the changes you tried
  and why each was rejected (from `iteration_history`). ✗ (beyond 10 %) is never a stopping point;
  if the mapped model was already ✗ in step 2, you should have stopped there;
- every **unimodal** term, and every multimodal dihedral, is ✓ or ⚠ (OC ≥ 0.65) and not `mean-off`
  (CG mean within one AA sd; the report ignores shifts smaller than the bins resolve, and never marks
  a `flat` or `multimodal` torsion `mean-off`, so those are judged by their OC only). Terms entirely
  inside a rigid unit you built with virtual sites don't count, except a hinge's improper: the frame
  fixes them and no term can correct them. Nor do angles inside a triangle of three constraints, for
  the same reason. Nor does a dihedral, whatever its shape, with one of its own two angles
  `near-linear` in AA (mean > 150° or p99 > 170°): through a near-straight angle its value is mostly
  noise, no proper dihedral can go across that angle, and another quadruplet measures the same motion.
  List the ones that are ✗ or `mean-off` in the report (✗ only for that dihedral);
- the mean overlap of the overlap matrix is at least **0.50**, the normally tolerated minimum.
  Higher is better; 0.50 is a floor, not a target;
- the mean overlap in the `record_iteration` table improved by < 0.01 over the previous iteration, or
  you have no further change to make under these rules. Don't run the same itp again just to measure
  the plateau: it would only repeat the result.

If you stop at the 10-iteration limit, or with nothing left to change, while a criterion still fails
(SASA ✗, mean overlap below 0.50, a unimodal term ✗ or `mean-off`, an unstable run), report the model
as not acceptable yet, with why you stopped (the limit, or nothing left to change) and what's left;
don't present it as finished. Running the same itp again
won't fix it. The model to use is the last itp whose run was stable, unless an earlier stable itp is
clearly better: its SASA is in the same band (within 5 %, within 10 %) or a better one, its mean overlap isn't
below 0.50 where the last one's is, and either more of the last one's failing terms reach OC ≥ 0.67 in it than
terms fail only in it, or with the same failing terms its SASA band is better or its mean overlap is at least 0.01
higher. Name it in the report and leave it at `CG_WAT/initial_CG.itp`.

An overlap plateau never overrides an open unimodal ✗/`mean-off` term. Before calling such a term
unfixable, measure up to 3 alternative coordinates for the same degree of freedom (all that exist,
skip-bead terms first) with `measure_bonded_terms`, try each one the rules allow in the fix order of
step 5, and record in the report why each was rejected. An alternative you measure this way counts
toward the unimodal-term criterion only once you give it a term; until then, list it in the report if
it's ✗ or `mean-off`.

Terms the report hints as `multimodal` follow `martini_rules.md` ("Multimodal distributions"). Angles
and distances left with a mean/sd term are exempt from the overlap criterion; say so in the report. A
multimodal dihedral isn't: a proper dihedral with several terms can fit its peaks.

Finish with:
- a markdown results cell in the notebook: the `record_iteration` history table (change, SASA %, mean
  overlap, bonded counts) and remaining caveats;
- scratch cells deleted and the final itp at `CG_WAT/initial_CG.itp`;
- a short report to the user: the final terms and why, the iteration history, what's left, and anything
  they need to check (leftover cells). For a rigid unit, include its frame, the worst site's
  reconstruction error (p95 / max, Å) and whether the unit is borderline.
