# SHAKER quick reference (for agents)

Checked against branch `FriendlyAGI` @ `4e3c229`. `import shaker`. If a signature here looks wrong,
read the docstring (`help(shaker.fn)`); they are kept current.

## Start every notebook with
```python
shaker.set_options(
    show=False, progress=False
)  # no figures or progress bars in cell output
```
- `show`: figures are still **saved** (SVG by default); only notebook display is off.
- `progress`: all progress bars (mapping, measuring, overlap, alignment).
- `verbose` (default True): SHAKER's own text reports. Keep it on: they are the cheap way to read
  results. `set_options(verbose=False)` leaves only warnings and errors.
- Any function argument passed explicitly (`show=`, `verbose=`) overrides these.
- `with shaker.set_options(...):` applies the settings only inside the block and restores the
  previous ones on leaving it (even after an error). Use it when working in a session that isn't
  yours, so the user's settings stay as they were.
- With `show=False`, every figure is closed once saved (also when saving fails); none are left open.

## Data conventions
- Mapping: `{RESNAME: {BEAD: {"type": "SN3a", "charge": 0, "atoms": [...]}}}`. Bead order = itp
  index order. Repeating an atom name in `atoms` weights the COG (intended).
- Bead size from the first letter of the type: R (default), S, T, U = virtual (0 radius, 0 heavy atoms).
- Units: measurement dicts and reports use **Å** for distances; itp text uses **nm**. Angles and
  dihedrals in degrees; dihedrals in [-180, 180].
- Default histogram bins: distances 0–50 Å (0.2 Å), angles 0–180° (2°), dihedrals ±180° (2°).
  Values outside the bins trigger a warning naming the term; pass `bins_dist=` etc. to widen.
- Quality marks (bonded, overlap): ✓ OC ≥ 0.80, ⚠ ≥ 0.65, ✗ below. SASA: ✓ within 5 % of AA,
  ⚠ within 10 %, ✗ beyond. OC marks are judged on the 2-decimal value shown; SASA marks on the
  exact deviation, so a value shown as 5.0 % can be ⚠.

## Functions (notebook order)
| call | does | returns / writes | notes |
|---|---|---|---|
| `map_aa2cg(gro, xtc, mapping, outname="cg_mapped")` | COG-maps the AA trajectory | writes `cg_mapped.gro/.xtc`, `cg_mapped_mapping.log`; returns None | slow (~1 min per 25k frames). Report: heavy atoms vs beads per residue |
| `bead_neighbours(gro, mapping, resname)` | how the beads are connected, from AA bonds | dict: `neighbours` `{bead: [neighbours]}`; `links`, one per neighbouring pair: `beads`, `kinds` (`direct`, `shared_atom`, `via_unmapped`), `linker_atoms`; `rings`; `angles`, `dihedrals`, `skip_angles` (tuples); `dummies` `{dummy: [frame beads]}` (type-U beads, left out of all the rest) and `dummy_links` (`dummies`, linking `beads`, `kinds`: links between two dummies' frames, left out of `neighbours`/`links`). Pairs and paths once each, sorted by mapping order. **Prints** each bead's neighbours (dummies: their frame), the dummy links, bead rings, link counts, the beads joined through each unmapped atom group and the candidate counts | needs only the AA structure, fast. Neighbours = candidate bonds/constraints; 3-bead rings = triangles. Beads joined only through the same unmapped atoms are all mutual neighbours and form a 3-bead ring that is not a triangle; that's expected, not a mapping error. Dummies mean divide and conquer (rules) |
| `rigid_units(u, resname, survey, beads=None)` | fused rigid units (3-bead rings sharing a bead), checked on the mapped trajectory | list of dicts, one per unit: `beads`, `rings`, `status` (`rigid`: every pair sd ≤ 0.10 Å; `borderline`: largest ≤ 0.15; `flexible`: above), `max_sd`, `pair_sd` (`{"A-B": sd}`, Å), `attached` (bead, to, max_sd, status), `inside_terms` (the survey's angles, dihedrals, skip_angles within the unit); **prints** a summary | `u` = mapped trajectory, every residue named `resname`, made whole (PBC). sds from raw distances (0.2 Å histograms widen sds this small). `beads=[...]` measures that group as one unit (e.g. a unit plus attached beads); `[]` = no units |
| `render_2dMapping(pdb, resname, mapping, rotate=, mirror=)` | 2D mapping drawing | returns the **Path** of `cg_overlay.svg` (always written) | for the human |
| `render_mapping`, `render_connely_surface`, `render_ensemble` | nglview widgets | widget | for the human only; skip |
| `run_SASA(name, gro, xtc, resname, isCG=, mapping=)` | `gmx sasa` into `./SASA/<name>/` | files; gmx output in `gmx_sasa.log` | slow on long AA trajectories. Fails with the log tail in the error |
| `plot_sasa_dir()` | reads `./SASA/*/SASA.xvg` | `(fig, ax, [(name, mean_nm2, sd), ...])` sorted by folder name; saves `SASABar.svg`; **prints a report** | look values up by name, not position |
| `sasa_summary(root="./SASA", reference="AA")` | the same numbers and marks, no figure | list of dicts sorted by folder name: name, mean, sd (nm²), delta (nm²), pct (% of the reference), status (✓/⚠/✗); delta, pct, status are None for the reference and when it is absent; **prints** `plot_sasa_dir`'s report | `record_iteration(sasa=...)` takes these records or `plot_sasa_dir`'s items |
| `bonded_estimator(u, resname, dist_tgts, ang_tgts, harm_dihed_tgts, imp_dihed_tgts, use_indices=True, virtual_sites=None)` | Boltzmann-inversion estimates | **str** (itp sections) | rules below. Saves one `dihedral_fit_<B1-B2-B3-B4>.svg` per proper dihedral; `outfile=None` to skip. `virtual_sites`: beads built as sites (no constraint to them) |
| `write_initial_CGitp(resname, mapping, filename="initial_CG.itp", header=, footer=)` | writes the itp | file (overwrites) | the stock notebook guards it with `if not exists`. Writes a bead's `mass` if the mapping has one; a type-U (dummy) bead always gets mass 0 |
| `prepare_setup_water(cg_gro, n_mols=1, box_size=4, run_dir=)` | insert, solvate, neutralise, NaCl | `topol.top`, `memion_2.gro` in `run_dir` (default cwd; created if missing); gmx output in `gmx_setup_water.log` there | run once. Relative paths (`cg_gro`, `structure_itp="initial_CG.itp"`) are taken from `run_dir`; raises if either file is missing. `topol.top` `#include`s the itp by absolute path |
| `runSim(prodOPT="-pin on -nt 8", keep_last=-1, run_dir=)` | min → rel (10 ns) → prod (200 ns) in `run_dir` (default cwd) | `m/r/p.*`, `pbc.pdb/.xtc`, `runSim.status`, new `iter_N_<stamp>/` with `run.json`; returns `{'ok', 'stages', 'itp_sha256', 'run_dir', 'iter_dir'}`; a crashed mdrun leaves `failed_N_<stamp>/` and raises | see "Running simulations" |
| `list_iterations(run_dir)` | checkpoint folders | `[Path, ...]` oldest → newest | each holds itp, `pbc.pdb/.xtc`, `run.json`, `mapping.json` (if passed), `metrics.json` (if recorded); crashed runs (`failed_*`) aren't listed |
| `measure_bonded_terms(u, resname, dist_tgts, ang_tgts, dihed_tgts, stride=1)` | histograms | `{'distances'/'angles'/'dihedrals': {'bins','hist','targets'}}` | `hist[i]` is a density over bin centres for `targets[i]`. **No PBC handling**: use PBC-fixed trajectories |
| `describe_distribution(bins, hist, kind)` | shape of one histogram; `kind` = `"distance"`, `"angle"` or `"dihedral"` | `{'mean','sd','p01','p99','peaks','flags'}`; `peaks` = `[{'position','weight','sd'}, ...]` by position; `flags` from multimodal, flat, planar, near-linear | pass `meas[cat]["bins"], meas[cat]["hist"][i]`. Same flags as the bonded report's hints. `p01`/`p99` are None for dihedrals. `near-linear` = mean > 150° or p99 > 170° (not the estimator's type-10 test) |
| `plot_bonded_distributions(AA, CG, [prev], labels=, colors=)` | comparison figure | `fig`; saves `cleanbonds.svg`; **prints a report** | datasets must share targets and bins. `only_flagged=True` lists only ⚠/✗/mean-off terms |
| `compare_bonded(AA, CG, prev=None)` | the bonded report's per-term comparison, as data | list of dicts, one per term: `type`, `term`, `ref_mean`, `ref_sd`, `mean`, `sd`, `delta`, `oc`, `w`, `status` (✓/⚠/✗), `mean_off`, `hints`, `peaks` (AA); with `prev` also `prev_oc`, `prev_status`, `change` (`better`/`worse`/`same`) | no figure, no printing. Same numbers as `plot_bonded_distributions`' report. Dicts must share targets and bins |
| `assess_overlap_matrix(u_aa, u_cg, resname)` | all bead-pair distance overlap | `(oc, fig, axes)`, `oc = {'matrix','overlaps','pairs','bead_names','summary'}`; `summary` = mean_oc, counts per mark, beads (bead, oc, status; worst first), pairs (pair, oc, status, ref_mean/ref_sd = AA Å, mean/sd = CG, delta = CG − AA, mean_off; worst first); saves `overlap_matrix.svg`; **prints a summary** | PBC-correct. For the data alone: `outfile=None, show=False`, ignore `fig`. delta > 0: the CG beads sit too far apart. `print_matrix=True` adds the full N×N matrix (grows with N²) |
| `record_iteration(run_dir, note=, overlap=oc, bonded=(AA, CG), sasa=sasa_values)` | stores this iteration's scores: SASA %, mean overlap, overlap per bead and per pair, bonded counts and the `compare_bonded` per-term records | `metrics.json` in the latest `iter_*` (returns its path); **prints the history table** | nothing is re-measured; call after the analysis of each run. Calling it again overwrites the latest folder's `metrics.json` (new timestamp, and the note you pass) |
| `iteration_history(run_dir)` | everything `record_iteration` stored, per iteration | list of dicts, oldest first, crashed runs (`failed_*`) included: `iteration`, `dir`, `run` (from `run.json`: `ok`, `stages`, `itp_sha256`; `failed` for a crash), plus `note`, `recorded`, `sasa_pct`, `sasa_reference`, `overlap_mean_oc`, `overlap_beads` (`{bead: mean OC}`), `overlap_pairs` (`{"A-B": OC}`), `bonded` (counts), `terms` (`compare_bonded` records) | unrecorded iterations have only `iteration` and `dir`. Pruned iterations (`keep_last`) are gone with their metrics: keep all |
| `align_mol_to_single_traj(gro, xtc, selection=, align_selection=)` | aligns all copies onto one | writes `aligned_molecules.xtc`, `reference_molecule.gro`, `average_molecule.gro` in the cwd; returns None | first step for virtual sites; `align_selection="name " + unit beads` |
| `vsite_frames(u, resname, beads, average, survey=None, kinds=("hinge", "triangle"), top=5)` | scores every frame that could build the unit `beads` | list of dicts (buildable first; then hinges before triangles, and hinges sharing a diagonal first; then by `worst_p95` to 0.001 Å, `max_side_sd`, `mean_side_sd`): `kind`, `frame` (pass as `frame_names`; hinge `[a, b, c, d]`, shared edge b-c), `sites`, `constraints` (frame pairs, written by the generators), `improper` (hinge), `diagonal` (hinge: shared edge is a diagonal of the four, \|fold\| > 90°), `buildable`, `problem`, `error` (`{site: {average, mean, p95, max}}`, Å), `worst_p95`, `worst_max`, `side_sd`, `max_side_sd`, `mean_side_sd`, `equilateral` (shortest/longest side), `max_angle`, `inside` (triangle: sites inside it), `funct` (triangle), `fold` (hinge: mean, sd of the improper), `attachments_on_frame`, `attachments_as_sites` (with `survey`); **prints** the best `top` per kind | `u` = mapped trajectory; `average = md.Universe("average_molecule.gro")`. Same maths as the generators; a hinge is buildable iff `generate_virtual_sitesN` accepts every site. Nothing written |
| `generate_virtual_sites3(u, frame_names, selection=, mass_split=, mapping=, resname=)` | 3-bead-frame vsites (+ the triangle's constraints, exclusions) | `(lines, mapping_copy_or_None)` | `u = md.Universe("average_molecule.gro")`. Pass `selection="name " + unit beads`: only beads in `selection` get sites, exclusions and masses (`mass_split="equal"`: each frame bead keeps its own mass plus an equal share of the sites', sites 0; a dummy adds nothing). The returned copy holds the masses; `mapping` is not changed |
| `generate_virtual_sitesN(u, frame_names, selection=, include_constraints=False, include_exclusions=True, mass_split=, mapping=, resname=)` | vsiten weights (+ frame constraints, exclusions) | `(lines, mapping_copy_or_None)` | 2–4 frame beads; fails if a site isn't within the frame (then use a triangle). Same `selection`/mass behaviour as above. `include_constraints=True` writes the frame constraints (hinge `[a, b, c, d]`: a-b, a-c, b-c, b-d, c-d); a hinge's improper comes from the estimator. For a dummy: frame = its frame, `selection` = frame + dummy, `include_exclusions=False`, no `mass_split` |

Every figure function takes `outfile=` (no extension → SVG; `"x.png"` → PNG; `None` → don't save;
existing files are overwritten) and `transparent=True`. To look at a figure, save a scratch PNG copy
and delete it afterwards (see SKILL.md); the SVGs are the user's.

## Running simulations
- Pass `run_dir="CG_WAT"` (default: the current directory). It must hold `memion_2.gro` and
  `topol.top`; otherwise `runSim` raises before touching anything. GROMACS runs there and every file
  stays there; relative paths in other arguments are taken from it. Runs in different folders don't
  interfere (two at once in threads was tested).
- `runSim` blocks until done. It **first deletes** the previous run's `m.*`, `r.*`, `p.*`, `pbc.*`,
  `step*`, `crash*` in `run_dir` (`cleanOldRun=True`). Earlier results survive only in `iter_*` and
  `failed_*`.
- GROMACS output goes to `gmx_run.log` in `run_dir`; the cell shows one line per stage:
  ```
  runSim · output → gmx_run.log
    min    3491 steps   Fmax 24.8 (target 10)   ✓
    rel    ETA 20:05 (~1 min) · 25 · 50 · 75        10.0/10.0 ns   16304 ns/day   0:00:53   ✓
    prod   ETA 20:14 (~9 min) · 25 · 50 · 75        200.0/200.0 ns   31733 ns/day   0:09:05   ✓
  ```
  `⚠` flags: `did not finish`, `stopped early` (fewer steps than planned, e.g. `-maxh`),
  `N LINCS warnings`, `N crash files` (`step*.pdb`/`crash*` the stage wrote). Minimization stopping
  above Fmax 10 at machine precision is normal.
- Returns the same as data: `ok` (every stage ✓), `stages` (`min`/`rel`/`prod` → `finished`,
  `nsteps`, `steps_done`, `dt`, `ns_per_day`, `wall_s`, `stopped_early`, `lincs_warnings`, `fmax`,
  `emtol`, `crash_files`, `flags`), `itp_sha256` (`{file: hash}` of the `*.itp` in `run_dir` as the
  production read them; those versions are what `iter_*` keeps), `run_dir`, `iter_dir`. `ok`,
  `stages` and `itp_sha256` are saved as `iter_*/run.json`.
- Failures raise with the last lines of GROMACS output in the message; the stage line ends `✗ failed`.
- **A crashed run is kept.** A failure from minimization's mdrun to the end of production is the
  run's: an mdrun that crashes, hits a fatal error or hangs, or the `grompp` of relaxation or
  production. The last is how a run that blew up usually shows: its mdrun ends with exit status 0,
  crash files and coordinates that aren't numbers, and the next `grompp` fails on them. `runSim`
  first saves `failed_N_<stamp>/`, N continuing the iteration numbers (`iter_0`, `iter_1`,
  `failed_2`, `iter_3`), then raises as above; the error's note names the folder. It holds the itp(s)
  the stage read, the logs of the stages whose mdrun started, `gmx_run.log`, the crash files,
  `mapping.json` (if passed) and `run.json`: `ok` false, `failed` (`{"stage", "reason"}`, the reason
  ending with GROMACS's fatal error) and the `stages` so far, the failed one flagged `did not finish`
  or `grompp failed`. Nothing is kept for minimization's `grompp` (the inputs: it fails again on
  rerun), the trajectory cleanup, Ctrl-C, or when nothing would be checkpointed (`keep_last=None`,
  `cleanTraj=False`). A missing `memion_2.gro`, `topol.top` or MDP file raises before anything is
  deleted. `keep_last=N` also prunes the `failed_*` folders older than the oldest `iter_*` it keeps.
- **`runSim.status`** in the run folder tracks the run without the notebook. First line:
  `runSim · running <stage>`, then `runSim · done   <time>   → iter_N_<stamp>` or
  `runSim · failed <stage>   <time>   <reason>` (plus `→ failed_N_<stamp>` when kept); below it, the
  finished stage lines as above.
  Note the time before starting the `runSim` cell and only trust a status written after it: until a
  queued cell actually starts, the file still shows the previous run. A `running` line whose
  timestamp and `gmx_run.log` stop changing means the kernel died.
- A hung mdrun is killed after `hang_timeout=600` s without output, or 30 s after a `Fatal error`.
- Short test run: `runSim(prodOPT="-pin on -nt 8 -nsteps 5000")`. Wall-time cap: add `-maxh 2`.
- `stream_gmx=True` shows raw GROMACS output instead (floods the cell; avoid).

## Reading the reports
Bonded (`plot_bonded_distributions`), second dataset in full, further ones as changes:
```
Bonded: CG vs AA
                      AA mean ± sd  CG mean ± sd      Δ
distances (Å)
  WR1-LWR             13.90 ± 1.00  12.70 ± 1.80  -1.20  OC 0.60  W 1.25  ✗ mean-off
angles (°)
  WR5-WR6-WR7          161.5 ± 6.6  154.4 ± 10.1   -7.1  OC 0.64   W 7.2  ✗ mean-off  near-linear
5 terms: 2 ✓  1 ⚠  2 ✗, 2 mean-off

Prev. CG vs AA: 5 terms: 3 ✓  2 ⚠  0 ✗, 0 mean-off
  CG worse:  WR1-LWR ✓→✗ (OC 0.84→0.60), ...
  CG better: WR1-WR2 ⚠→✓ (OC 0.76→0.95)
```
- `mean-off`: |Δ mean| > the reference's sd (a shifted peak even if OC looks fine). Shifts smaller than the
  bins resolve (bin width / √12: 0.06 Å, 0.6° by default) don't count, and a dihedral that is `flat` or
  `multimodal` in the reference never gets it: its mean has no meaning.
- Last column: hints about the AA shape, the flags of `describe_distribution`. `multimodal` comes
  with the AA peak positions, e.g. `multimodal (-119, +121)`. `near-linear` is always shown; the
  others only on ⚠/✗ terms.
- Dihedral mean, sd, Δ and W are circular (-179° vs 179° are 2° apart).
- Plot annotations show the same OC/W numbers.

Overlap (`assess_overlap_matrix`): mean OC, pair counts, per-bead mean OC (worst first), up to 5
worst non-✓ pairs, each with its CG − AA mean distance in Å (> 0: too far apart). Beads with low mean OC point at where the 3D shape is off.

SASA (`plot_sasa_dir`, `sasa_summary`): mean ± std per folder, and vs `AA`: Δ nm², %, mark.

## Iterating
1. Edit the itp in the run folder (numbers in nm / degrees / kJ mol⁻¹).
2. `runSim()` → new `iter_N`.
3. Measure CG, `plot_bonded_distributions(AA, CG, prev)` (prev from `list_iterations(...)[-2]`),
   `run_SASA("CG_Simulated", ...)` + `plot_sasa_dir()`, `assess_overlap_matrix(...)`.
4. `record_iteration(run_dir, note="what you changed", overlap=oc, bonded=(AA, CG), sasa=sasa_values)`:
   ```
   iter  SASA %  overlap  bonded ✓  ⚠  ✗  note
      3  98.5 ✓     0.82        28  8  3  re-anchor on WR5-WR7 axis
      4  98.6 ✓     0.83        30  6  2  WR5-WR7 r0 0.472 -> 0.480
   ```
   Iterations never recorded show "–". SASA defaults to the `CG_Simulated` entry vs `AA`.

## Estimator rules (`bonded_estimator`)
- Bond k > 25000 → written as a constraint.
- Angle k capped at 250 (original k in a comment).
- Angle in a listed dihedral with at least 1 % of its AA distribution at ≥ 140° → type 10
  (restricted bending), k ×1.1; if θ0 > 150° also k ×1.2 and θ0 capped at 150° with a warning comment
  (pick another dihedral). This is broader than the report's `near-linear` hint (mean > 150° or
  p99 > 170°): an angle can get type 10 without the hint.
- Impropers: harmonic (type 2), k capped at 250. Proper dihedrals: fitted, type 9 (several terms).
- A bond to a bead in `virtual_sites` is never a constraint: above 25000, k is capped at 25000 with a
  `kept as a bond (virtual site), capped from k=…` comment.
- `use_indices=True` numbers beads by their order in `cg_mapped.gro` (= mapping order); names kept
  as comments. Default is names.

## Gotchas
- MDAnalysis "Failed to guess the mass for atom types …" warnings are harmless.
- A constraint involving a virtual site is a fatal grompp error ("virtual sites involved in
  constraints"); bonds, angles and dihedrals through one are fine. An itp may hold two
  `[ constraints ]` sections (estimator footer + a generator's frame constraints); grompp accepts that.
- `prod.mdp`: RF electrostatics, eps_r 15, v-rescale / Parrinello-Rahman, `lincs_order 4`, no
  `verlet-buffer-tolerance`. Conserved-energy drift in the log is normal for this setup.
- `run_SASA` (`dir_out="."`), `plot_sasa_dir` (`root="./SASA"`) and figure `outfile`s default to the
  current directory; pass paths to use another. `runSim` and `prepare_setup_water` take `run_dir`.
