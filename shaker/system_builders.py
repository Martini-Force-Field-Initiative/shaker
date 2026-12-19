"""GROMACS simulation setup and execution."""

import contextlib
import hashlib
import json
import os
import re
import select
import shlex
import shutil
import signal
import subprocess
import sys
import time
import warnings
from datetime import timedelta
from importlib.resources import files
from pathlib import Path

import MDAnalysis as md
import numpy as np

from .helper import _gmx
from .options import _resolve
from .overlap import _bead_means
from .plot import _sasa_status, _table, compare_bonded

# runSim's run folders: iter_N_<stamp> (finished) and failed_N_<stamp> (mdrun
# failed); N counts both.
_RUN_RE = re.compile(r"^(iter|failed)_(\d+)_\d{8}_\d{6}$")
# runSim stage prefixes (-deffnm) and their display names.
_STAGES = {"m": "min", "r": "rel", "p": "prod"}
_EM_INTEGRATORS = ("steep", "cg", "l-bfgs")


def prepare_setup_water(
    initial_structure,
    structure_itp="initial_CG.itp",
    n_mols=1,
    box_size=4,
    FFitp=None,
    SolvITP=None,
    IonsITP=None,
    resname=None,
    NaCL_Conc=0.15,
    gmx_loc="",
    run_dir=None,
):
    """
    Prepare a solvated Martini 3 simulation system for a coarse-grained molecule.

    This function builds a solvent box, inserts `n_mols` copies of the solute,
    solvates with water, neutralizes the system, and adds NaCl to reach
    a target concentration. It writes a minimal `topol.top` and produces GROMACS
    coordinate/tpr suitable for subsequent MD.

    Parameters
    ----------
    initial_structure : str or Path
        Solute structure file (typically a CG .gro or .pdb) used as the template
        for insertion.
    structure_itp : str, optional
        ITP filename (or path) describing the solute topology included in `topol.top`.
        Default is "initial_CG.itp".
    n_mols : int, optional
        Number of solute copies to insert into the simulation box. Default is 1.
    box_size : float, optional
        Cubic box edge length in nm passed to `gmx insert-molecules -box`.
        Default is 4.
    FFitp : str or Path, optional
        Martini force-field ITP file. If None, the SHAKER-distributed default is used.
    SolvITP : str or Path, optional
        Martini solvent ITP file. If None, the SHAKER-distributed default is used.
    IonsITP : str or Path, optional
        Martini ions ITP file. If None, the SHAKER-distributed default is used.
    resname : str, optional
        Residue name of the solute, used in the `[ molecules ]` section of
        `topol.top`. If None, it is read from `initial_structure`.
    NaCL_Conc : float, optional
        Target NaCl concentration (mol/L). Default is 0.15. Converted to a
        number of Na+/Cl- pairs from the water in the box: each Martini W
        bead stands for 4 water molecules, and pure water is 55.5 M.
    gmx_loc : str, optional
        Folder of the GROMACS executable, e.g. "/usr/local/bin". Default ""
        uses the `gmx` on the PATH.
    run_dir : str or Path, optional
        Folder to build the system in (created if missing), e.g. the
        tutorials' `CG_WAT`. Default: the current directory. Relative paths
        in the other arguments are taken relative to it, as if you had
        changed into it.

    Raises
    ------
    FileNotFoundError
        If `initial_structure` or `structure_itp` does not exist.

    Notes
    -----
    The setup procedure performs the following steps:

    1. Generate a topology file.
    2. Insert `n_mols` copies of `initial_structure` into a cubic box (`gmx insert-molecules`).
    3. Solvate the box with Martini water using ``gmx solvate``.
    4. Neutralize the system with counterions using ``gmx genion``.
    5. Add additional NaCl to reach the target concentration.

    Everything is written to `run_dir`: `topol.top`, `memion_2.gro` (the
    input of `runSim`), the intermediate files, and all GROMACS output, in
    `gmx_setup_water.log` (overwritten on each call).
    """

    ## normalize paths
    run_dir = _run_dir(run_dir, must_exist=False)
    initial_structure = (run_dir / initial_structure).resolve()
    structure_itp = (run_dir / structure_itp).resolve()
    for path in (initial_structure, structure_itp):
        if not path.is_file():
            raise FileNotFoundError(
                f"{path} not found (relative paths are taken from run_dir)."
            )
    run_dir.mkdir(parents=True, exist_ok=True)
    gmx = _gmx(gmx_loc)

    ## Pick itps and mdps.
    if FFitp is None:
        FFitp = files("shaker.data.itps") / "martini_v3.0.0.itp"
    if SolvITP is None:
        SolvITP = files("shaker.data.itps") / "martini_v3.0.0_solvents_v1.itp"
    if IonsITP is None:
        IonsITP = files("shaker.data.itps") / "martini_v3.0.0_ions_v1.itp"

    minMDP = files("shaker.data.mdps") / "min.mdp"
    waterbox = files("shaker.data.itps") / "water.gro"

    ## Prepare top file
    if not resname:
        with warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore", message=r"Empty box", category=UserWarning
            )
            resname = np.unique(md.Universe(initial_structure).residues.resnames)[0]

    with open(run_dir / "topol.top", "w") as topinput:
        topinput.write(f'#include "{FFitp}"\n')
        topinput.write(f'#include "{structure_itp}"\n')
        topinput.write(f'#include "{SolvITP}"\n')
        topinput.write(f'#include "{IonsITP}"\n')
        topinput.write("[system]\n")
        topinput.write("Shaker approved!\n")
        topinput.write("\n")
        topinput.write("[ molecules ]\n")
        topinput.write(f"{resname}   {n_mols}\n")

    ## Run gmx
    env = os.environ.copy()
    ## Get rid of the old runs when rerunning.
    env["GMX_MAXBACKUP"] = "-1"
    with open(run_dir / "gmx_setup_water.log", "w") as log:
        ## Create box with molecules
        _run(
            [
                gmx,
                "insert-molecules",
                "-ci",
                str(initial_structure),
                "-box",
                str(box_size),
                str(box_size),
                str(box_size),
                "-nmol",
                str(n_mols),
                "-o",
                "box.gro",
            ],
            log=log,
            env=env,
            cwd=run_dir,
        )

        ## Solvate the box
        _run(
            [
                gmx,
                "solvate",
                "-cp",
                "box.gro",
                "-cs",
                str(waterbox),
                "-o",
                "watered.gro",
                "-p",
                "topol.top",
            ],
            log=log,
            env=env,
            cwd=run_dir,
        )

        ## Neutralize
        _run(
            [
                gmx,
                "grompp",
                "-f",
                str(minMDP),
                "-c",
                "watered.gro",
                "-p",
                "topol.top",
                "-o",
                "memion.tpr",
                "-maxwarn",
                "1",
            ],
            log=log,
            env=env,
            cwd=run_dir,
        )

        _run(
            [
                gmx,
                "genion",
                "-s",
                "memion.tpr",
                "-o",
                "memion.gro",
                "-p",
                "topol.top",
                "-pname",
                "NA",
                "-pq",
                "+1",
                "-nname",
                "CL",
                "-nq",
                "-1",
                "-neutral",
            ],
            log=log,
            env=env,
            input_text="W\n",
            cwd=run_dir,
        )

        ## Add NaCl
        with warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore", message=r"Empty box", category=UserWarning
            )
            u_mem = md.Universe(str(run_dir / "memion.gro"))
        Waternumber = len(u_mem.select_atoms("resname W").residues)
        # Ion pairs for the target concentration: W beads × 4 waters each,
        # scaled by NaCl molarity relative to pure water (55.5 M).
        naclNUM = int((NaCL_Conc * Waternumber * 4) / 55.5)

        _run(
            [
                gmx,
                "grompp",
                "-f",
                str(minMDP),
                "-c",
                "memion.gro",
                "-p",
                "topol.top",
                "-o",
                "memion_2.tpr",
                "-maxwarn",
                "4",
            ],
            log=log,
            env=env,
            cwd=run_dir,
        )

        _run(
            [
                gmx,
                "genion",
                "-s",
                "memion_2.tpr",
                "-o",
                "memion_2.gro",
                "-p",
                "topol.top",
                "-pname",
                "NA",
                "-pq",
                "+1",
                "-nname",
                "CL",
                "-nq",
                "-1",
                "-np",
                str(naclNUM),
                "-nn",
                str(naclNUM),
            ],
            log=log,
            env=env,
            input_text="W\n",
            cwd=run_dir,
        )


def runSim(
    minMDP=None,
    relMDP=None,
    prodMDP=None,
    minOPT="-pin on -nt 8",
    relOPT="-pin on -nt 8",
    prodOPT="-pin on -nt 8",
    maxwarn=1,
    gmx_loc="",
    cleanTraj=True,
    cleanOldRun=True,
    mapping=None,
    keep_last=-1,
    hang_timeout=600,
    stream_gmx=False,
    verbose=None,
    run_dir=None,
):
    """
    Run a standard Martini simulation pipeline (minimization → relaxation → production).

    By default, the MDP files distributed with SHAKER are used.

    Parameters
    ----------
    minMDP, relMDP, prodMDP : str or Path, optional
        MDP parameter files for minimization, relaxation, and production MD.
        If None, the defaults distributed with SHAKER are used.
    minOPT, relOPT, prodOPT : str, optional
        Extra command-line arguments passed to `gmx mdrun` for each stage
        (e.g. "-pin on -nt 8"). GROMACS's own wall-time cap, `-maxh`, can
        be passed here too.
    maxwarn : int, optional
        Value passed to `gmx grompp -maxwarn`. Default is 1.
    gmx_loc : str, optional
        Folder of the GROMACS executable, e.g. "/usr/local/bin". Default ""
        uses the `gmx` on the PATH.
    cleanTraj : bool, optional
        If True (default), strip water and ions from the production
        trajectory and make molecules whole, writing `pbc.xtc` and a
        first-frame `pbc.pdb`. Needed for checkpointing (`keep_last`).
    cleanOldRun : bool, optional
        If True (default), first delete the outputs of a previous run in this
        folder: m/r/p files, `pbc.*`, and `step*`/`crash*` files.
    mapping : dict, optional
        SHAKER mapping dictionary for the simulated molecule. If provided
        (and checkpointing is enabled via `keep_last`), saved as
        `mapping.json` alongside the checkpointed iteration for later
        reference.
    keep_last : int or None, optional
        Controls iteration checkpointing after this run (only takes effect
        if `cleanTraj=True`); see `_checkpoint`:

        - None — do not checkpoint at all.
        - -1 (default) — checkpoint and keep every iteration.
        - a positive integer N — checkpoint and keep only the N most
          recent iterations, pruning older ones.

        Use `list_iterations` to inspect saved iterations. A run whose mdrun
        fails is kept under the same conditions, as a `failed_*` folder (see
        Raises).
    hang_timeout : float or None, optional
        Seconds without any `mdrun` output after which the run is treated
        as hung, killed, and a RuntimeError raised. Default is 600. None
        disables this check. Independently, an `mdrun` that prints a fatal
        error but does not exit is always killed after a short grace period.
    stream_gmx : bool, optional
        If False (default), GROMACS output goes to `gmx_run.log`; a failing
        command raises with its last lines of output. If True, stream the
        full GROMACS output into the cell/terminal instead.
    verbose : bool or None, optional
        Whether to print one line per stage (see Notes): progress while it
        runs (only when not streaming GROMACS output), then its result.
        None (default) uses the SHAKER-wide setting (see `set_options`),
        which is True unless changed.
    run_dir : str or Path, optional
        Folder to run in, e.g. the tutorials' `CG_WAT`. Default: the current
        directory. GROMACS runs there, and all output, the cleanup of the
        previous run and the checkpoint stay inside it. Relative paths in
        the other arguments (e.g. MDP files) are taken relative to it, as if
        you had changed into it. Runs in different folders don't interfere.

    Returns
    -------
    dict
        The run as data (the printed lines and `runSim.status` say the same):

        - ok: True if every stage ended in ✓ (no flags).
        - stages: {"min", "rel", "prod"} → what that stage's .log says:
          finished, integrator, nsteps, steps_done, dt (ps), ns_per_day,
          wall_s, stopped_early, lincs_warnings, fmax and emtol
          (minimization only; informational), plus crash_files (the
          `step*.pdb` / `crash*` files the stage wrote) and flags (the
          problems printed after ⚠; empty for ✓).
        - itp_sha256: {file name: SHA-256} of the `*.itp` files in `run_dir`
          as the production stage read them. These are the versions saved
          in the checkpoint, even if a file is edited during the run.
        - run_dir: the run folder; iter_dir: the new checkpoint folder, or
          None if nothing was checkpointed.

        With a checkpoint, ok, stages and itp_sha256 are also saved as
        `run.json` in it (see `iteration_history`).

    Raises
    ------
    FileNotFoundError
        If `memion_2.gro` or `topol.top` is not in `run_dir`, or an MDP file
        doesn't exist. Checked before anything is deleted.
    subprocess.CalledProcessError, RuntimeError
        If a GROMACS command fails, or mdrun hangs (see `hang_timeout`).
        A failure from minimization's mdrun to the end of production is the
        run's: an mdrun that crashed, hit a fatal error or hung, or the
        grompp of relaxation or production (e.g. on the coordinates a
        blown-up stage left; mdrun can end with exit status 0 then). If the
        run would have been checkpointed, it is first kept as
        `failed_<N>_<timestamp>/`, N continuing the iteration numbers (e.g.
        `iter_0`, `iter_1`, `failed_2`, `iter_3`). The folder holds the
        itp(s) the stage read, the logs of the stages whose mdrun started,
        `gmx_run.log`, the crash files, `mapping.json` (if given) and
        `run.json`, as for a finished run but with ok false and failed:
        {"stage", "reason"}. The failed stage's flags start with "did not
        finish", or are ["grompp failed"]. The reason ends with the first
        line of GROMACS's fatal error, if any. The error names the folder in
        a note. Nothing is kept for minimization's grompp (the inputs), the
        trajectory cleanup or Ctrl-C. `iteration_history` lists these runs;
        `list_iterations` doesn't.

    Notes
    -----
    `run_dir` must hold:

    - `memion_2.gro` : starting coordinates
    - `topol.top`    : system topology

    These are the final outputs of `prepare_setup_water`.

    Output files use the prefixes `m`, `r`, and `p` corresponding to
    minimization, relaxation, and production stages.

    By default (`verbose` on, `stream_gmx=False`), the printed output is one
    line per stage, e.g.::

        runSim · output → gmx_run.log
          min    3491 steps   Fmax 24.8 (target 10)   ✓
          rel    ETA 20:05 (~1 min) · 25 · 50 · 75        10.0/10.0 ns   16304 ns/day   0:00:53   ✓
          prod   ETA 20:14 (~9 min) · 25 · 50 · 75        200.0/200.0 ns   31733 ns/day   0:09:05   ✓

    Each line is written as the stage runs and never rewritten: for rel and
    prod, an ETA once ~5% is done, then milestones at 25/50/75%; when the
    stage ends, its result is appended, read from the stage's .log:

    - min: steps taken and the final max force vs. `emtol`. Stopping above
      the target at machine precision is normal for Martini.
    - rel/prod: simulated vs. planned time, ns/day and wall time.
    - ✓, or ⚠ followed by the problems found: `did not finish`,
      `stopped early` (fewer steps than planned, e.g. `-maxh`),
      `N LINCS warnings`, `N crash files` (GROMACS dumps
      `step*.pdb` when constraints fail).

    If a stage fails, its line ends with `✗ failed` and the error shows the
    last lines of GROMACS output.

    The run folder also gets `runSim.status`, for watching a run from outside
    the notebook: its first line is `runSim · running <stage>`, then
    `runSim · done` (with the new iteration folder) or `runSim · failed
    <stage>` (with a short reason and the `failed_*` folder, if kept), each
    with a timestamp; below it, the result line of every finished stage, as
    above.
    """

    if minMDP is None:
        minMDP = files("shaker.data.mdps") / "min.mdp"
    if relMDP is None:
        relMDP = files("shaker.data.mdps") / "rel.mdp"
    if prodMDP is None:
        prodMDP = files("shaker.data.mdps") / "prod.mdp"

    run_dir = _run_dir(run_dir)
    # Checked before the cleanup, so a wrong folder or path loses nothing.
    missing = [f for f in ("memion_2.gro", "topol.top") if not (run_dir / f).is_file()]
    if missing:
        raise FileNotFoundError(
            f"{' and '.join(missing)} not found in {run_dir}: build the system "
            "there first (prepare_setup_water). Nothing was deleted."
        )
    missing = [
        str(m) for m in (minMDP, relMDP, prodMDP) if not Path(run_dir, str(m)).is_file()
    ]
    if missing:
        raise FileNotFoundError(
            f"MDP file not found: {', '.join(missing)} (relative paths are taken "
            "from run_dir). Nothing was deleted."
        )
    if cleanOldRun:
        _clean_old_files(run_dir)

    gmx = _gmx(gmx_loc)
    env = os.environ.copy()
    env["GMX_MAXBACKUP"] = "-1"

    # (prefix, mdp, input coordinates, mdrun options); _STAGES names them.
    stages = (
        ("m", minMDP, "memion_2.gro", minOPT),  # minimize
        ("r", relMDP, "m.gro", relOPT),  # relax
        ("p", prodMDP, "r.gro", prodOPT),  # production
    )
    verbose = _resolve(verbose, "verbose")
    log_path = run_dir / "gmx_run.log"
    if verbose and not stream_gmx:
        print(f"runSim · output → {os.path.relpath(log_path)}")
    # runSim.status in the run folder tells watchers (e.g. agents that can't
    # see the cell) where the run is: "running <stage>", then "done" or
    # "failed <stage>" (with the reason), followed by the finished stages.
    finished, stage, iter_dir = [], "setup", None
    records = {}  # stage name → its numbers, for the returned dict
    crash_seen = set(_crash_files(run_dir))  # left over if cleanOldRun=False
    leftover = set(crash_seen)
    ran = []  # stages whose mdrun started; from the first, a failure is the run's
    try:
        with contextlib.ExitStack() as stack:
            # Not streaming: all gmx output goes to gmx_run.log; errors still
            # show its tail.
            log = None if stream_gmx else stack.enter_context(open(log_path, "w"))
            for prefix, mdp, coords, opt in stages:
                stage = _STAGES[prefix]
                _write_status(run_dir, f"running {stage}", finished)
                label = f"  {stage:<6} "
                stage_log = run_dir / f"{prefix}.log"
                # The stage's line starts now and grows while it runs (unless gmx
                # output is streamed, which shows progress itself). Minimization
                # gets no % (it usually stops well before nsteps).
                line = None
                if verbose and not stream_gmx:
                    line = _StageLine(label, None if prefix == "m" else stage_log)
                # The itp(s) this stage's grompp reads; production's are the
                # ones checkpointed and hashed.
                itps = _read_itps(run_dir)
                try:
                    _run(
                        [
                            gmx,
                            "grompp",
                            "-f",
                            str(mdp),
                            "-c",
                            coords,
                            "-p",
                            "topol.top",
                            "-o",
                            f"{prefix}.tpr",
                            "-maxwarn",
                            str(maxwarn),
                        ],
                        log=log,
                        env=env,
                        cwd=run_dir,
                    )
                    ran.append(prefix)
                    _run_mdrun(
                        [gmx, "mdrun", "-v", "-deffnm", prefix, *shlex.split(opt)],
                        log=log,
                        env=env,
                        hang_timeout=hang_timeout,
                        on_output=line,
                        cwd=run_dir,
                    )
                except BaseException:
                    if line is not None:  # end the line, so the error starts on its own
                        line.finish("✗ failed")
                    raise
                # Result, e.g. so a -maxh-truncated production doesn't go unnoticed.
                rep = _stage_report(stage_log)
                crash = [f for f in _crash_files(run_dir) if f not in crash_seen]
                crash_seen.update(crash)
                records[stage] = {
                    **(rep or {}),
                    "crash_files": crash,
                    "flags": _stage_flags(rep, crash),
                }
                result = _stage_result(rep, crash)
                finished.append(label + result + "\n")
                if line is not None:
                    line.finish(result)
                elif verbose:  # streaming: after mdrun's own output
                    print(label + result)

        if cleanTraj:
            stage = "cleanup"
            _write_status(run_dir, "running cleanup", finished)
            _traj_cleanup("p.gro", "p.xtc", "p.tpr", gmx_loc=gmx_loc, run_dir=run_dir)
            iter_dir = _checkpoint(
                mapping=mapping, keep_last=keep_last, run_dir=run_dir, itps=itps
            )
    except BaseException as err:
        reason = _failure_reason(err)
        # From minimization's mdrun to the end of production, a failing gmx
        # command is the run's: an mdrun that crashed, hit a fatal error or
        # hung, or a later grompp, e.g. on the coordinates a blown-up stage
        # left (mdrun can end with exit status 0 then). The run is kept like a
        # finished one, as failed_<N>_*. Not for minimization's grompp (the
        # inputs; it fails again on rerun), the cleanup or Ctrl-C.
        crashed = isinstance(err, (subprocess.CalledProcessError, RuntimeError))
        stages_ran = ran and stage in _STAGES.values()
        if stages_ran and crashed and cleanTraj and keep_last is not None:
            if ran[-1] == prefix:  # this stage's mdrun failed
                rep = _stage_report(run_dir / f"{prefix}.log")
                crash = [f for f in _crash_files(run_dir) if f not in crash_seen]
                flags = _stage_flags(rep, crash)
                if "did not finish" not in flags:
                    flags.insert(0, "did not finish")
                records[stage] = {**(rep or {}), "crash_files": crash, "flags": flags}
            else:  # its grompp failed
                records[stage] = {"crash_files": [], "flags": ["grompp failed"]}
            run = {
                "ok": False,
                "failed": {"stage": stage, "reason": reason},
                "stages": records,
                "itp_sha256": _sha256(itps),
            }
            kept = [f"{p}.log" for p in ran]
            kept += [f for f in _crash_files(run_dir) if f not in leftover]
            if not stream_gmx:
                kept.append(log_path.name)
            failed_dir = _keep_failed(run_dir, run, itps, kept, mapping)
            reason += f" → {failed_dir.name}"
            err.add_note(f"runSim kept the crashed run in {failed_dir}")
        _write_status(run_dir, f"failed {stage}", finished, reason)
        raise

    run = {
        "ok": not any(r["flags"] for r in records.values()),
        "stages": records,
        "itp_sha256": _sha256(itps),
    }
    if iter_dir is not None:
        (iter_dir / "run.json").write_text(
            json.dumps(run, indent=2, ensure_ascii=False)
        )
    _write_status(run_dir, "done", finished, f"→ {iter_dir.name}" if iter_dir else "")
    return {**run, "run_dir": run_dir, "iter_dir": iter_dir}


def _run_dir(run_dir, must_exist=True):
    """`run_dir` as an absolute Path; None means the current directory."""
    path = Path.cwd() if run_dir is None else Path(run_dir).resolve()
    if must_exist and not path.is_dir():
        raise FileNotFoundError(f"run_dir {path} does not exist.")
    return path


def _read_itps(run_dir, itp_glob="*.itp"):
    """{file name: contents (bytes)} of the itp files in `run_dir`."""
    return {
        p.name: p.read_bytes() for p in sorted(run_dir.glob(itp_glob)) if p.is_file()
    }


def _sha256(itps):
    """{file name: SHA-256} of `_read_itps`' result."""
    return {name: hashlib.sha256(data).hexdigest() for name, data in itps.items()}


def _keep_failed(run_dir, run, itps, files, mapping=None):
    """
    Save a run whose mdrun failed as `failed_<N>_<timestamp>/` in `run_dir`,
    N continuing the iteration numbers: `files` (stage logs, crash files; the
    missing ones skipped), the itp(s) it ran, `mapping.json` and `run.json`,
    written last so a folder without it is incomplete.
    """
    stamp = time.strftime("%Y%m%d_%H%M%S")  # local time, as in _checkpoint
    failed_dir = run_dir / f"failed_{_next_index(run_dir)}_{stamp}"
    failed_dir.mkdir()
    for name, data in itps.items():
        (failed_dir / name).write_bytes(data)
    for name in files:
        if (run_dir / name).is_file():
            shutil.copy2(run_dir / name, failed_dir / name)
    if mapping is not None:
        (failed_dir / "mapping.json").write_text(json.dumps(mapping, indent=2))
    (failed_dir / "run.json").write_text(json.dumps(run, indent=2, ensure_ascii=False))
    return failed_dir


def _crash_files(run_dir):
    """GROMACS crash dumps in `run_dir`: step*.pdb (failed constraints), crash*."""
    return sorted(
        p.name
        for pattern in ("step*.pdb", "crash*")
        for p in run_dir.glob(pattern)
        if p.is_file()
    )


def _write_status(run_dir, state, finished, detail=""):
    """
    Write runSim.status in `run_dir`: one status line (state, timestamp,
    detail), then the result lines of the stages finished so far, as printed
    in the cell.
    """
    line = f"runSim · {state}   {time.strftime('%Y-%m-%d %H:%M:%S')}   {detail}"
    (run_dir / "runSim.status").write_text(line.rstrip() + "\n" + "".join(finished))


def _failure_reason(err):
    """
    Short reason for the status file and a kept crash's run.json, with the
    first line of GROMACS's last "Fatal error" if it printed one; the full
    error is raised as usual.
    """
    if isinstance(err, KeyboardInterrupt):
        return "interrupted"
    if isinstance(err, subprocess.CalledProcessError):
        reason = f"gmx exit status {err.returncode}"
    else:
        reason = (str(err).splitlines() or [type(err).__name__])[0]
    output = getattr(err, "output", None)
    text = output if isinstance(output, str) else str(err)
    if "Fatal error:" in text:
        lines = text.rsplit("Fatal error:", 1)[1].splitlines()
        fatal = next((line.strip() for line in lines if line.strip()), "")
        if fatal:
            reason = f"{reason.rstrip('.')}: {fatal}"
    return reason


def list_iterations(run_dir):
    """
    List checkpointed simulation iterations in a run directory.

    Iterations are created automatically by `runSim` (when `keep_last` is
    not None) as `iter_<N>_<timestamp>` folders, each containing the cleaned
    trajectory from that run (`pbc.pdb`/`pbc.xtc`), any `.itp` file(s)
    simulated, and `mapping.json` if a mapping was provided to `runSim`.

    Runs whose mdrun failed (`failed_<N>_<timestamp>` folders) have no
    trajectory and are not listed; `iteration_history` includes them.

    Parameters
    ----------
    run_dir : str or Path
        Directory that `runSim` was executed in (e.g. the `CG_WAT` folder
        used in the tutorials).

    Returns
    -------
    list of Path
        Iteration folders found in `run_dir`, sorted oldest to newest by
        iteration index. Empty if none exist.
    """
    return [path for path in _run_folders(run_dir) if path.name.startswith("iter_")]


def _run_folders(run_dir):
    """Every `iter_*` and `failed_*` folder in `run_dir`, oldest first."""
    run_dir = Path(run_dir)
    if not run_dir.is_dir():
        return []
    found = [p for p in run_dir.iterdir() if p.is_dir() and _RUN_RE.match(p.name)]
    return sorted(found, key=_iteration_index)


def _next_index(run_dir):
    """N for the next run folder: one more than any `iter_*` or `failed_*`."""
    folders = _run_folders(run_dir)
    return _iteration_index(folders[-1]) + 1 if folders else 0


def record_iteration(
    run_dir,
    note="",
    overlap=None,
    bonded=None,
    sasa=None,
    sasa_name="CG_Simulated",
    reference="AA",
    iteration=None,
    verbose=None,
):
    """
    Record how an iteration scored, and print the history of all iterations.

    Call it after analysing the latest `runSim`, with the results the
    notebook already holds; nothing is re-measured. The numbers are written
    to `metrics.json` in that iteration's `iter_*` folder (overwritten if
    recorded again), so they are pruned together with it by `keep_last`.

    Parameters
    ----------
    run_dir : str or Path
        Directory `runSim` was executed in (e.g. the tutorials' `CG_WAT`).
    note : str, optional
        What changed in this iteration, e.g. "WR5-WR7 r0 0.472 -> 0.480".
    overlap : dict, optional
        The overlap results returned by `assess_overlap_matrix`. Recorded:
        the mean OC over all bead pairs, each bead's mean OC with the others
        and the OC of every pair.
    bonded : tuple of dict, optional
        `(reference, cg)` dicts from `measure_bonded_terms`, measured with
        the same targets and bins. Recorded: the counts of terms marked
        ✓ / ⚠ / ✗ and mean-off (as in `plot_bonded_distributions`' report),
        and the per-term records of `compare_bonded`.
    sasa : list, optional
        The records of `sasa_summary`, or the `items` returned by
        `plot_sasa_dir`; the SASA of `sasa_name` is recorded as a percentage
        of `reference`'s.
    sasa_name : str, optional
        SASA entry for this iteration's CG simulation. Default
        "CG_Simulated", as in the tutorial.
    reference : str, optional
        SASA entry to compare against. Default "AA".
    iteration : int, optional
        Index of the iteration to record (the N in `iter_N_*`). Default: the
        latest one, i.e. the run `runSim` just checkpointed.
    verbose : bool or None, optional
        Whether to print the history table: one row per iteration with SASA
        %, mean overlap OC, bonded ✓ / ⚠ / ✗ counts and the note ("–" where
        nothing was recorded). None (default) uses the SHAKER-wide setting
        (see `set_options`), which is True unless changed.

    Returns
    -------
    Path
        The `metrics.json` file written. `iteration_history` reads all
        recorded iterations back as data.
    """
    run_dir = Path(run_dir)
    iterations = list_iterations(run_dir)
    if not iterations:
        raise ValueError(
            f"No iter_* folders in {run_dir}: run runSim first (with keep_last "
            "not None) so there is an iteration to record."
        )
    if iteration is None:
        target = iterations[-1]
    else:
        matches = [p for p in iterations if _iteration_index(p) == int(iteration)]
        if not matches:
            raise ValueError(f"No iteration {iteration} in {run_dir}.")
        target = matches[0]

    metrics = {"note": note, "recorded": time.strftime("%Y-%m-%d %H:%M:%S")}
    if overlap is not None:
        metrics["overlap_mean_oc"] = float(np.nanmean(overlap["overlaps"]))
        if "matrix" in overlap:
            names = overlap["bead_names"]
            metrics["overlap_beads"] = dict(zip(names, _bead_means(overlap)))
            metrics["overlap_pairs"] = {
                "-".join(pair): oc
                for pair, oc in zip(overlap["pairs"], overlap["overlaps"])
            }
    if bonded is not None:
        summary = compare_bonded(*bonded)
        metrics["bonded"] = {m: sum(t["status"] == m for t in summary) for m in "✓⚠✗"}
        metrics["bonded"]["mean_off"] = sum(t["mean_off"] for t in summary)
        metrics["terms"] = summary
    if sasa is not None:
        means = dict(
            (s["name"], s["mean"]) if isinstance(s, dict) else s[:2] for s in sasa
        )
        if sasa_name in means and reference in means:
            metrics["sasa_pct"] = 100 * means[sasa_name] / means[reference]
            metrics["sasa_reference"] = reference
        else:
            warnings.warn(
                f"SASA entries '{sasa_name}' and '{reference}' not both found; "
                "SASA not recorded."
            )

    path = target / "metrics.json"
    # default=: numpy scalars (np.float64 OC, np.bool_ mean_off) as Python ones.
    path.write_text(
        json.dumps(metrics, indent=2, ensure_ascii=False, default=lambda x: x.item())
    )

    if _resolve(verbose, "verbose"):
        print(_iteration_table(run_dir))
    return path


def _iteration_index(iter_dir):
    """N from an `iter_N_<timestamp>` or `failed_N_<timestamp>` folder."""
    return int(_RUN_RE.match(Path(iter_dir).name).group(2))


def iteration_history(run_dir):
    """
    What `runSim` and `record_iteration` stored, for every iteration, as data.

    Parameters
    ----------
    run_dir : str or Path
        Directory `runSim` was executed in (e.g. the tutorials' `CG_WAT`).

    Returns
    -------
    list of dict
        One dict per `iter_*` or `failed_*` folder, oldest first:
        "iteration" (the N in `iter_N_*` / `failed_N_*`) and "dir" (the
        folder), plus what was stored in it. From `run.json` (written by
        `runSim`):

        - run: how the simulation went: ok, stages and itp_sha256, as in
          `runSim`'s result. A run whose mdrun failed (`failed_*`) also has
          failed: {"stage", "reason"}, and nothing else is stored for it.

        From `metrics.json` (written by `record_iteration`):

        - note, recorded: the note and when it was recorded.
        - sasa_pct, sasa_reference: SASA as % of the reference entry.
        - overlap_mean_oc, overlap_beads ({bead: mean OC}), overlap_pairs
          ({"A-B": OC}).
        - bonded: counts {"✓", "⚠", "✗", "mean_off"}; terms: the per-term
          records of `compare_bonded` (CG vs reference).

        A file that is missing (e.g. an iteration never recorded) adds
        nothing, and older files lack the fields added since. Iterations
        pruned by `runSim`'s `keep_last` are gone, with their files.

    Examples
    --------
    >>> history = iteration_history("CG_WAT")
    >>> [h.get("overlap_mean_oc") for h in history]
    """
    history = []
    for iter_dir in _run_folders(run_dir):
        entry = {"iteration": _iteration_index(iter_dir), "dir": iter_dir}
        for name, key in (("run.json", "run"), ("metrics.json", None)):
            path = iter_dir / name
            if path.is_file():
                data = json.loads(path.read_text())
                entry.update({key: data} if key else data)
        history.append(entry)
    return history


def _iteration_table(run_dir):
    """History table for `record_iteration`, one row per iteration."""
    rows = [("iter", "SASA %", "overlap", "bonded ✓", "⚠", "✗", "note")]
    for m in iteration_history(run_dir):
        failed = m.get("run", {}).get("failed")
        if failed:
            crashed = f"✗ crashed in {failed['stage']}: {failed['reason']}"
            rows.append((str(m["iteration"]), *("–",) * 5, crashed))
            continue
        sasa, oc, bonded = m.get("sasa_pct"), m.get("overlap_mean_oc"), m.get("bonded")
        if sasa is None:
            sasa_cell = "–"
        else:
            sasa_cell = f"{sasa:.1f} {_sasa_status((sasa - 100) / 100)}"
        rows.append(
            (
                str(m["iteration"]),
                sasa_cell,
                "–" if oc is None else f"{oc:.2f}",
                *(("–",) * 3 if bonded is None else (str(bonded[k]) for k in "✓⚠✗")),
                m.get("note", ""),
            )
        )
    lines = _table(rows, align=">>>>>><")
    lines.append(
        "(SASA as % of the reference, ✓ within 5 %, ⚠ within 10 %; overlap = mean OC of all "
        "bead pairs; bonded = terms per mark, as in plot_bonded_distributions)"
    )
    return "\n".join(lines)


def _stage_report(log_path):
    """
    Pull the few numbers worth reporting out of an mdrun .log (None if missing).

    Log wording can change between GROMACS versions, so every field is
    optional: a pattern that stops matching leaves that field None and it is
    simply left out of the report, never misreported.
    """
    path = Path(log_path)
    if not path.is_file():
        return None
    text = path.read_text(errors="replace")

    def last(pattern, cast=float):
        found = re.findall(pattern, text, re.MULTILINE)
        return cast(found[-1]) if found else None

    integrator = last(r"^\s+integrator\s+=\s+(\S+)", str)
    minimization = integrator in _EM_INTEGRATORS
    # -nsteps on the command line overrides the mdp value.
    nsteps = last(
        r"Overriding nsteps with value passed on the command line: (-?\d+)", int
    )
    if nsteps is None:
        nsteps = last(r"^\s+nsteps\s+=\s+(-?\d+)", int)
    if minimization:
        steps_done = last(r" in (\d+) steps", int)
    else:
        # MD averages are over steps_done + 1 frames (step 0 included).
        stats = last(r"Statistics over (\d+) steps", int)
        steps_done = stats - 1 if stats else None

    finished = "Finished mdrun" in text
    return {
        "finished": finished,
        "integrator": integrator,
        "nsteps": nsteps,
        "steps_done": steps_done,
        "dt": last(r"^\s+dt\s+=\s+(\S+)"),
        # Only MD reports ns/day; minimization has no simulated time.
        "ns_per_day": None if minimization else last(r"^Performance:\s+(\S+)"),
        "wall_s": last(r"^\s+Time:\s+\S+\s+(\S+)"),
        # Finished short of nsteps (-maxh, a signal, ...). Minimization may
        # legitimately stop early, so MD only.
        "stopped_early": (
            not minimization
            and finished
            and None not in (steps_done, nsteps)
            and 0 <= steps_done < nsteps
        ),
        "lincs_warnings": text.count("LINCS WARNING"),
        # Minimization: final max force vs. the target. Stopping at machine
        # precision above emtol is normal for Martini, so no flag for it.
        "fmax": last(r"^Maximum force\s+=\s+(\S+)") if minimization else None,
        "emtol": last(r"^\s+emtol\s+=\s+(\S+)") if minimization else None,
    }


def _stage_flags(rep, crash_files=()):
    """
    Problems of a stage from its `_stage_report` dict and the crash files it
    wrote, as printed after ⚠; empty if none.
    """
    if rep is None:
        flags = ["no log"]
    else:
        flags = []
        if not rep["finished"]:
            flags.append("did not finish")
        if rep["stopped_early"]:
            flags.append("stopped early")
        if rep["lincs_warnings"]:
            flags.append(f"{rep['lincs_warnings']} LINCS warnings")
    if crash_files:
        flags.append(f"{len(crash_files)} crash files")
    return flags


def _stage_result(rep, crash_files=()):
    """
    One-line result for a `_stage_report` dict, ending in ✓ or ⚠ + flags.
    """
    parts = []
    if rep is None:
        pass
    elif rep["integrator"] in _EM_INTEGRATORS:
        if rep["steps_done"]:
            parts.append(f"{rep['steps_done']} steps")
        if rep["fmax"] is not None:
            parts.append(f"Fmax {rep['fmax']:.1f} (target {rep['emtol']:g})")
    elif rep["steps_done"] is not None and rep["dt"] and rep["nsteps"]:
        done_ns = rep["steps_done"] * rep["dt"] / 1000
        total_ns = rep["nsteps"] * rep["dt"] / 1000
        parts.append(f"{done_ns:.1f}/{total_ns:.1f} ns")
    if rep and rep["ns_per_day"]:
        parts.append(f"{rep['ns_per_day']:.0f} ns/day")
    if rep and rep["wall_s"]:
        parts.append(str(timedelta(seconds=round(rep["wall_s"]))))

    flags = _stage_flags(rep, crash_files)
    parts.append("⚠ " + " · ".join(flags) if flags else "✓")
    return "   ".join(parts)


class _StageLine:
    """
    One stage's line of runSim's output (when GROMACS output is not
    streamed), append-only (never rewritten with \\r, so
    agents reading raw output get a few tokens, not a flood).

    Created → prints the stage label. Called with `mdrun -v` output (by
    `_run_mdrun`) → appends an ETA once ~5% is done, then 25 · 50 · 75; the
    planned step count comes from the stage .log header. `finish` → appends
    the result, padded so results line up across stages, and ends the line.
    """

    WIDTH = 42  # progress column width, so result columns line up

    def __init__(self, label, log_path=None):
        """`log_path` None: no progress, just label + result."""
        print(label, end="", flush=True)
        self.log_path = log_path
        self.start = time.monotonic()
        self.nsteps = None
        self.eta_shown = False
        self.next_pct = 25
        self.printed = 0

    def __call__(self, text):
        if self.log_path is None:
            return
        steps = re.findall(r"step (\d+)", text)
        if not steps:
            return
        if self.nsteps is None:
            rep = _stage_report(self.log_path)
            self.nsteps = (rep and rep["nsteps"]) or 0
        if self.nsteps <= 0:  # unknown or infinite run: no progress
            return

        frac = int(steps[-1]) / self.nsteps
        if not self.eta_shown and 0.05 <= frac < 1:
            elapsed = time.monotonic() - self.start
            left = elapsed * (1 - frac) / frac
            eta = time.strftime("%H:%M", time.localtime(time.time() + left))
            self._emit(f"ETA {eta} ({_duration(left)})")
            self.eta_shown = True
        while self.next_pct < 100 and frac * 100 >= self.next_pct:
            self._emit(f"{self.next_pct}")
            self.next_pct += 25

    def _emit(self, text):
        if self.printed:
            text = " · " + text
        print(text, end="", flush=True)
        self.printed += len(text)

    def finish(self, text):
        pad = " " * max(3, self.WIDTH - self.printed) if self.printed else ""
        print(pad + text, flush=True)


def _duration(seconds):
    """Rough human duration: '<1 min', '~9 min', '~1 h 20 min'."""
    minutes = round(seconds / 60)
    if minutes < 1:
        return "<1 min"
    if minutes < 60:
        return f"~{minutes} min"
    return f"~{minutes // 60} h {minutes % 60:02d} min"


def _run(cmd, *, log=None, env=None, input_text=None, cwd=None):
    """
    Short helper to assist when using subprocess to run gmx.

    When output goes to `log`, a failure raises with the log's tail in the
    message, since it was never shown.
    """
    try:
        subprocess.run(
            cmd,
            input=input_text,
            # No input → give it EOF, so a tool that unexpectedly prompts
            # fails instead of waiting forever.
            stdin=subprocess.DEVNULL if input_text is None else None,
            text=input_text is not None,
            stdout=log,
            stderr=subprocess.STDOUT,  # if log is None goes to term.
            env=env,
            cwd=cwd,
            check=True,
        )
    except subprocess.CalledProcessError as err:
        if log is None:
            raise
        log.flush()
        with open(log.name, "rb") as f:
            f.seek(0, os.SEEK_END)
            f.seek(max(0, f.tell() - 20000))
            tail = f.read().decode(errors="replace")
        raise _GmxError(err.returncode, cmd, output=tail) from None


class _GmxError(subprocess.CalledProcessError):
    """
    CalledProcessError whose message ends with the last lines of gmx output.
    """

    def __str__(self):
        return (
            f"{shlex.join(map(str, self.cmd))}\n"
            f"failed with exit status {self.returncode}. Last output:\n"
            f"{_tail_lines(self.output or '')}"
        )


def _run_mdrun(
    cmd,
    *,
    log=None,
    env=None,
    hang_timeout=600,
    fatal_grace=30,
    poll=1.0,
    on_output=None,
    cwd=None,
):
    """
    Run `gmx mdrun` (in `cwd`, default the current directory), blocking until
    it exits — but never forever.

    mdrun can crash without exiting (e.g. one thread-MPI rank hits a fatal
    error and the others wait for it forever). Output is written to `log`
    (an open file) or, if None, echoed to stdout as it arrives. The process
    is killed and a RuntimeError raised if:

    - it prints "Fatal error" and is still alive `fatal_grace` s later, or
    - it prints nothing for `hang_timeout` s (None disables this check).

    This relies on `mdrun -v`, whose progress lines arrive every few
    seconds; the stage .log is written too rarely to be useful. A non-zero
    exit raises CalledProcessError (with the output tail), as `_run` does.

    `on_output`, if given, is called with each chunk of output (used for
    progress). mdrun runs in its own process group and is always killed on
    the way out, Ctrl-C included.
    """
    # Popen only starts mdrun; the loop below is what keeps the cell blocked.
    # Own session/process group → Ctrl-C in the notebook doesn't reach mdrun
    # directly, and we can kill mdrun plus all its threads/children at once.
    proc = subprocess.Popen(
        cmd,
        stdout=subprocess.PIPE,  # we read it ourselves (echo + watchdog)
        stderr=subprocess.STDOUT,
        stdin=subprocess.DEVNULL,
        env=env,
        cwd=cwd,
        start_new_session=True,
    )
    fd = proc.stdout.fileno()
    out = log if log is not None else sys.stdout
    tail = ""  # last ~20 kB of output, for the error message
    last_output = time.monotonic()  # when mdrun last printed anything
    fatal_at = None  # when "Fatal error" first showed up
    eof = False  # mdrun closed its output (normally: it exited)
    try:
        # Loop until mdrun has both closed its output and exited.
        while not (eof and proc.poll() is not None):
            if eof:
                time.sleep(poll)
            # Wait up to `poll` s for output. Waking up even when there is none
            # is what lets the timeout checks below run on a silent mdrun.
            elif select.select([fd], [], [], poll)[0]:
                # os.read returns whatever is available (no waiting for a
                # newline) — mdrun -v progress uses \r, not \n.
                chunk = os.read(fd, 65536)
                if chunk:
                    text = chunk.decode(errors="replace")
                    # Echo to the cell (as the old subprocess.run did) or log.
                    out.write(text)
                    out.flush()
                    if on_output is not None:
                        on_output(text)
                    tail = (tail + text)[-20000:]
                    last_output = time.monotonic()
                    if fatal_at is None and "Fatal error" in tail:
                        fatal_at = last_output
                else:
                    eof = True  # empty read = pipe closed

            # Watchdog: raising here jumps to `finally`, which kills mdrun.
            now = time.monotonic()
            if fatal_at is not None and now - fatal_at > fatal_grace:
                reason = f"still running {fatal_grace} s after a fatal error"
            elif hang_timeout is not None and now - last_output > hang_timeout:
                reason = f"no output for {hang_timeout} s"
            else:
                continue
            raise RuntimeError(
                f"mdrun hung ({reason}) and was killed.\n"
                f"Command: {shlex.join(map(str, cmd))}\n"
                f"Last output:\n{_tail_lines(tail)}"
            )
    finally:
        # Runs on normal exit, watchdog raise, Ctrl-C or any other error.
        # If mdrun is still alive at this point, it must not outlive us.
        proc.stdout.close()
        if proc.poll() is None:
            _kill_group(proc)

    if proc.returncode != 0:
        raise _GmxError(proc.returncode, cmd, output=tail)


def _kill_group(proc, grace=10):
    """
    SIGTERM the process group started by `_run_mdrun`, SIGKILL if it lingers.
    """
    try:
        os.killpg(proc.pid, signal.SIGTERM)
        proc.wait(timeout=grace)
    except subprocess.TimeoutExpired:
        os.killpg(proc.pid, signal.SIGKILL)
        proc.wait()
    except ProcessLookupError:
        proc.wait()


def _tail_lines(text, n=20):
    """
    Last `n` non-empty lines of `text`, as a terminal would show them: mdrun
    -v rewrites its progress line with `\\r`, so only the last rewrite counts.
    """
    lines = [line.rstrip("\r").split("\r")[-1] for line in text.split("\n")]
    return "\n".join([line for line in lines if line.strip()][-n:])


def _traj_cleanup(gro, xtc, tpr, outname="pbc", gmx_loc="", run_dir=None):
    """
    Remove water and fix PBC after running the production. Files are read
    and written in `run_dir` (default: the current directory).
    """
    run_dir = _run_dir(run_dir)
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", message=r"Failed to guess the mass", category=UserWarning
        )
        u = md.Universe(str(run_dir / gro))
    clean = u.select_atoms("not resname W ION NA CL")
    clean.write(str(run_dir / "index_clean.ndx"), mode="w", name="clean")
    sel_in = "clean\n"

    env = os.environ.copy()
    env["GMX_MAXBACKUP"] = "-1"
    gmx = _gmx(gmx_loc)

    with open(run_dir / "gmx_traj_cleanup.log", "w") as log:
        # PBC-fixed trajectory
        _run(
            [
                gmx,
                "trjconv",
                "-f",
                str(xtc),
                "-s",
                str(tpr),
                "-o",
                f"{outname}.xtc",
                "-pbc",
                "mol",
                "-n",
                "index_clean.ndx",
            ],
            log=log,
            env=env,
            input_text=sel_in,
            cwd=run_dir,
        )

        # First frame PDB w/ connects
        _run(
            [
                gmx,
                "trjconv",
                "-f",
                str(xtc),
                "-s",
                str(tpr),
                "-o",
                f"{outname}.pdb",
                "-pbc",
                "mol",
                "-b",
                "0",
                "-e",
                "0",
                "-conect",
                "-n",
                "index_clean.ndx",
            ],
            log=log,
            env=env,
            input_text=sel_in,
            cwd=run_dir,
        )

    # Remove ENDMDL
    pdb_path = run_dir / f"{outname}.pdb"
    lines = pdb_path.read_text().splitlines(True)
    pdb_path.write_text("".join(l for l in lines if "ENDMDL" not in l))


def _clean_old_files(run_dir=None):
    """
    Delete the previous run's files in `run_dir` (default: the current
    directory).
    """
    run_dir = _run_dir(run_dir)
    for pattern in ("m.*", "r.*", "p.*", "pbc.*", "step*", "crash*"):
        for f in run_dir.glob(pattern):
            if f.is_file():
                f.unlink()


def _checkpoint(mapping=None, itp_glob="*.itp", keep_last=-1, run_dir=None, itps=None):
    """
    Save a snapshot of the just-completed run into a new iteration folder in
    `run_dir` (default: the current directory), then prune old iterations
    beyond `keep_last`.

    Snapshots `pbc.pdb`/`pbc.xtc` (written by `_traj_cleanup`) and any
    `.itp` file(s) matching `itp_glob` into `iter_<N>_<timestamp>/`, where
    `N` is one more than the highest existing index, crashed runs
    (`failed_*`) included. If `pbc.pdb`/`pbc.xtc` are not present (e.g.
    `cleanTraj=False`), nothing is saved.

    Parameters
    ----------
    mapping : dict, optional
        SHAKER mapping dictionary to save as `mapping.json` alongside the
        snapshot. Skipped if None.
    itp_glob : str, optional
        Glob pattern (relative to `run_dir`) used to find the solute `.itp`
        file(s) to snapshot. Default is "*.itp".
    keep_last : int or None, optional
        Controls whether/how many iterations are retained:

        - None — checkpointing is disabled; this call is a no-op.
        - -1 (default) — keep every iteration, no pruning.
        - a positive integer N — after saving this snapshot, delete the
          oldest iteration folders so that at most N remain, and the
          `failed_*` folders older than the oldest one kept.
    run_dir : str or Path, optional
        Run folder. Default: the current directory.
    itps : dict, optional
        {file name: bytes} to save instead of the current `itp_glob` files
        (`runSim` passes the itps its production stage read).

    Returns
    -------
    Path or None
        Path to the newly created iteration folder, or None if
        checkpointing is disabled (`keep_last=None`) or there was no
        cleaned trajectory to snapshot.

    Raises
    ------
    ValueError
        If `keep_last` is 0 or a negative integer other than -1.
    """
    if keep_last is None:
        return None

    if keep_last != -1 and keep_last < 1:
        raise ValueError(
            "keep_last must be None (disable), -1 (keep all), or a positive integer."
        )

    run_dir = _run_dir(run_dir)
    pbc_pdb = run_dir / "pbc.pdb"
    pbc_xtc = run_dir / "pbc.xtc"
    if not (pbc_pdb.exists() and pbc_xtc.exists()):
        return None

    stamp = time.strftime("%Y%m%d_%H%M%S")  # local time
    iter_dir = run_dir / f"iter_{_next_index(run_dir)}_{stamp}"
    iter_dir.mkdir()

    shutil.copy2(pbc_pdb, iter_dir / "pbc.pdb")
    shutil.copy2(pbc_xtc, iter_dir / "pbc.xtc")

    if itps is None:
        itps = _read_itps(run_dir, itp_glob)
    for name, data in itps.items():
        (iter_dir / name).write_bytes(data)

    if mapping is not None:
        with open(iter_dir / "mapping.json", "w") as f:
            json.dump(mapping, f, indent=2)

    if keep_last != -1:
        # Crashed runs (failed_*) older than the oldest kept iteration is discarded too.
        oldest = _iteration_index(list_iterations(run_dir)[-keep_last:][0])
        for old_dir in _run_folders(run_dir):
            if _iteration_index(old_dir) < oldest:
                shutil.rmtree(old_dir)

    return iter_dir
