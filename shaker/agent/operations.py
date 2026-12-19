"""
The operations of a parameterization that need no decision (plans/phase3-plan.md,
"The run, stage by stage"): Shaker's structured calls, made in the
parameterization's folders with its inputs and options, each journalled when
it ends. Nothing here decides anything: the orchestrator calls them in order,
judges what they return and chooses what comes next.

- `aa/`: the mapped AA trajectory, the SASA of AA and of the mapped model,
  and the average structures of the constructions.
- `cg/`: `runSim`'s run folder for the iterations, with its water box.
- `replicates/r1…`: one run folder per rerun of the final itp (M10).

A run never raises for what went wrong in it: `run` says whether it finished,
crashed (a `failed_*` folder, E) or failed for another, technical reason.
"""

import hashlib
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import MDAnalysis as md

from ..mapper import bead_neighbours, map_aa2cg
from ..measurer import measure_bonded_terms
from ..overlap import assess_overlap_matrix
from ..plot import compare_bonded, sasa_summary
from ..sasa import run_SASA
from ..system_builders import (
    iteration_history,
    prepare_setup_water,
    record_iteration,
    runSim,
)
from ..vsites import rigid_units
from .constructions import start_topology
from .criteria import check_inputs
from .parameterization import ParameterizationError
from .tags import Candidates, targets

THREADS = 4  # CPU threads of every run (I)
SMOKE_NSTEPS = 500_000  # the smoke profile's production: 10 ns of 20 fs (I)
RERUNS = {"smoke": 0, "dev": 3, "production": 1}  # of the final itp (M10, I)
ITP = "initial_CG.itp"
CG_SASA = "CG"  # a run's SASA entry, in its own folder


@dataclass
class Mapped:
    """The mapped AA trajectory, in `aa/`."""

    gro: Path
    xtc: Path

    def universe(self):
        return md.Universe(str(self.gro), str(self.xtc))


@dataclass
class RunRecord:
    """
    One `runSim` call.

    status : "finished" (an `iter_*` folder), "crashed" (mdrun failed: a
        `failed_*` folder, E) or "technical" (no folder, or not the itp it
        was given: the orchestrator retries once, then the run is `failed`).
    folder : the `iter_*` or `failed_*` folder; None if technical.
    result : its `run.json`: ok, stages, itp_sha256, and failed for a crash.
    error : the error raised, for a crash or a technical failure.
    """

    status: str
    run_dir: Path
    itp_sha256: str
    folder: Path | None = None
    result: dict | None = None
    error: str | None = None
    wall_s: float = 0.0


def _inputs(parameterization):
    """The AA structure and trajectory."""
    inputs = parameterization.info["inputs"]
    return inputs["structure"]["path"], inputs["trajectory"]["path"]


# ------------------------------------------------------------------ AA side


def map_aa(parameterization):
    """Map the AA trajectory to the beads, into `aa/cg_mapped.gro/.xtc`."""
    map_aa2cg(
        *_inputs(parameterization),
        parameterization.mapping,
        outdir=parameterization.path / "aa",
    )
    found = mapped(parameterization)
    parameterization.log("mapped", gro=found.gro, xtc=found.xtc)
    return found


def mapped(parameterization):
    """The files `map_aa` wrote, for a parameterization that has mapped."""
    aa = parameterization.path / "aa"
    return Mapped(aa / "cg_mapped.gro", aa / "cg_mapped.xtc")


def mapping_sasa(parameterization, mapped):
    """
    The SASA of the AA molecule and of the mapped model (S02), in `aa/SASA/`,
    as {name: `sasa_summary` record}; "CG_Mapped"'s pct is G1's input.
    """
    aa, info = parameterization.path / "aa", parameterization.info
    resname, gmx_loc = info["resname"], info["gmx_loc"]
    run_SASA("AA", *_inputs(parameterization), resname, dir_out=aa, gmx_loc=gmx_loc)
    run_SASA(
        "CG_Mapped",
        mapped.gro,
        mapped.xtc,
        resname,
        isCG=True,
        mapping=parameterization.mapping,
        dir_out=aa,
        gmx_loc=gmx_loc,
    )
    records = {r["name"]: r for r in sasa_summary(aa / "SASA", verbose=False)}
    parameterization.log(
        "mapping_sasa",
        aa=records["AA"]["mean"],
        mapped=records["CG_Mapped"]["mean"],
        pct=records["CG_Mapped"]["pct"],
    )
    return records


def survey(parameterization, mapped):
    """The survey (`bead_neighbours`) and the rigid units (`rigid_units`)."""
    structure, _ = _inputs(parameterization)
    resname, mapping = parameterization.info["resname"], parameterization.mapping
    found = bead_neighbours(structure, mapping, resname, verbose=False)
    units = rigid_units(mapped.universe(), resname, found, verbose=False)
    parameterization.log(
        "surveyed",
        links=[link["beads"] for link in found["links"]],
        rings=found["rings"],
        dummies=found["dummies"],
        units=[{"beads": u["beads"], "status": u["status"]} for u in units],
    )
    return found, units


def inputs_whole(parameterization, mapped, found):
    """G3 (`check_inputs`): every mapped atom is there, the molecules whole."""
    structure, _ = _inputs(parameterization)
    return check_inputs(
        structure,
        parameterization.mapping,
        parameterization.info["resname"],
        mapped.universe(),
        found,
    )


def measure_aa(parameterization, mapped, found):
    """The candidates: every target of the survey, measured on the mapped AA."""
    resname = parameterization.info["resname"]
    aa = measure_bonded_terms(mapped.universe(), resname, **targets(found))
    candidates = Candidates(found, aa)
    parameterization.log("aa_measured", candidates=len(candidates))
    return candidates


def _by_length(beads):
    """Bead tuples as `measure_bonded_terms`' distance, angle and dihedral targets."""
    return [[list(t) for t in beads if len(t) == n] for n in (2, 3, 4)]


def measure_targets(parameterization, mapped, candidates, beads):
    """
    Bead tuples measured on the mapped AA and added to the candidates, those
    that aren't candidates yet: the alternatives of a stuck term (S11), or
    on a resume the targets added after the survey. IDs continue, per kind
    in the order given. Returns the new candidates.
    """
    before = len(candidates)
    resname = parameterization.info["resname"]
    candidates.add(measure_bonded_terms(mapped.universe(), resname, *_by_length(beads)))
    new = list(candidates)[before:]
    parameterization.log("targets_measured", added={c.id: c.name for c in new})
    return new


def compare_missing(parameterization, candidates, folder, comparison):
    """
    The `compare_bonded` records of a finished run (its `iter_*` folder) for
    the candidates its comparison lacks: those added after it ran. Not
    stored in its `metrics.json`; a resume compares them again.
    """
    have = {record["term"] for record in comparison or ()}
    missing = [c for c in candidates if c.name not in have]
    if not missing:
        return []
    folder, resname = Path(folder), parameterization.info["resname"]
    u_cg = md.Universe(str(folder / "pbc.pdb"), str(folder / "pbc.xtc"))
    cg = measure_bonded_terms(u_cg, resname, *_by_length([c.beads for c in missing]))
    aa = {}
    for category, measured in candidates.measured.items():
        index = {tuple(t): i for i, t in enumerate(measured["targets"])}
        chosen = [index[tuple(t)] for t in cg[category]["targets"]]
        aa[category] = {
            "bins": measured["bins"],
            "targets": cg[category]["targets"],
            "hist": [measured["hist"][i] for i in chosen],
        }
    categories = [c for c in aa if cg[c]["targets"]]
    records = compare_bonded(aa, cg, categories=categories)
    parameterization.log(
        "compared_again", folder=folder, terms=[r["term"] for r in records]
    )
    return records


def first_topology(parameterization, mapped, candidates, units):
    """
    The topology before the first action (`start_topology`): the rigid units
    and the divide-and-conquer links, built from the average structures in
    `aa/`. The candidates gain the terms built that they lacked.
    """
    topology = start_topology(
        parameterization.mapping,
        parameterization.info["resname"],
        candidates,
        mapped.gro,
        mapped.xtc,
        parameterization.path / "aa",
        units=units,
    )
    parameterization.log(
        "constructions",
        units=topology.units,
        sites=[site.bead for site in topology.sites],
        terms=len(topology.terms),
    )
    return topology


# ------------------------------------------------------------------ CG side


def write_itp(topology, run_dir):
    """Write the topology's itp into `run_dir`; its SHA-256."""
    path = Path(run_dir) / ITP
    topology.write(path)
    return hashlib.sha256(path.read_bytes()).hexdigest()


def water_box(parameterization, topology, mapped, run_dir=None):
    """
    The water box of a run folder (default `cg/`, created if missing), from
    the mapped structure: the itp written, then `prepare_setup_water`. Built
    once per folder; `run` only writes the itp again.
    """
    run_dir = Path(run_dir or parameterization.path / "cg")
    run_dir.mkdir(exist_ok=True)
    write_itp(topology, run_dir)
    prepare_setup_water(
        mapped.gro,
        ITP,
        resname=parameterization.info["resname"],
        gmx_loc=parameterization.info["gmx_loc"],
        run_dir=run_dir,
    )
    parameterization.log("water_box", run_dir=run_dir)


def mdrun_options(info, slot=0):
    """
    `runSim`'s minOPT, relOPT and prodOPT for a run (I): the caller's mdrun
    options if given, else the profile's. In "smoke" the production is cut to
    10 ns. `slot` numbers the runs going at once (the reruns): in "smoke" and
    "dev" each is pinned to its own `THREADS` CPUs of `info["cores"]`.
    """
    profile, cores = info["profile"], info["cores"]
    if info["mdrun"]:
        options = info["mdrun"]
    elif profile == "production":  # no pinning: can't clash with other programs
        options = f"-ntmpi 1 -nt {THREADS} -nb cpu"
    else:
        first = cores["first"] + slot * THREADS
        if first + THREADS > cores["first"] + cores["count"]:
            raise ParameterizationError(
                f"cores {cores['first']}+{cores['count']}: too few for "
                f"{slot + 1} runs of {THREADS} threads at once"
            )
        options = (
            f"-ntmpi 1 -nt {THREADS} -nb cpu -pin on -pinoffset {_pin_offset(first)}"
        )
    production = f"{options} -nsteps {SMOKE_NSTEPS}" if profile == "smoke" else options
    return {"minOPT": options, "relOPT": options, "prodOPT": production}


def _pin_offset(cpu):
    """
    mdrun's -pinoffset for a run from logical CPU `cpu` on. GROMACS counts a
    core's two hardware threads before the next core (its md.log lists the
    cores as [0 128] [1 129] …), so CPU c, below 128 one per physical core,
    is its 2c. True on our development machine (P10), the only one that
    pins.
    """
    return 2 * cpu


def run(parameterization, topology, run_dir=None, slot=0):
    """
    One run of a topology in `run_dir` (default `cg/`, with its water box):
    the itp written and hashed, then `runSim` with the profile's options.
    Returns a `RunRecord`; nothing that goes wrong in the run is raised,
    but Ctrl-C is.
    """
    run_dir = Path(run_dir or parameterization.path / "cg")
    itp_sha256 = write_itp(topology, run_dir)
    options = mdrun_options(parameterization.info, slot)
    before = {entry["dir"] for entry in iteration_history(run_dir)}
    parameterization.log(
        "run_started", run_dir=run_dir, itp_sha256=itp_sha256, **options
    )
    record, start = RunRecord("technical", run_dir, itp_sha256), time.monotonic()
    try:
        result = runSim(
            mapping=parameterization.mapping,
            gmx_loc=parameterization.info["gmx_loc"],
            run_dir=run_dir,
            verbose=False,
            **options,
        )
    except Exception as error:  # noqa: BLE001 - recorded; Ctrl-C goes through
        record.error = str(error)
        new = [e for e in iteration_history(run_dir) if e["dir"] not in before]
        if new and "failed" in new[-1].get("run", {}):
            record.status, record.folder = "crashed", new[-1]["dir"]
            record.result = new[-1]["run"]
    else:
        record.folder = result["iter_dir"]
        record.result = {k: result[k] for k in ("ok", "stages", "itp_sha256")}
        record.status = "finished" if record.folder else "technical"
        if record.folder is None:
            record.error = "runSim kept no iter_* folder"
    record.wall_s = time.monotonic() - start
    ran = (record.result or {}).get("itp_sha256", {}).get(ITP)
    if record.status != "technical" and ran != itp_sha256:
        record.status = "technical"
        record.error = f"the run's {ITP} ({ran}) isn't the one written ({itp_sha256})"
    parameterization.log(
        "run_finished",
        run_dir=run_dir,
        status=record.status,
        folder=record.folder,
        ok=(record.result or {}).get("ok"),
        failed=(record.result or {}).get("failed"),
        error=record.error,
        wall_s=round(record.wall_s, 1),
    )
    return record


def analyse(parameterization, mapped, candidates, record, note=""):
    """
    A finished run against AA: every candidate measured in CG and compared
    (S2), the overlap matrix (S5) and the SASA (in the run's folder),
    stored by `record_iteration` in its `metrics.json` (S6). Returns the
    run's `iteration_history` entry, for `Run.from_history`.
    """
    info, folder = parameterization.info, record.folder
    resname = info["resname"]
    pdb, xtc = folder / "pbc.pdb", folder / "pbc.xtc"
    u_cg = md.Universe(str(pdb), str(xtc))
    cg = measure_bonded_terms(u_cg, resname, **candidates.targets)
    # A category without candidates isn't in `measured`: empty in both.
    aa = {category: candidates.measured.get(category, cg[category]) for category in cg}
    overlap, _, _ = assess_overlap_matrix(  # its figure is closed, not shown
        mapped.universe(), u_cg, resname, outfile=None, show=False, verbose=False
    )
    run_SASA(
        CG_SASA,
        pdb,
        xtc,
        resname,
        isCG=True,
        mapping=parameterization.mapping,
        dir_out=folder,
        gmx_loc=info["gmx_loc"],
    )
    sasa = [
        *sasa_summary(parameterization.path / "aa" / "SASA", verbose=False),
        *sasa_summary(folder / "SASA", verbose=False),
    ]
    record_iteration(
        record.run_dir,
        note=note,
        overlap=overlap,
        bonded=(aa, cg),
        sasa=sasa,
        sasa_name=CG_SASA,
        iteration=int(folder.name.split("_")[1]),
        verbose=False,
    )
    entry = next(e for e in iteration_history(record.run_dir) if e["dir"] == folder)
    parameterization.log(
        "analysed",
        folder=folder,
        sasa_pct=entry.get("sasa_pct"),
        overlap_mean_oc=entry.get("overlap_mean_oc"),
        bonded=entry.get("bonded"),
    )
    return entry


def reruns(parameterization, topology, mapped, n=None):
    """
    The final topology run again `n` times (default: the profile's, M10),
    each in `replicates/r<i>/` with its own water box, all at once, each on
    its own CPUs in "smoke" and "dev". Returns their `RunRecord`s in order.
    """
    info = parameterization.info
    n = RERUNS[info["profile"]] if n is None else n
    for slot in range(n):  # too few cores is found before anything runs
        mdrun_options(info, slot)
    folders = [parameterization.path / "replicates" / f"r{i}" for i in range(1, n + 1)]
    for folder in folders:
        water_box(parameterization, topology, mapped, folder)
    with ThreadPoolExecutor(max_workers=max(n, 1)) as pool:
        jobs = [
            pool.submit(run, parameterization, topology, folder, slot)
            for slot, folder in enumerate(folders)
        ]
        return [job.result() for job in jobs]
