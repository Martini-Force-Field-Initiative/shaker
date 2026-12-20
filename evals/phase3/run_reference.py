"""
Phase 3 step 6, context only (roadmap 7b, M4): a molecule's reference itp run
and compared with the AA reference the exit uses, as roadmap 4b did for 1MNA,
GPC and TPP.

Usage: run_reference.py MOL OUT CPU    MOL: LTRP, NAPH or 2T; OUT/MOL must not
                                       exist; 4 threads from logical CPU `CPU`
       run_reference.py MOL OUT CPU --analyse
                                       measure the run in OUT/MOL again

The itp is used as published: LTRP's from the database
(tutorials/param_examples/itps), NAPH's and 2T's from the paper (Alessandri et
al. 2022; shaker_agent_work/strategies/download). The mapping and the AA files
are run_exit.py's. Shipped MDPs, 200 ns, one run. Measured as the exit measures
its runs: the reference's own terms (bonds and constraints, angles, dihedrals)
with `compare_bonded`, the overlap matrix and the SASA. NAPH and 2T were fitted
to the paper's AA data, not to our OPLS-AA runs.

Two itps name their beads unlike our mappings, so the CG structure is read
from a relabelled copy (the trajectory and the run are untouched): LTRP's
numbers SC4 and SC5 the other way round from its own .map (its constraints fit
the mapped AA only with the two swapped: AA SC1-SC5 3.90 Å, its "SC1-SC4"
4.04 Å; same type, charge and mass, and SC3's site uses both alike), and 2T's
puts each thiophene in its own residue.
"""

import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

import MDAnalysis as md

import shaker
from shaker import (
    assess_overlap_matrix,
    compare_bonded,
    map_aa2cg,
    measure_bonded_terms,
    prepare_setup_water,
    run_SASA,
    runSim,
    sasa_summary,
)
from shaker.agent.operations import mdrun_options
from shaker.agent.tags import is_off

sys.path.insert(0, str(Path(__file__).parent))
from run_exit import EXAMPLES, GMX, W, inputs

shaker.set_options(show=False, progress=False, verbose=False)
ITPS = {
    "LTRP": EXAMPLES / "itps/LTRP.itp",
    "NAPH": W / "strategies/download/NAPH/NAPH.itp",
    "2T": W / "strategies/download/2T/2T.itp",
}
SECTIONS = {"bonds": 2, "constraints": 2, "angles": 3, "dihedrals": 4}
RENAME = {"LTRP": {"SC4": "SC5", "SC5": "SC4"}}  # the itp's name: ours


def reference_terms(itp):
    """
    Bead-name tuples of the itp's bonds and constraints, angles and dihedrals,
    by length; a pair in both branches of `#ifdef FLEXIBLE` once.
    """
    names, found, section = {}, {2: [], 3: [], 4: []}, None
    for raw in Path(itp).read_text().splitlines():
        line = raw.split(";")[0].strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("["):
            section = line.strip("[] ").lower()
            continue
        fields = line.split()
        if section == "atoms":
            names[fields[0]] = fields[4]
        n = SECTIONS.get(section)
        if n:
            beads = tuple(names[i] for i in fields[:n])
            if beads not in found[n] and beads[::-1] not in found[n]:
                found[n].append(beads)
    return found


def _sasa(root, name):
    return next(row for row in sasa_summary(root, verbose=False) if row["name"] == name)


def relabelled(pdb, out, resname, rename):
    """A copy of a CG structure in our names, the molecule in one residue."""
    lines, first = [], None
    for line in Path(pdb).read_text().splitlines(True):
        if line.startswith(("ATOM", "HETATM")) and line[17:21].strip() == resname:
            first = first or line[22:26]
            name = line[12:16].strip()
            if name in rename:
                line = line[:12] + line[12:16].replace(name, rename[name]) + line[16:]
            line = line[:22] + first + line[26:]
        lines.append(line)
    Path(out).write_text("".join(lines))
    return out


def run(mol, folder, structure, trajectory, mapping, options):
    """The mapped AA, its SASA, the water box and the run; runSim's result."""
    resname = next(iter(mapping))
    folder.mkdir(parents=True)  # an error if it exists
    aa = folder / "aa"
    aa.mkdir()
    map_aa2cg(structure, trajectory, mapping, outdir=aa, report=False)
    gro, xtc = aa / "cg_mapped.gro", aa / "cg_mapped.xtc"
    run_SASA("AA", structure, trajectory, resname, dir_out=aa, gmx_loc=GMX)
    run_SASA(
        "CG_Mapped",
        gro,
        xtc,
        resname,
        isCG=True,
        mapping=mapping,
        dir_out=aa,
        gmx_loc=GMX,
    )
    cg = folder / "cg"
    cg.mkdir()
    shutil.copy(ITPS[mol], cg / "initial_CG.itp")
    prepare_setup_water(gro, "initial_CG.itp", resname=resname, gmx_loc=GMX, run_dir=cg)
    return runSim(**options, mapping=mapping, gmx_loc=GMX, run_dir=cg)


def analyse(mol, folder, folder_run, mapping, result):
    """The run against AA, on the reference's own terms, in our bead names."""
    resname, rename = next(iter(mapping)), RENAME.get(mol, {})
    aa = folder / "aa"
    u_aa = md.Universe(str(aa / "cg_mapped.gro"), str(aa / "cg_mapped.xtc"))
    pdb = relabelled(folder_run / "pbc.pdb", folder / "cg_ours.pdb", resname, rename)
    u_cg = md.Universe(str(pdb), str(folder_run / "pbc.xtc"))
    terms = {
        n: [tuple(rename.get(b, b) for b in t) for t in found]
        for n, found in reference_terms(ITPS[mol]).items()
    }
    measured_aa = measure_bonded_terms(u_aa, resname, terms[2], terms[3], terms[4])
    measured_cg = measure_bonded_terms(u_cg, resname, terms[2], terms[3], terms[4])
    categories = [c for c, m in measured_aa.items() if m["targets"]]
    records = compare_bonded(measured_aa, measured_cg, categories=categories)
    overlap, _, _ = assess_overlap_matrix(
        u_aa,
        u_cg,
        resname,
        bead_names=list(mapping[resname]),  # our order, whatever the itp's
        outfile=None,
        show=False,
        verbose=False,
    )
    run_SASA(
        "CG",
        pdb,
        folder_run / "pbc.xtc",
        resname,
        isCG=True,
        mapping=mapping,
        dir_out=folder_run,
        gmx_loc=GMX,
    )
    production = result["stages"]["prod"]
    return {
        "status": "finished",
        "run": str(folder_run),
        "renamed": rename,
        "stable": result["ok"],
        "flags": {s: r["flags"] for s, r in result["stages"].items() if r["flags"]},
        "production_ns": production["nsteps"] * production["dt"] / 1000,
        "mean_oc": overlap["summary"]["mean_oc"],
        "sasa_pct": 100
        * _sasa(folder_run / "SASA", "CG")["mean"]
        / _sasa(aa / "SASA", "AA")["mean"],
        "sasa_mapped_pct": _sasa(aa / "SASA", "CG_Mapped")["pct"],
        "counts": {s: sum(r["status"] == s for r in records) for s in "✓⚠✗"},
        # ✗ or mean-off, multimodal ones aside: 4b's "skill stop check"
        "off": [
            r["term"]
            for r in records
            if is_off(r) and "multimodal" not in r.get("hints", [])
        ],
        "mean_off": [r["term"] for r in records if r["mean_off"]],
        "terms": [
            {k: r[k] for k in ("term", "oc", "status", "mean_off", "delta")}
            for r in records
        ],
    }


def main(mol, out, cpu, again=False):
    t0 = time.time()
    folder = Path(out).resolve() / mol
    structure, trajectory, mapping = inputs(mol)
    options = mdrun_options(
        {"profile": "dev", "cores": {"first": cpu, "count": 4}, "mdrun": None}
    )
    context = {"molecule": mol, "itp": str(ITPS[mol]), "mdrun": options["prodOPT"]}
    print(f"[{time.strftime('%H:%M:%S')}] {mol}: {ITPS[mol]}", flush=True)
    if again:
        [folder_run] = sorted((folder / "cg").glob("iter_*"))
        result = json.loads((folder_run / "run.json").read_text())
    else:
        try:
            result = run(mol, folder, structure, trajectory, mapping, options)
        except (subprocess.CalledProcessError, RuntimeError) as err:
            context |= {"status": "crashed", "error": str(err).splitlines()[0]}
            (folder / "context.json").write_text(json.dumps(context, indent=1))
            raise
        folder_run = Path(result["iter_dir"])
    context |= analyse(mol, folder, folder_run, mapping, result)
    context["analysed_again" if again else "wall_s"] = again or round(time.time() - t0)
    (folder / "context.json").write_text(json.dumps(context, indent=1, default=str))
    print(json.dumps({k: v for k, v in context.items() if k != "terms"}, indent=1))


if __name__ == "__main__":
    if len(sys.argv) not in (4, 5) or sys.argv[1] not in ITPS:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]), "--analyse" in sys.argv[4:])
