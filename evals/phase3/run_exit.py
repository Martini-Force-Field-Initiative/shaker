"""
Phase 3 step 6, the exit: one molecule's parameterization with the orchestrator
and the RulesDecider, dev profile (shipped MDPs, 200 ns, 3 reruns of the final
itp; phase3-plan.md I and J).

Usage: run_exit.py MOL OUT            create OUT/MOL (must not exist) and run it
       run_exit.py MOL OUT --resume   reopen OUT/MOL and go on

Inputs (phase3-plan.md, "Inputs"), read only:
- 1MNA, GPC, TPP: the AA files of tutorials/param_examples (1 µs, a frame every
  200 ps); the mapping from the database .map file with the bead types of the
  database itp (shaker_agent_work/pe/<MOL>/mapping.json, built by pe/prep.py).
- LTRP: the AA files of tutorials/param_examples (500 ns, 200 ps); the mapping
  of shaker_agent_work/vsites/ltrp with the database itp's bead types.
- NAPH, 2T: our own OPLS-AA runs (500 ns; a frame every 160 ps, as the runs
  wrote every 80 ps) and their mappings (shaker_agent_work/strategies/<MOL>).
Only bead types are taken from an itp; no bonded term (M4, M14).

Each molecule gets 12 CPUs of its own on one NUMA node: one run at a time, then
the three reruns side by side, 4 threads each (CORES).
"""

import json
import sys
import time
from pathlib import Path

import shaker
from shaker.agent import Orchestrator, Parameterization

shaker.set_options(show=False, progress=False, verbose=False)
W = Path("/local/pcardona/shaker_agent_work")
EXAMPLES = Path(__file__).resolve().parents[2] / "tutorials/param_examples"
GMX = "/DAMM/software/gromacs/trixie/AVX_512/gromacs-2023.5/bin"
# First logical CPU and count. NUMA node 0: CPUs 0-63, node 1: 64-127 (with
# their second threads at +128, which the pinning leaves free).
CORES = {
    "1MNA": (4, 12),
    "GPC": (16, 12),
    "TPP": (28, 12),
    "LTRP": (40, 12),
    "NAPH": (64, 12),
    "2T": (76, 12),
}
LTRP_TYPES = {
    "BB0": ("SQ4p", 1),
    "BB1": ("SQ5n", -1),
    "SC1": ("TC4", 0),
    "SC2": ("TN6d", 0),
    "SC3": ("TC5", 0),
    "SC4": ("TC5", 0),
    "SC5": ("TC5", 0),
}


def _json(path):
    return json.loads(Path(path).read_text())


def inputs(mol):
    """Structure, trajectory and mapping of a molecule of the 7b test set."""
    if mol in ("1MNA", "GPC", "TPP"):
        aa = EXAMPLES / mol / f"{mol}_AA"
        return (
            aa.with_suffix(".pdb"),
            aa.with_suffix(".xtc"),
            _json(W / f"pe/{mol}/mapping.json"),
        )
    if mol == "LTRP":
        atoms = _json(W / "vsites/ltrp/mapping_atoms_only.json")["LIG"]
        mapping = {
            "LIG": {
                bead: {"type": kind, "charge": charge, "atoms": atoms[bead]["atoms"]}
                for bead, (kind, charge) in LTRP_TYPES.items()
            }
        }
        return EXAMPLES / "LTRP/LTRP.gro", EXAMPLES / "LTRP/LTRP.xtc", mapping
    aa = W / f"strategies/{mol}/aa500/{mol}"
    mapping = _json(W / f"strategies/{mol}/mapping.json")
    return aa.with_suffix(".gro"), aa.with_suffix(".xtc"), mapping


def main(mol, out, resume):
    folder = Path(out).resolve() / mol
    t0 = time.time()
    print(f"[{time.strftime('%H:%M:%S')}] {'resume' if resume else 'create'} {folder}")
    if resume:
        parameterization = Parameterization.open(folder)
    else:
        structure, trajectory, mapping = inputs(mol)
        parameterization = Parameterization.create(
            folder,
            structure,
            trajectory,
            next(iter(mapping)),
            mapping,
            profile="dev",
            cores=CORES[mol],
            gmx_loc=GMX,
        )
    with parameterization:
        summary = Orchestrator(parameterization).run()
    print(f"\n[{time.strftime('%H:%M:%S')}] done in {time.time() - t0:.0f} s")
    print(f"label: {summary['label']}\nmessage: {summary['message']}")
    for key in ("iterations", "itp", "last_passing_itp", "decisions", "re_asks"):
        print(f"{key}: {summary[key]}")
    for row in summary["history"]:
        print(" ", json.dumps(row))
    print("reruns:", json.dumps(summary["reruns"]))


if __name__ == "__main__":
    if len(sys.argv) < 3 or sys.argv[1] not in CORES:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], "--resume" in sys.argv[3:])
