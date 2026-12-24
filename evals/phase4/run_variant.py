"""
One molecule's parameterization with the RulesDecider and candidate rule changes from `variants.py` (phase4-plan.md,
comparisons and V), dev profile, as Phase 3's exit runs (evals/phase3/run_exit.py: inputs, cores, GROMACS).

Usage: run_variant.py MOL OUT VARIANT [VARIANT ...]   create OUT/MOL (must not exist) and run it
       run_variant.py MOL OUT --resume                reopen OUT/MOL, with the variants its journal names

The variants go into the journal (a `variants` event) before the orchestrator runs, so the record says which rules
the run had.
"""

import importlib.util
import json
import sys
import time
from pathlib import Path

import shaker
from shaker.agent import Orchestrator, Parameterization

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import variants

SPEC = importlib.util.spec_from_file_location(
    "run_exit", HERE.parent / "phase3" / "run_exit.py"
)
run_exit = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(run_exit)
shaker.set_options(show=False, progress=False, verbose=False)


def main(mol, out, names, resume):
    folder = Path(out).resolve() / mol
    t0 = time.time()
    print(f"[{time.strftime('%H:%M:%S')}] {'resume' if resume else 'create'} {folder}")
    if resume:
        parameterization = Parameterization.open(folder)
        names = next(
            e["names"] for e in parameterization.journal() if e["event"] == "variants"
        )
    else:
        structure, trajectory, mapping = run_exit.inputs(mol)
        parameterization = Parameterization.create(
            folder,
            structure,
            trajectory,
            next(iter(mapping)),
            mapping,
            profile="dev",
            cores=run_exit.CORES[mol],
            gmx_loc=run_exit.GMX,
        )
        parameterization.log("variants", names=names, source="evals/phase4/variants.py")
    variants.use(names)
    print(f"variants: {', '.join(names) or 'none'}")
    with parameterization:
        summary = Orchestrator(parameterization).run()
    print(f"\n[{time.strftime('%H:%M:%S')}] done in {time.time() - t0:.0f} s")
    print(f"label: {summary['label']}\nmessage: {summary['message']}")
    for key in ("iterations", "itp", "itp_to_use", "decisions", "re_asks"):
        print(f"{key}: {summary[key]}")
    for row in summary["history"]:
        print(" ", json.dumps(row))
    print("reruns:", json.dumps(summary["reruns"]))


if __name__ == "__main__":
    args = sys.argv[1:]
    resume = "--resume" in args
    args = [a for a in args if a != "--resume"]
    if len(args) < 2 or args[0] not in run_exit.CORES or (not resume and len(args) < 3):
        sys.exit(__doc__)
    known = [*variants.VARIANTS, *variants.CHANGES]  # the others only reach a model
    unknown = [n for n in args[2:] if n not in known]
    if unknown:
        sys.exit(f"unknown variants: {', '.join(unknown)}; known: {', '.join(known)}")
    main(args[0], args[1], args[2:], resume)
