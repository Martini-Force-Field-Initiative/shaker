"""
Comparison 2, first part (plans/phase4-plan.md, "Comparisons", 2): two propers
on one central bond, with no model.

TPP's step 8 dev run (evals/phase3/results/2026-12-20_step8.md) has two propers
on the central bond PYR3-THA1 from iteration 4: D02 (PYR1-PYR3-THA1-THA2) and
D04 (PYR2-PYR3-THA1-THA2). Its iteration 9 itp, the last stable one, is run
again as iteration 10 without one of them:

  no_D04: remove_term D04;
  no_D02: remove_term D02.

Each variant works on its own copy of the run folder (OUT/<variant>/TPP). The
orchestrator's state gives iteration 9's topology and the run's candidates. The
itp is built with the agent's apply_step, run in the copy's profile (dev: the
shipped MDPs, 200 ns) on the copy's cores (slot 0 for no_D04, 1 for no_D02),
analysed as operations.analyse does, and judged with criteria and outcome as if
it were iteration 10, after runs 1-9. A crashed run's production before the
crash is compared with AA.

Usage: two_propers.py RUN OUT VARIANT [--build]
  RUN: the step 8 TPP folder (copied, never changed); OUT: where the copies go;
  --build: build the itp and print the policy's findings and the diff only.
"""

import difflib
import json
import shutil
import subprocess
import sys
from pathlib import Path

import MDAnalysis as md

import shaker
from shaker.agent import Parameterization
from shaker.agent.build import Action, apply_step
from shaker.agent.criteria import criteria, outcome
from shaker.agent.operations import ITP, analyse, run, water_box, write_itp
from shaker.agent.orchestrator import Orchestrator
from shaker.agent.policy import Policy, Run
from shaker.measurer import measure_bonded_terms
from shaker.plot import compare_bonded

shaker.set_options(show=False, progress=False, verbose=False)
D02, D04 = ("PYR1", "PYR3", "THA1", "THA2"), ("PYR2", "PYR3", "THA1", "THA2")
VARIANTS = {"no_D04": (D04, 0), "no_D02": (D02, 1)}
BASE = 9  # the last stable iteration


def say(*parts):
    print(*parts, flush=True)


def after_crash(p, candidates, cg):
    """The production before the crash, whole, compared with AA as a run is."""
    gmx = shutil.which("gmx")
    part = cg.parent / "partial"
    part.mkdir()
    for out, extra in (("pbc.xtc", []), ("pbc.pdb", ["-dump", "0"])):
        cmd = [gmx, "trjconv", "-s", str(cg / "p.tpr"), "-f", str(cg / "p.xtc")]
        cmd += ["-o", str(part / out), "-pbc", "mol", *extra]
        subprocess.run(
            cmd, input="LIG\n", text=True, capture_output=True, check=True, cwd=part
        )
    u = md.Universe(str(part / "pbc.pdb"), str(part / "pbc.xtc"))
    measured_cg = measure_bonded_terms(u, p.info["resname"], **candidates.targets)
    measured_aa = {c: candidates.measured.get(c, measured_cg[c]) for c in measured_cg}
    categories = [c for c in measured_cg if measured_cg[c]["targets"]]
    records = compare_bonded(measured_aa, measured_cg, categories=categories)
    metrics = {"note": "production before the crash", "terms": records}
    (part / "metrics.json").write_text(json.dumps(metrics, default=float))
    return part, u.trajectory.totaltime / 1000


def main(source, out, variant, build_only):
    removed, slot = VARIANTS[variant]
    here = out / variant
    root = here / "TPP"
    if not root.exists():
        here.mkdir(parents=True, exist_ok=True)
        shutil.copytree(source, root)
    with Parameterization.open(root) as p:
        o = Orchestrator(p)
        o._setup()
        o._load_runs()
        found, runs = o.candidates, o.runs[:BASE]
        base = runs[-1]
        say(
            f"base: iteration {BASE}, stable {base.stable}; {len(o.runs)} runs in the copy"
        )
        write_itp(base.topology, here)
        written = (here / ITP).read_text()
        original = (root / o.state["runs"][BASE - 1]["folder"] / ITP).read_text()
        if written != original:
            raise SystemExit(
                "iteration 9's topology doesn't write iteration 9's itp again"
            )
        (here / ITP).rename(here / "base_CG.itp")

        c = found.find(removed)
        action = Action(
            "remove_term", c.id, f"comparison 2, {variant}: one proper per central bond"
        )
        say(f"{variant}: remove_term {c.name} ({c.id}, tags {c.tags})")
        verdict = Policy(found, o.start, runs).check([action])
        refused = [str(f) for f in verdict.errors + verdict.warnings]
        say("the policy on this action:", refused or "nothing refused")
        new = apply_step(
            [action], found, base.topology, base.comparison, iteration=BASE + 1
        )
        cg = here / ("build" if build_only else "cg")
        cg.mkdir(exist_ok=build_only)
        write_itp(new, cg)
        diff = difflib.unified_diff(
            original.splitlines(),
            (cg / ITP).read_text().splitlines(),
            "iteration 9",
            variant,
            lineterm="",
            n=0,
        )
        say("\n".join(diff))
        if build_only:
            return

        water_box(p, new, o.mapped, run_dir=cg)
        record = run(p, new, run_dir=cg, slot=slot)
        say(
            f"run: {record.status}, {record.wall_s / 60:.1f} min, folder {record.folder}, error {record.error}"
        )
        summary = {
            "variant": variant,
            "removed": "-".join(removed),
            "status": record.status,
            "folder": str(record.folder),
            "policy": refused,
        }
        if record.status == "finished":
            entry = analyse(p, o.mapped, found, record, note=f"comparison 2, {variant}")
            test = Run.from_history(new, entry)
            checks = criteria(found, [*runs, test])
            result = outcome(o.gates, found, [*runs, test], profile=p.info["profile"])
            for check in checks:
                say(f"{check.id} {check.status}: {check.message}")
            say(f"label {result.label}: {result.message}")
            summary.update(
                sasa_pct=entry.get("sasa_pct"),
                overlap_mean_oc=entry.get("overlap_mean_oc"),
                checks=[
                    {
                        "id": c.id,
                        "status": c.status,
                        "message": c.message,
                        "terms": c.terms,
                        "caveats": c.caveats,
                    }
                    for c in checks
                ],
                label=result.label,
                message=result.message,
            )
        elif record.status == "crashed":
            part, ns = after_crash(p, found, cg)
            say(
                f"crashed after {ns:.2f} ns; the part before the crash compared in {part}"
            )
            summary.update(
                ns_before_crash=ns,
                partial=str(part),
                failed=(record.result or {}).get("failed"),
            )
        (here / "summary.json").write_text(json.dumps(summary, indent=1, default=str))
        say(json.dumps(summary, indent=1, default=str))


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    main(Path(args[0]), Path(args[1]), args[2], "--build" in sys.argv)
