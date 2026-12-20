"""
Phase 3 step 8 check (M49): an exit run judged again with the current code.

At each stored run k, the step `_plan` would take now against the step the run
took, up to the first difference; after the last run, the label. Stored
comparisons predate M49's `compare_bonded`, so the `mean_off` of multimodal
dihedrals is cleared, as it now computes it.

The orchestrator may analyse runs and measure alternatives, and write them:
give it a copy of the molecule's folder, never the original.

Usage: rejudge_step8.py COPY [REPORT]   COPY: a copy of <exit>/<MOL>; the report also to REPORT
"""

import sys
from pathlib import Path

import shaker
from shaker.agent import Parameterization
from shaker.agent.criteria import criteria
from shaker.agent.orchestrator import Orchestrator


def rejudge(root):
    out = []

    def say(*parts):
        line = " ".join(str(p) for p in parts)
        out.append(line)
        print(line, flush=True)

    with Parameterization.open(root) as p:
        o = Orchestrator(p)
        o._setup()
        o._load_runs()
        found, every, steps = o.candidates, list(o.runs), o.state["steps"]
        multi = {
            c.name for c in found if c.kind == "dihedral" and "multimodal" in c.tags
        }
        for run in every:
            for r in run.comparison or ():
                if r["term"] in multi:
                    r["mean_off"] = False
        near = {
            c.name: found.near_linear_angle(c).name
            for c in found
            if found.near_linear_angle(c)
        }
        say(
            f"== {Path(root).name}: {len(every)} runs; exit label {o.state['outcome']['label']}"
        )
        say("multimodal dihedrals:", sorted(multi))
        say("dihedrals with a near-linear angle:", near)
        diverged = False
        for k in range(1, len(every) + 1):
            o.runs = every[:k]
            # the alternatives measured so far, as a real run has them
            for i in range(k):
                o._complete(i)
            c3 = criteria(found, o.runs)[2]
            say(
                f"after run {k}: C3 {c3.status} {c3.terms if c3.status == 'fail' else ''}"
            )
            plan = o._plan()
            o.runs = every[:k]  # _plan may have measured alternatives; same runs
            made = steps[k] if k < len(steps) else None
            made_s = (
                sorted(f"{a['action']} {a['target']}" for a in made["actions"])
                if made
                else None
            )
            if plan is None:
                would = None
            elif plan[0] == "D2":
                would = "D2"
            else:
                actions, diagnosis = o.rules.step(plan[1])
                would = sorted(f"{a.action} {a.target}" for a in actions)
            if made is None:
                result = o._outcome(plan is not None)
                say(
                    f"   now: {'go on: ' + str(would) if plan else 'nothing left'}; label {result.label}"
                )
                say(f"   message: {result.message}")
                for cav in result.caveats:
                    say(f"   caveat: {cav}")
                break
            same = (would == "D2" and made["point"] == "D2") or would == made_s
            say(f"   now: {would}\n   exit: {made['point']} {made_s}")
            if not same:
                say(f"   DIVERGES at the step after run {k}")
                if plan and plan[0] == "D3":
                    say(f"   diagnosis: {diagnosis}")
                diverged = True
                break
        if not diverged and k == len(every):
            say("   same path as the exit")
    return out


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        sys.exit(__doc__)
    shaker.set_options(show=False, progress=False, verbose=False)
    lines = rejudge(Path(sys.argv[1]))
    if len(sys.argv) == 3:
        Path(sys.argv[2]).write_text("\n".join(lines) + "\n")
