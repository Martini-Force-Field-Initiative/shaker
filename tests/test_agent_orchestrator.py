"""Tests for shaker/agent/orchestrator.py: whole parameterizations with a fake runner.

The molecule is the chain A-B-C-D-E-F with made-up AA distributions. The fake
runner writes `iter_*` and `failed_*` folders as `runSim` and
`record_iteration` do, with a `run.json` and a `metrics.json`, so the real
`iteration_history` reads them back, on a resume too. What each run gives
comes from its topology: a term listed in `NEEDS` is off until the topology
has it.
"""

import json
import shutil
import threading
from collections import Counter
from pathlib import Path

import pytest
from agent_test_data import CHAIN, gauss, measured

from shaker import compare_bonded
from shaker.agent import (
    Candidates,
    Check,
    Parameterization,
    ParameterizationError,
    RulesDecider,
    Topology,
)
from shaker.agent import parameterization as parameterization_module
from shaker.agent.criteria import PRODUCTION_NS
from shaker.agent.deciders import ReplayDecider
from shaker.agent.operations import ITP, Mapped, RunRecord, write_itp
from shaker.agent.orchestrator import Orchestrator, _batches
from shaker.agent.parameterization import _dumps
from shaker.system_builders import iteration_history

BEADS = "ABCDEF"
MAPPING = {
    "MOL": {
        b: {"type": "TC1", "charge": 0, "atoms": [f"C{i}"]} for i, b in enumerate(BEADS)
    }
}
AA = {
    "distances": {
        **{
            f"{a}-{b}": [(9.0, 0.5, 1)]
            for i, a in enumerate(BEADS)
            for b in BEADS[i + 1 :]
        },
        **{pair: [(3.5, 0.3, 1)] for pair in ("A-B", "B-C", "C-D", "D-E", "E-F")},
        "A-C": [(5.0, 0.2, 1)],  # a close pair
    },
    "angles": {
        "A-B-C": [(100, 8, 1)],
        "B-C-D": [(105, 8, 1)],
        "C-D-E": [(110, 20, 1)],
        "D-E-F": [(115, 20, 1)],
        "A-C-D": [(90, 8, 1)],  # skips B
    },
    "dihedrals": {
        "A-B-C-D": [(60, 20, 1)],
        "B-C-D-E": [(0, 1000, 1)],  # flat
        "C-D-E-F": [(60, 50, 1)],  # borderline
    },
}
DEFAULT = {2: [(9.0, 0.5, 1)], 3: [(100, 10, 1)], 4: [(0, 1000, 1)]}  # added later
CATEGORY = {2: "distances", 3: "angles", 4: "dihedrals"}
OFF = {  # CG distributions that don't match AA: ✗ and mean-off
    "A-B-C": [(70, 8, 1)],
    "B-C-D": [(70, 8, 1)],
    "A-B-C-D": [(-60, 20, 1)],
    "C-D-E-F": [(-60, 50, 1)],
    "A-B-C-E": [(-60, 20, 1)],  # an alternative of A-B-C-D (S11)
}
WIDTHS = {  # in `off`: ✗, the mean right
    "A-B-C:narrow": [(100, 3, 1)],
    "A-B-C:narrower": [(100, 2, 1)],
}
PROD = {"nsteps": round(PRODUCTION_NS * 1000 / 0.02), "dt": 0.02}
# The terms each scenario's runs miss until the topology has them.
NEEDS = {"A-B-C": "angle", "B-C-D": "angle", "A-B-C-D": "proper"}


class Interrupted(BaseException):
    """The process killed at a chosen point."""


def chain_cg(needs=NEEDS, always=()):
    """What a run gives: the missing `needs` and `always` off, a better overlap."""

    def behaviour(topology, run_dir):
        off = [n for n in needs if topology.find(n.split("-")) is None]
        off += [n for n in always if n not in off]
        return {"off": off, "overlap": 0.50 + 0.03 * (len(needs) - len(off))}

    return behaviour


def comparison(candidates, off, names=None):
    """`compare_bonded` of AA and a run that misses the terms in `off`."""
    aa, cg = {}, {}
    for category, m in candidates.measured.items():
        keep = [
            i
            for i, t in enumerate(m["targets"])
            if names is None or "-".join(t) in names
        ]
        if not keep:
            continue
        targets = [m["targets"][i] for i in keep]
        aa[category] = {
            "bins": m["bins"],
            "targets": targets,
            "hist": [m["hist"][i] for i in keep],
        }
        cg[category] = {
            "bins": m["bins"],
            "targets": targets,
            "hist": [
                gauss(category, *peaks) if (peaks := _cg(t, off)) else m["hist"][i]
                for i, t in zip(keep, targets, strict=True)
            ],
        }
    return compare_bonded(aa, cg, categories=list(aa))


def _cg(target, off):
    """The CG peaks of a target the run misses, or None."""
    name = "-".join(target)
    if name in off:
        return OFF[name]
    return next((WIDTHS[o] for o in off if o.startswith(f"{name}:")), None)


class FakeOperations:
    """
    `operations.py` without GROMACS or MDAnalysis. `behaviour(topology,
    run_dir)` says what a run gives: off (terms ✗), overlap, and crash,
    lincs or technical. `stop` = (operation, call) raises `Interrupted`
    there; for "run", after its folder is written.
    """

    def __init__(self, behaviour=None, sasa=101.0, whole=True, stop=None):
        self.behaviour = behaviour or chain_cg()
        self.sasa, self.whole, self.stop = sasa, whole, stop
        self.calls, self._lock = Counter(), threading.Lock()  # reruns: threads

    def _call(self, name):
        with self._lock:
            self.calls[name] += 1
            n = self.calls[name]
        if self.stop == (name, n) and name != "run":
            raise Interrupted(name)
        return n

    # AA side
    def mapped(self, p):
        return Mapped(p.path / "aa" / "cg_mapped.gro", p.path / "aa" / "cg_mapped.xtc")

    def map_aa(self, p):
        self._call("map_aa")
        return self.mapped(p)

    def mapping_sasa(self, p, mapped):
        self._call("mapping_sasa")
        return {"AA": {"mean": 10.0}, "CG_Mapped": {"pct": self.sasa}}

    def survey(self, p, mapped):
        self._call("survey")
        return CHAIN, []

    def inputs_whole(self, p, mapped, found):
        self._call("inputs_whole")
        if self.whole:
            return Check("G3", "pass", "inputs complete, molecules whole")
        return Check("G3", "fail", "molecules split by the box")

    def measure_aa(self, p, mapped, found):
        self._call("measure_aa")
        return Candidates(found, measured(**AA))

    def first_topology(self, p, mapped, candidates, units):
        self._call("first_topology")
        return Topology.from_mapping(p.mapping, "MOL")

    def measure_targets(self, p, mapped, candidates, beads):
        self._call("measure_targets")
        before = len(candidates)
        found = {}
        for t in beads:
            name = "-".join(t)
            peaks = AA[CATEGORY[len(t)]].get(name, DEFAULT[len(t)])
            found.setdefault(CATEGORY[len(t)], {})[name] = peaks
        candidates.add(measured(**found))
        new = list(candidates)[before:]
        p.log("targets_measured", added={c.id: c.name for c in new})
        return new

    def compare_missing(self, p, candidates, folder, records):
        self._call("compare_missing")
        have = {r["term"] for r in records or ()}
        names = {c.name for c in candidates} - have
        if not names:
            return []
        fake = json.loads((Path(folder) / "fake.json").read_text())
        return comparison(candidates, fake["off"], names)

    # CG side
    def water_box(self, p, topology, mapped, run_dir=None):
        self._call("water_box")
        run_dir = Path(run_dir or p.path / "cg")
        run_dir.mkdir(parents=True, exist_ok=True)
        write_itp(topology, run_dir)
        (run_dir / "memion_2.gro").write_text("box")

    def write_itp(self, topology, run_dir):
        return write_itp(topology, run_dir)

    def run(self, p, topology, run_dir=None, slot=0):
        call = self._call("run")
        run_dir = Path(run_dir or p.path / "cg")
        sha = write_itp(topology, run_dir)
        b = {"sasa": 103.0, **self.behaviour(topology, run_dir)}
        p.log("run_started", run_dir=run_dir, itp_sha256=sha)
        if b.get("technical"):
            p.log("run_finished", run_dir=run_dir, status="technical")
            return RunRecord("technical", run_dir, sha, error="fake technical failure")
        n = len(iteration_history(run_dir))
        crash = b.get("crash", False)
        flags = (
            ["did not finish"]
            if crash
            else ["3 LINCS warnings"]
            if b.get("lincs")
            else []
        )
        result = {
            "ok": not flags,
            "stages": {
                "min": {"flags": []},
                "rel": {"flags": []},
                "prod": {**PROD, "flags": flags},
            },
            "itp_sha256": {ITP: sha},
        }
        if crash:
            result["failed"] = {"stage": "prod", "reason": "fake crash"}
        folder = run_dir / f"{'failed' if crash else 'iter'}_{n}_20261219_{n:06d}"
        folder.mkdir()
        shutil.copy(run_dir / ITP, folder / ITP)
        (folder / "fake.json").write_text(json.dumps(b))
        (folder / "run.json").write_text(json.dumps(result))
        if self.stop == ("run", call):
            raise Interrupted("run")
        status = "crashed" if crash else "finished"
        p.log("run_finished", run_dir=run_dir, status=status, folder=folder)
        return RunRecord(status, run_dir, sha, folder, result, None, 1.0)

    def analyse(self, p, mapped, candidates, record, note=""):
        self._call("analyse")
        fake = json.loads((record.folder / "fake.json").read_text())
        metrics = {
            "note": note,
            "sasa_pct": fake["sasa"],
            "overlap_mean_oc": fake["overlap"],
            "bonded": {},
            "terms": comparison(candidates, fake["off"]),
        }
        (record.folder / "metrics.json").write_text(_dumps(metrics))
        return next(
            e for e in iteration_history(record.run_dir) if e["dir"] == record.folder
        )


@pytest.fixture(autouse=True)
def quick_probes(monkeypatch):
    """No nvidia-smi, gmx or git calls."""
    monkeypatch.setattr(parameterization_module, "hardware", lambda: {"cpus": 4})
    monkeypatch.setattr(
        parameterization_module, "versions", lambda gmx_loc="": {"x": "1"}
    )


@pytest.fixture
def inputs(tmp_path):
    structure, trajectory = tmp_path / "aa.gro", tmp_path / "aa.xtc"
    structure.write_text("structure")
    trajectory.write_bytes(b"trajectory")
    return structure, trajectory


def create(path, inputs, **options):
    options = {"profile": "dev", "cores": (0, 12)} | options
    return Parameterization.create(path, *inputs, "MOL", MAPPING, **options)


def parameterize(path, inputs, operations, decider=None, **options):
    with create(path, inputs, **options) as p:
        return Orchestrator(p, decider, operations).run()


def resume(path, operations, decider=None):
    with Parameterization.open(path) as p:
        return Orchestrator(p, decider, operations).run()


def state(path):
    return json.loads((Path(path) / "state.json").read_text())


def journal(path):
    lines = (Path(path) / "journal.jsonl").read_text().splitlines()
    return [json.loads(line) for line in lines]


def steps(path):
    return [
        (s["point"], s["stage"], [f"{a['action']} {a['target']}" for a in s["actions"]])
        for s in state(path)["steps"]
    ]


# The parts of a summary that don't depend on interruptions.
SAME = (
    "label",
    "message",
    "iterations",
    "itp",
    "last_passing_itp",
    "itp_to_use",
    "history",
    "reruns",
    "unfixable",
    "objections",
    "checks",
    "caveats",
    "notes",
)


class TestAccepted:
    def test_to_the_reruns(self, tmp_path, inputs):
        summary = parameterize(tmp_path / "p", inputs, FakeOperations())
        assert summary["label"] == "accepted", summary["message"]
        assert steps(tmp_path / "p") == [
            (
                "D1",
                1,
                [
                    "add_bond P01",
                    "add_bond P06",
                    "add_bond P10",
                    "add_bond P13",
                    "add_bond P15",
                ],
            ),
            ("D2", 2, ["add_angle A01", "add_angle A02"]),
            ("D3", 3, ["add_proper D01"]),
        ]
        assert summary["iterations"] == 3
        assert summary["itp"] == f"cg/iter_2_20261219_000002/{ITP}"
        assert summary["last_passing_itp"] is None
        [reruns] = summary["reruns"]
        assert reruns["iteration"] == 3
        assert [r["folder"] for r in reruns["runs"]] == [
            f"replicates/r{i}/iter_0_20261219_000000" for i in (1, 2, 3)
        ]
        st = state(tmp_path / "p")
        assert st["stage"] == "done" and st["outcome"]["label"] == "accepted"
        assert st["boxes"] == ["cg", "replicates/r1", "replicates/r2", "replicates/r3"]
        assert [h["c3"] for h in summary["history"]] == ["fail", "fail", "pass"]
        # D1–D3 and a D4 after each run
        points = [
            e["point"] for e in journal(tmp_path / "p") if e["event"] == "decision"
        ]
        assert points == ["D1", "D4", "D2", "D4", "D3", "D4"]
        assert summary["decisions"] == 6 and summary["re_asks"] == 0

    def test_a_finished_parameterization_is_left_as_it_is(self, tmp_path, inputs):
        summary = parameterize(tmp_path / "p", inputs, FakeOperations())
        operations = FakeOperations()
        assert resume(tmp_path / "p", operations) == summary
        assert sum(operations.calls.values()) == 0

    def test_a_technical_failure_is_retried(self, tmp_path, inputs):
        first = {"done": False}

        def behaviour(topology, run_dir):
            if not first["done"]:
                first["done"] = True
                return {"technical": True}
            return chain_cg()(topology, run_dir)

        summary = parameterize(tmp_path / "p", inputs, FakeOperations(behaviour))
        assert summary["label"] == "accepted"
        assert [
            e["what"] for e in journal(tmp_path / "p") if e["event"] == "retry"
        ] == ["iteration 1"]


class TestNotAcceptable:
    def test_nothing_left(self, tmp_path, inputs):  # M39, S11, M43
        # A-B-C-D stays off with its proper, which has no reference to shift
        # (R35). Its alternative A-B-C-E is measured, in AA and in every run;
        # it needs the angle B-C-E first, which skips D over B-C-D (R30).
        operations = FakeOperations(chain_cg(always=["A-B-C-D"]))
        summary = parameterize(tmp_path / "p", inputs, operations)
        assert summary["label"] == "not_acceptable"
        assert "no allowed change is left" in summary["message"]
        assert summary["iterations"] == 3
        added = state(tmp_path / "p")["added_targets"]
        assert [t["beads"] for t in added] == [["B", "C", "E"], ["A", "B", "C", "E"]]
        [unfixable] = summary["unfixable"]
        assert unfixable["term"] == "A-B-C-D"
        assert list(unfixable["alternatives"]) == ["A-B-C-E"]
        assert unfixable["alternatives"]["A-B-C-E"].startswith("R30")
        assert unfixable["own"].startswith("R35")  # no reference to shift
        assert operations.calls["compare_missing"] >= 3  # each run compared on them

    def test_an_alternative_counts_once_it_has_a_term(self, tmp_path, inputs):  # M47
        # As above, with the alternative A-B-C-E off too: a caveat, not a failing
        # term, as the topology has no term on it.
        stuck = chain_cg(always=["A-B-C-D", "A-B-C-E"])
        summary = parameterize(tmp_path / "p", inputs, FakeOperations(stuck))
        added = state(tmp_path / "p")["added_targets"]
        assert all(t["alternative"] for t in added)
        [c3] = [c for c in summary["checks"] if c["id"] == "C3"]
        assert c3["terms"] == ["A-B-C-D"]
        assert any(
            c.startswith("A-B-C-E OC") and "an alternative to a failing term (S11)" in c
            for c in c3["caveats"]
        )

    def test_a_refinement_without_effect(self, tmp_path, inputs):  # S16
        # A-B-C stays as narrow however its k is scaled: after two scalings that
        # don't move its OC, a third is refused, and nothing is left.
        operations = FakeOperations(chain_cg(always=["A-B-C:narrow"]))
        summary = parameterize(tmp_path / "p", inputs, operations)
        assert summary["label"] == "not_acceptable"
        assert "no allowed change is left" in summary["message"]
        [unfixable] = summary["unfixable"]
        assert unfixable["term"] == "A-B-C"
        assert unfixable["own"].startswith("S16")
        assert "less than 0.02 each" in unfixable["own"]

    def test_the_iteration_limit(self, tmp_path, inputs):  # S10
        # A-B-C stays too narrow however its k is scaled, though each scaling
        # changes its width: a change is always left.
        runs = []

        def behaviour(topology, run_dir):
            runs.append(run_dir)
            width = "A-B-C:narrow" if len(runs) % 2 else "A-B-C:narrower"
            return chain_cg(always=[width])(topology, run_dir)

        summary = parameterize(tmp_path / "p", inputs, FakeOperations(behaviour))
        assert summary["label"] == "not_acceptable"
        assert summary["iterations"] == 10
        [unfixable] = summary["unfixable"]
        # the rules' reasons, not the limit, which the message gives
        assert unfixable["term"] == "A-B-C"
        assert unfixable["own"].startswith("allowed (scale_k A01)")
        reasons = [unfixable["own"], *unfixable["alternatives"].values()]
        assert not any(r.startswith("S10") for r in reasons)

    def test_crash_with_nothing_left_after_going_back(self, tmp_path, inputs):
        # M39, M48: as on 1MNA, a lower k crashes, no dihedral runs through the
        # angle to repair, and nothing else is left once the run goes back.
        summary = parameterize(
            tmp_path / "p", inputs, FakeOperations(TestGoingBack.scaled_crash)
        )
        assert summary["label"] == "not_acceptable"
        assert summary["message"].startswith(
            "no allowed change is left to make (M39); C1 fail"
        )
        assert summary["message"].endswith(
            f"the last stable itp is iteration 2's, cg/iter_1_20261219_000001/{ITP}: "
            "use it (M48)"
        )
        assert steps(tmp_path / "p")[2] == ("D3", 3, ["scale_k A01"])
        assert [h["undone"] for h in summary["history"]] == [None, None, 2]
        assert summary["itp"] == f"cg/failed_2_20261219_000002/{ITP}"
        assert summary["itp_to_use"] == f"cg/iter_1_20261219_000001/{ITP}"
        [unfixable] = summary["unfixable"]  # from iteration 2's run
        assert unfixable["term"] == "A-B-C"
        assert unfixable["own"].startswith("S16 A-B-C: iteration 3 lowered its k")


class TestGates:
    def test_needs_mapping(self, tmp_path, inputs):  # G1
        operations = FakeOperations(sasa=120.0)
        summary = parameterize(tmp_path / "p", inputs, operations)
        assert summary["label"] == "needs_mapping"
        assert summary["itp"] is None and summary["iterations"] == 0
        assert operations.calls["survey"] == 0

    def test_force_mapping(self, tmp_path, inputs):  # M11
        summary = parameterize(
            tmp_path / "p", inputs, FakeOperations(sasa=120.0), force_mapping=True
        )
        assert summary["label"] == "accepted_with_caveats"
        assert any("beyond 10 %" in c for c in summary["caveats"])

    def test_needs_review(self, tmp_path, inputs):  # G3
        operations = FakeOperations(whole=False)
        summary = parameterize(tmp_path / "p", inputs, operations)
        assert summary["label"] == "needs_review"
        assert operations.calls["measure_aa"] == 0


class TestFailed:
    def test_technical_failure_twice(self, tmp_path, inputs):
        operations = FakeOperations(lambda topology, run_dir: {"technical": True})
        summary = parameterize(tmp_path / "p", inputs, operations)
        assert summary["label"] == "failed"
        assert "technical failure, twice" in summary["message"]
        assert operations.calls["run"] == 2

    def test_an_answer_refused_twice(self, tmp_path, inputs):
        bad = {"decisions": [{"id": "P02", "include": True, "reason": "x"}]}
        decider = ReplayDecider([("D1", bad), ("D1", bad)])
        summary = parameterize(tmp_path / "p", inputs, FakeOperations(), decider)
        assert summary["label"] == "failed"
        assert "refused twice" in summary["message"]
        # jsonschema refuses the unknown ID; without the extra, the coverage check does
        assert any(s in summary["message"] for s in ("schema", "not decided"))
        assert summary["decisions"] == 2 and summary["re_asks"] == 1

    def test_each_id_decided_once(self, tmp_path, inputs):
        class Twice(RulesDecider):
            def decide(self, question):
                answer = super().decide(question)
                decisions = answer.get("decisions", [])
                if decisions:
                    decisions[-1] = dict(decisions[0])
                return answer

        summary = parameterize(tmp_path / "p", inputs, FakeOperations(), Twice())
        assert summary["label"] == "failed"
        assert "decided more than once: P01" in summary["message"]
        assert "not decided: P15" in summary["message"]

    def test_a_refused_answer_is_asked_again(self, tmp_path, inputs):
        class Once(RulesDecider):
            name = "once"
            asked = 0

            def decide(self, question):
                self.asked += 1
                answer = super().decide(question)
                if self.asked == 1:  # the close pair's bond, which R19 refuses
                    left_out = next(d for d in answer["decisions"] if not d["include"])
                    left_out["include"] = True
                return answer

        summary = parameterize(tmp_path / "p", inputs, FakeOperations(), Once())
        assert summary["label"] == "accepted" and summary["re_asks"] == 1
        [refused] = [
            e
            for e in journal(tmp_path / "p")
            if e["event"] == "decision" and e["problems"]
        ]
        assert refused["problems"][0].startswith("R19")


class TestValidation:
    def test_without_jsonschema(self, tmp_path, inputs, monkeypatch):
        monkeypatch.setitem(__import__("sys").modules, "jsonschema", None)
        bad = {"choices": []}
        decider = ReplayDecider([("D1", bad), ("D1", bad)])
        summary = parameterize(tmp_path / "p", inputs, FakeOperations(), decider)
        assert summary["label"] == "failed"
        assert "doesn't follow the schema" in summary["message"]
        # a good answer still goes through
        summary = parameterize(tmp_path / "q", inputs, FakeOperations())
        assert summary["label"] == "accepted"

    def test_no_change_while_a_change_is_left(self, tmp_path, inputs):  # F
        class Lazy(RulesDecider):
            name = "lazy"
            lazy = True

            def decide(self, question):
                if question.point == "D3" and self.lazy:
                    self.lazy = False
                    action = {"action": "no_change", "target": "none", "reason": "-"}
                    return {"diagnosis": "-", "actions": [action]}
                return super().decide(question)

        summary = parameterize(tmp_path / "p", inputs, FakeOperations(), Lazy())
        assert summary["label"] == "accepted" and summary["re_asks"] == 1
        [refused] = [
            e
            for e in journal(tmp_path / "p")
            if e["event"] == "decision" and e["problems"]
        ]
        assert refused["problems"] == [
            "no change proposed, but these are allowed: add_proper D01"
        ]


class TestCrashes:
    @staticmethod
    def crash_with_type_1(where):
        """Crash while a type-1 angle carries the proper on A-B-C-D, in `where`."""

        def behaviour(topology, run_dir):
            found = chain_cg()(topology, run_dir)
            proper, angle = topology.find("ABCD"), topology.find("ABC")
            crash = proper is not None and angle.funct == 1 and where(run_dir)
            return found | {"crash": crash}

        return behaviour

    def test_a_crashed_iteration_is_repaired(self, tmp_path, inputs):  # R16, E
        operations = FakeOperations(self.crash_with_type_1(lambda d: True))
        summary = parameterize(tmp_path / "p", inputs, operations)
        assert summary["label"] == "accepted", summary["message"]
        assert steps(tmp_path / "p")[3] == (
            "D3",
            4,
            ["set_type10 A01", "set_type10 A02"],
        )
        assert [h["status"] for h in summary["history"]] == [
            "finished",
            "finished",
            "crashed",
            "finished",
        ]

    def test_lincs_warnings_are_repaired_too(self, tmp_path, inputs):  # R16
        def behaviour(topology, run_dir):
            found = chain_cg()(topology, run_dir)
            proper, angle = topology.find("ABCD"), topology.find("ABC")
            return found | {"lincs": proper is not None and angle.funct == 1}

        summary = parameterize(tmp_path / "p", inputs, FakeOperations(behaviour))
        assert summary["label"] == "accepted"
        assert [h["stable"] for h in summary["history"]] == [True, True, False, True]

    def test_a_crashed_rerun_is_repaired(self, tmp_path, inputs):  # F
        operations = FakeOperations(self.crash_with_type_1(lambda d: d.name == "r2"))
        summary = parameterize(tmp_path / "p", inputs, operations)
        assert summary["label"] == "accepted", summary["message"]
        assert summary["iterations"] == 4
        st = state(tmp_path / "p")
        assert st["runs"][2]["rerun_failed"]["folder"].startswith(
            "replicates/r2/failed_0"
        )
        assert [s["iteration"] for s in st["rerun_sets"]] == [3, 4]
        assert steps(tmp_path / "p")[3][2] == ["set_type10 A01", "set_type10 A02"]
        assert summary["itp"] == f"cg/iter_3_20261219_000003/{ITP}"
        assert summary["last_passing_itp"] is None  # the last one passed too
        assert (
            summary["history"][2]["rerun_failed"]
            == st["runs"][2]["rerun_failed"]["folder"]
        )

    def test_the_last_itp_that_passed(self, tmp_path, inputs):  # F, M48
        # The rerun of iteration 3 crashes, and so does the repaired itp: the
        # run goes back past iteration 3, whose itp passed in its own run.
        def where(run_dir, funct):
            return (run_dir.name == "r2" and funct == 1) or (
                run_dir.name == "cg" and funct == 10
            )

        def behaviour(topology, run_dir):
            found = chain_cg()(topology, run_dir)
            proper, angle = topology.find("ABCD"), topology.find("ABC")
            return found | {"crash": proper is not None and where(run_dir, angle.funct)}

        summary = parameterize(tmp_path / "p", inputs, FakeOperations(behaviour))
        assert summary["label"] == "not_acceptable"
        assert summary["itp"] == f"cg/failed_3_20261219_000003/{ITP}"
        assert summary["last_passing_itp"] == f"cg/iter_2_20261219_000002/{ITP}"
        assert summary["itp_to_use"] == f"cg/iter_1_20261219_000001/{ITP}"
        assert [h["undone"] for h in summary["history"]] == [None, None, 2, 2]


class TestGoingBack:  # M48
    @staticmethod
    def angle_crash(topology, run_dir):
        """Crash while the topology has the angle A-B-C; no dihedral needed."""
        found = chain_cg()(topology, run_dir)
        return found | {"crash": topology.find("ABC") is not None}

    @staticmethod
    def scaled_crash(topology, run_dir):
        """A-B-C too narrow, and a crash once its k was scaled; no proper needed."""
        needs = {"A-B-C": "angle", "B-C-D": "angle"}
        found = chain_cg(needs=needs, always=["A-B-C:narrow"])(topology, run_dir)
        angle = topology.find("ABC")
        scaled = angle is not None and any(c.rule == "R36" for c in angle.changes)
        return found | {"crash": scaled}

    def test_a_crash_without_a_repair(self, tmp_path, inputs):
        # Iteration 2's two angles crash together, and no dihedral runs through
        # them: back to iteration 1. They come back one at a time: A-B-C alone
        # crashes, back to iteration 1 again; B-C-D alone runs stable.
        summary = parameterize(tmp_path / "p", inputs, FakeOperations(self.angle_crash))
        statuses = [(h["status"], h["undone"]) for h in summary["history"]]
        assert statuses == [
            ("finished", None),
            ("crashed", 1),
            ("crashed", 1),
            ("finished", None),
        ]
        backs = [e for e in journal(tmp_path / "p") if e["event"] == "went_back"]
        assert [(e["iteration"], e["to"], e["undone"]) for e in backs] == [
            (2, 1, [2]),
            (3, 1, [3]),
        ]
        assert backs[0]["itp"] == f"cg/iter_0_20261219_000000/{ITP}"
        found = steps(tmp_path / "p")
        assert found[1] == ("D2", 2, ["add_angle A01", "add_angle A02"])
        assert found[2] == ("D3", 3, ["add_angle A01"])
        assert found[3] == ("D3", 4, ["add_angle A02"])
        with Parameterization.open(tmp_path / "p") as p:
            fourth = p.topology(4)
        assert fourth.find("ABC") is None and fourth.find("BCD") is not None
        # The last run was stable: the message names no other itp.
        assert summary["itp_to_use"] == summary["itp"]
        assert "M48" not in summary["message"]

    def test_a_crash_in_the_first_run(self, tmp_path, inputs):
        def behaviour(topology, run_dir):
            return chain_cg()(topology, run_dir) | {"crash": True}

        summary = parameterize(tmp_path / "p", inputs, FakeOperations(behaviour))
        assert summary["label"] == "not_acceptable" and summary["iterations"] == 1
        assert summary["message"].endswith(
            "no run was stable, so there is no itp to use"
        )
        assert summary["itp_to_use"] is None
        assert summary["history"][0]["undone"] is None

    def test_a_repair_that_is_unstable_too(self, tmp_path, inputs):  # R16
        def behaviour(topology, run_dir):
            found = chain_cg()(topology, run_dir)
            return found | {"crash": topology.find("ABCD") is not None}

        summary = parameterize(tmp_path / "p", inputs, FakeOperations(behaviour))
        found = steps(tmp_path / "p")
        assert found[2] == ("D3", 3, ["add_proper D01"])
        assert found[3] == ("D3", 4, ["set_type10 A01", "set_type10 A02"])
        assert [h["undone"] for h in summary["history"]] == [None, None, 2, 2]
        assert summary["label"] == "not_acceptable"
        assert summary["itp_to_use"] == f"cg/iter_1_20261219_000001/{ITP}"
        assert "the last stable itp is iteration 2's" in summary["message"]

    def test_the_iteration_limit_on_a_crash(self, tmp_path, inputs):  # S10
        # A-B-C's k is scaled in every iteration, and the 10th run crashes: no
        # iteration is left to go back in, but the message names the 9th itp.
        runs = []

        def behaviour(topology, run_dir):
            runs.append(run_dir)
            width = "A-B-C:narrow" if len(runs) % 2 else "A-B-C:narrower"
            found = chain_cg(always=[width])(topology, run_dir)
            return found | {"crash": len(runs) == 10}

        summary = parameterize(tmp_path / "p", inputs, FakeOperations(behaviour))
        assert summary["label"] == "not_acceptable" and summary["iterations"] == 10
        assert "M39" not in summary["message"]
        assert summary["message"].startswith(
            "the limit of 10 iterations is reached (S10); "
        )
        assert summary["message"].endswith(
            f"the last stable itp is iteration 9's, cg/iter_8_20261219_000008/{ITP}: "
            "use it (M48)"
        )
        assert summary["itp_to_use"] == f"cg/iter_8_20261219_000008/{ITP}"
        assert not any(e["event"] == "went_back" for e in journal(tmp_path / "p"))

    def test_an_earlier_itp_clearly_better(self, tmp_path, inputs):  # U
        # As above without the crash, and every overlap 0.70 but the 6th run's
        # 0.80: with the same term failing, the 6th itp is the one to use.
        runs = []

        def behaviour(topology, run_dir):
            runs.append(run_dir)
            width = "A-B-C:narrow" if len(runs) % 2 else "A-B-C:narrower"
            found = chain_cg(always=[width])(topology, run_dir)
            return found | {"overlap": 0.80 if len(runs) == 6 else 0.70}

        summary = parameterize(tmp_path / "p", inputs, FakeOperations(behaviour))
        assert summary["label"] == "not_acceptable" and summary["iterations"] == 10
        assert summary["itp"] == f"cg/iter_9_20261219_000009/{ITP}"
        assert summary["itp_to_use"] == f"cg/iter_5_20261219_000005/{ITP}"
        assert summary["message"].endswith("; use it (U)")
        assert (
            f"iteration 6's itp, cg/iter_5_20261219_000005/{ITP}, is clearly better "
            "than the last stable one (iteration 10): 1 failing term against 1, mean "
            "overlap 0.800 against 0.700"
        ) in summary["message"]


class TestNextStageEarly:  # M44
    def test_empty_iteration2_set(self, tmp_path, inputs):
        # The angles are right without terms: nothing for iteration 2, so the
        # dihedral's angles come at once (iteration 3's rules).
        operations = FakeOperations(chain_cg(needs={"A-B-C-D": "proper"}, always=()))
        parameterize(tmp_path / "p", inputs, operations)
        assert steps(tmp_path / "p")[1] == ("D3", 3, ["add_angle A01", "add_angle A02"])

    def test_borderline_torsion_at_iteration3(self, tmp_path, inputs):  # R24
        operations = FakeOperations(chain_cg(needs={"C-D-E-F": "proper"}))
        summary = parameterize(tmp_path / "p", inputs, operations)
        assert summary["label"] == "accepted", summary["message"]
        found = steps(tmp_path / "p")
        assert found[1] == ("D3", 3, ["add_angle A03", "add_angle A04"])
        assert found[2] == ("D3", 4, ["add_proper D03"])


class Objecting(RulesDecider):
    """The rules, with an objection at D2 that D3 first keeps open, then dismisses."""

    name = "objecting"

    def __init__(self, acted_first=False):
        self.questions, self.acted_first = [], acted_first

    def decide(self, question):
        self.questions.append(question)
        answer = super().decide(question)
        if question.point == "D2":
            answer["objections"] = [
                {"id": "A02", "code": "other", "reason": "may not be needed"}
            ]
        if question.point == "D3" and question.objections:
            first = sum(q.point == "D3" for q in self.questions) == 1
            resolution = "dismissed"
            if self.acted_first and first:
                resolution = "acted"  # without an action on A02: refused
            for r in answer["objection_resolutions"]:
                r["resolution"], r["reason"] = resolution, "the run settles it"
        return answer


class TestObjections:  # M13
    def test_raised_shown_with_evidence_and_dismissed(self, tmp_path, inputs):
        decider = Objecting()
        summary = parameterize(tmp_path / "p", inputs, FakeOperations(), decider)
        assert summary["label"] == "accepted"
        [d3] = [q for q in decider.questions if q.point == "D3"]
        [shown] = d3.objections
        assert shown["id"] == "A02" and shown["raised_at"] == 2
        assert shown["evidence"]["standing"] == "reproduced"
        assert shown["evidence"]["term"]["kind"] == "angle"
        [objection] = summary["objections"]
        assert objection["status"] == "dismissed" and objection["resolved_at"] == 3

    def test_acted_needs_an_action_on_the_term(self, tmp_path, inputs):
        summary = parameterize(
            tmp_path / "p", inputs, FakeOperations(), Objecting(acted_first=True)
        )
        assert summary["re_asks"] == 1
        refused = [
            e
            for e in journal(tmp_path / "p")
            if e["event"] == "decision" and e["problems"]
        ]
        assert "marked acted, but no action targets it" in refused[0]["problems"][0]

    def test_the_rules_keep_them_open(self, tmp_path, inputs):
        class Raising(RulesDecider):
            def decide(self, question):
                answer = super().decide(question)
                if question.point == "D2":
                    answer["objections"] = [
                        {"id": "A02", "code": "redundant", "reason": "?"}
                    ]
                return answer

        summary = parameterize(tmp_path / "p", inputs, FakeOperations(), Raising())
        [objection] = summary["objections"]
        assert objection["status"] == "open"
        assert objection["resolutions"][0]["resolution"] == "keep_open"


SCENARIOS = {
    "accepted": lambda: chain_cg(),
    "stuck": lambda: chain_cg(always=["A-B-C-D"]),
    "rerun_crash": lambda: TestCrashes.crash_with_type_1(lambda d: d.name == "r2"),
    "went_back": lambda: TestGoingBack.angle_crash,
}


class TestResume:
    @pytest.mark.parametrize(
        "scenario, stop",
        [
            ("accepted", ("mapping_sasa", 1)),
            ("accepted", ("first_topology", 1)),
            ("accepted", ("water_box", 1)),
            ("accepted", ("run", 1)),  # the run is found by its itp hash
            ("accepted", ("analyse", 2)),
            ("accepted", ("run", 4)),  # a rerun
            ("stuck", ("compare_missing", 4)),  # while measuring the alternatives
            ("stuck", ("analyse", 3)),
            ("rerun_crash", ("run", 6)),  # the first run after the repair
            ("went_back", ("run", 3)),  # the first run after going back
            ("went_back", ("run", 4)),  # the first run after going back again
        ],
    )
    def test_same_outcome_as_without_interruption(
        self, tmp_path, inputs, scenario, stop
    ):
        whole = parameterize(
            tmp_path / "whole", inputs, FakeOperations(SCENARIOS[scenario]())
        )
        with pytest.raises(Interrupted):
            parameterize(
                tmp_path / "cut",
                inputs,
                FakeOperations(SCENARIOS[scenario](), stop=stop),
            )
        again = resume(tmp_path / "cut", FakeOperations(SCENARIOS[scenario]()))
        assert {k: again[k] for k in SAME} == {k: whole[k] for k in SAME}
        assert steps(tmp_path / "cut") == steps(tmp_path / "whole")
        events = [e["event"] for e in journal(tmp_path / "cut")]
        assert "error" in events and "resumed" in events

    def test_right_after_going_back(self, tmp_path, inputs):  # M48
        class Interrupting(RulesDecider):
            """Killed at the D4 after run 2, once the run has gone back."""

            d4 = 0

            def decide(self, question):
                self.d4 += question.point == "D4"
                if self.d4 == 2:
                    raise Interrupted("D4")
                return super().decide(question)

        behaviour = TestGoingBack.angle_crash
        whole = parameterize(tmp_path / "whole", inputs, FakeOperations(behaviour))
        with pytest.raises(Interrupted):
            parameterize(
                tmp_path / "cut", inputs, FakeOperations(behaviour), Interrupting()
            )
        assert state(tmp_path / "cut")["runs"][1]["undone"] == 1
        again = resume(tmp_path / "cut", FakeOperations(behaviour))
        assert {k: again[k] for k in SAME} == {k: whole[k] for k in SAME}
        assert steps(tmp_path / "cut") == steps(tmp_path / "whole")
        backs = [e for e in journal(tmp_path / "cut") if e["event"] == "went_back"]
        assert [e["iteration"] for e in backs] == [2, 3]  # not again on the resume

    def test_a_run_started_but_not_recorded(self, tmp_path, inputs):
        with pytest.raises(Interrupted):
            parameterize(tmp_path / "p", inputs, FakeOperations(stop=("run", 1)))
        operations = FakeOperations()
        resume(tmp_path / "p", operations)
        recovered = [
            e for e in journal(tmp_path / "p") if e["event"] == "run_recovered"
        ]
        assert len(recovered) == 1 and recovered[0]["status"] == "finished"
        assert operations.calls["run"] == 2 + 3  # iterations 2 and 3, the reruns

    def test_added_targets_come_back_with_their_ids(self, tmp_path, inputs):
        stuck = chain_cg(always=["A-B-C-D"])
        parameterize(tmp_path / "p", inputs, FakeOperations(stuck))
        added = state(tmp_path / "p")["added_targets"]
        with Parameterization.open(tmp_path / "p") as p:
            orchestrator = Orchestrator(p, None, FakeOperations(stuck))
            orchestrator._setup()
            ids = [c.id for c in orchestrator.candidates]
        assert ids[-len(added) :] == [t["id"] for t in added] == ["A06", "D04"]
        tagged = [c.id for c in orchestrator.candidates if "alternative" in c.tags]
        assert tagged == ["A06", "D04"]  # measured for S11 (M47)
        # not the IDs state.json has: refused
        st = state(tmp_path / "p")
        st["added_targets"][0]["id"] = "A07"
        (tmp_path / "p" / "state.json").write_text(json.dumps(st))
        with Parameterization.open(tmp_path / "p") as p:
            orchestrator = Orchestrator(p, None, FakeOperations(stuck))
            with pytest.raises(ParameterizationError, match="came back as"):
                orchestrator._setup()


def test_batches():
    assert _batches(
        [["A", "B", "C"], ["A", "B", "C", "D"], ["A", "B"], ["B", "C", "D"]]
    ) == [
        [["A", "B", "C"], ["A", "B", "C", "D"]],
        [["A", "B"], ["B", "C", "D"]],
    ]
