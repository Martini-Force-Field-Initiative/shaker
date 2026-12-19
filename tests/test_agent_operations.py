"""Tests for shaker/agent/operations.py: what needs no decision, with GROMACS and the analyses faked."""

import hashlib
import json
import shutil
import subprocess
import threading
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from agent_test_data import BINS, CHAIN, Molecule, gauss, measured

import shaker.system_builders as sb
from shaker import compare_bonded
from shaker.agent import (
    Candidates,
    Parameterization,
    ParameterizationError,
    Topology,
    operations,
)
from shaker.agent import parameterization as parameterization_module

MAPPING = {
    "MOL": {
        "A": {"type": "TC1", "charge": 0, "atoms": ["C1"]},
        "B": {"type": "TC1", "charge": 0, "atoms": ["C2"]},
    }
}
DATA = Path(__file__).parent / "data"


@pytest.fixture(autouse=True)
def quick_probes(monkeypatch):
    monkeypatch.setattr(parameterization_module, "hardware", lambda: {"cpus": 4})
    monkeypatch.setattr(
        parameterization_module, "versions", lambda gmx_loc="": {"x": "1"}
    )


def make(tmp_path, profile="production", cores=None, mdrun=None):
    structure, trajectory = tmp_path / "aa.gro", tmp_path / "aa.xtc"
    structure.write_text("structure")
    trajectory.write_bytes(b"trajectory")
    return Parameterization.create(
        tmp_path / "p",
        structure,
        trajectory,
        "MOL",
        MAPPING,
        profile=profile,
        cores=cores,
        mdrun=mdrun,
        gmx_loc="/opt/gmx/bin",
    )


def events(parameterization, name):
    return [e for e in parameterization.journal() if e["event"] == name]


@pytest.fixture
def topology():
    return Topology.from_mapping(MAPPING, "MOL")


def info(profile, cores=None, mdrun=None):
    return {"profile": profile, "cores": cores, "mdrun": mdrun}


class TestMdrunOptions:  # I
    def test_production_doesnt_pin(self):
        options = operations.mdrun_options(info("production"))
        assert set(options.values()) == {"-ntmpi 1 -nt 4 -nb cpu"}

    def test_development_pins_each_run_to_its_own_cpus(self):
        cores = {"first": 8, "count": 12}
        offsets = [
            operations.mdrun_options(info("dev", cores), slot)["prodOPT"].split()[-1]
            for slot in range(3)
        ]
        # CPUs 8, 12, 16 are GROMACS's 16, 24, 32 (two hardware threads a core).
        assert offsets == ["16", "24", "32"]
        with pytest.raises(ParameterizationError, match="too few for 4 runs"):
            operations.mdrun_options(info("dev", cores), 3)

    def test_smoke_cuts_the_production_to_10_ns(self):
        options = operations.mdrun_options(info("smoke", {"first": 0, "count": 4}))
        assert options["minOPT"] == options["relOPT"]
        assert options["prodOPT"] == options["minOPT"] + " -nsteps 500000"

    def test_the_callers_options_replace_the_profiles(self):
        options = operations.mdrun_options(
            info("smoke", {"first": 0, "count": 4}, "-nt 2")
        )
        assert options == {
            "minOPT": "-nt 2",
            "relOPT": "-nt 2",
            "prodOPT": "-nt 2 -nsteps 500000",
        }


def fake_runsim(sha=None, fail=None, folder="iter", calls=None):
    """runSim that keeps a folder like the real one, then returns or raises."""

    def runsim(*, run_dir, **kwargs):
        if calls is not None:
            calls.append({"run_dir": run_dir, **kwargs})
        itp = sha or hashlib.sha256((run_dir / operations.ITP).read_bytes()).hexdigest()
        run = {"ok": True, "stages": {}, "itp_sha256": {operations.ITP: itp}}
        index = len(list(run_dir.glob("iter_*")) + list(run_dir.glob("failed_*")))
        kept = run_dir / f"{folder}_{index}_20260101_000000"
        if folder:
            kept.mkdir()
            if folder == "failed":
                run |= {"ok": False, "failed": {"stage": "prod", "reason": "crash"}}
            (kept / "run.json").write_text(json.dumps(run))
        if fail is not None:
            raise fail
        return {**run, "run_dir": run_dir, "iter_dir": kept}

    return runsim


class TestRun:
    def test_finished(self, tmp_path, monkeypatch, topology):
        calls = []
        monkeypatch.setattr(operations, "runSim", fake_runsim(calls=calls))
        parameterization = make(tmp_path, "smoke", cores=(0, 4))
        run_dir = parameterization.path / "cg"

        record = operations.run(parameterization, topology)

        written = hashlib.sha256((run_dir / operations.ITP).read_bytes()).hexdigest()
        assert record.status == "finished" and record.error is None
        assert record.folder == run_dir / "iter_0_20260101_000000"
        assert record.itp_sha256 == written
        assert record.result == {
            "ok": True,
            "stages": {},
            "itp_sha256": {operations.ITP: written},
        }
        (call,) = calls
        assert call["run_dir"] == run_dir and call["mapping"] == MAPPING
        assert call["gmx_loc"] == "/opt/gmx/bin" and call["verbose"] is False
        assert call["prodOPT"].endswith("-pinoffset 0 -nsteps 500000")
        (started,) = events(parameterization, "run_started")
        assert started["itp_sha256"] == written
        assert started["prodOPT"] == call["prodOPT"]
        (finished,) = events(parameterization, "run_finished")
        assert finished["status"] == "finished" and finished["ok"] is True
        assert finished["folder"] == str(record.folder)

    def test_crashed(self, tmp_path, monkeypatch, topology):  # E
        crash = subprocess.CalledProcessError(1, ["gmx", "mdrun"])
        monkeypatch.setattr(
            operations, "runSim", fake_runsim(fail=crash, folder="failed")
        )
        parameterization = make(tmp_path)

        record = operations.run(parameterization, topology)

        assert record.status == "crashed"
        assert record.folder.name == "failed_0_20260101_000000"
        assert record.result["failed"] == {"stage": "prod", "reason": "crash"}
        assert "exit status 1" in record.error
        (finished,) = events(parameterization, "run_finished")
        assert finished["status"] == "crashed" and finished["failed"]["stage"] == "prod"

    @pytest.mark.parametrize(
        ("runsim", "error"),
        [
            (
                fake_runsim(fail=FileNotFoundError("no memion_2.gro"), folder=""),
                "no mem",
            ),
            (fake_runsim(sha="other"), "isn't the one written"),
        ],
        ids=["no folder", "another itp"],
    )
    def test_technical(self, tmp_path, monkeypatch, topology, runsim, error):  # E
        monkeypatch.setattr(operations, "runSim", runsim)
        parameterization = make(tmp_path)

        record = operations.run(parameterization, topology)

        assert record.status == "technical" and error in record.error
        assert events(parameterization, "run_finished")[0]["status"] == "technical"

    def test_an_earlier_crash_isnt_this_runs(self, tmp_path, monkeypatch, topology):
        parameterization = make(tmp_path)
        earlier = parameterization.path / "cg" / "failed_0_20250101_000000"
        earlier.mkdir()
        (earlier / "run.json").write_text(json.dumps({"failed": {"stage": "min"}}))
        monkeypatch.setattr(
            operations, "runSim", fake_runsim(fail=RuntimeError("trjconv"), folder="")
        )

        assert operations.run(parameterization, topology).status == "technical"

    def test_ctrl_c_goes_through(self, tmp_path, monkeypatch, topology):
        monkeypatch.setattr(
            operations, "runSim", fake_runsim(fail=KeyboardInterrupt(), folder="")
        )
        parameterization = make(tmp_path)

        with pytest.raises(KeyboardInterrupt):
            operations.run(parameterization, topology)

    def test_with_runsim_itself(self, tmp_path, monkeypatch, topology):  # E
        """The real runSim, GROMACS faked: a crash, then a finished run."""
        parameterization = make(tmp_path)
        run_dir = parameterization.path / "cg"
        for name in ("memion_2.gro", "topol.top"):
            (run_dir / name).write_text(name)
        crash = [True]

        def mdrun(cmd, *, cwd, **kwargs):
            prefix = cmd[cmd.index("-deffnm") + 1]
            log = DATA / ("min_finished.log" if prefix == "m" else "prod_finished.log")
            shutil.copy(log, cwd / f"{prefix}.log")
            if prefix == "p" and crash.pop():
                raise sb._GmxError(1, cmd, output="Fatal error")

        monkeypatch.setattr(sb, "_run", lambda *a, **k: None)
        monkeypatch.setattr(sb, "_run_mdrun", mdrun)
        monkeypatch.setattr(
            sb,
            "_traj_cleanup",
            lambda *a, run_dir, **k: [
                (run_dir / f"pbc.{x}").write_text(x) for x in ("pdb", "xtc")
            ],
        )

        crashed = operations.run(parameterization, topology)
        crash.append(False)
        finished = operations.run(parameterization, topology)

        assert crashed.status == "crashed" and crashed.folder.name.startswith(
            "failed_0"
        )
        assert crashed.result["failed"]["reason"] == "gmx exit status 1"
        assert finished.status == "finished" and finished.folder.name.startswith(
            "iter_1"
        )
        assert crashed.itp_sha256 == finished.itp_sha256


class TestReruns:  # M10, I
    def test_dev_runs_three_at_once_each_on_its_own_cpus(
        self, tmp_path, monkeypatch, topology
    ):
        boxes, calls = [], []
        together = threading.Barrier(3, timeout=10)  # breaks unless all 3 are running

        def runsim(**kwargs):
            together.wait()
            return fake_runsim(calls=calls)(**kwargs)

        monkeypatch.setattr(operations, "runSim", runsim)
        monkeypatch.setattr(
            operations,
            "water_box",
            lambda p, t, m, run_dir: (boxes.append(run_dir), run_dir.mkdir()),
        )
        parameterization = make(tmp_path, "dev", cores=(0, 12))

        records = operations.reruns(parameterization, topology, mapped=None)

        replicates = parameterization.path / "replicates"
        assert boxes == [replicates / f"r{i}" for i in (1, 2, 3)]
        assert [r.status for r in records] == ["finished"] * 3
        assert [r.run_dir for r in records] == boxes
        offsets = {c["run_dir"].name: c["prodOPT"].split()[-1] for c in calls}
        assert offsets == {"r1": "0", "r2": "8", "r3": "16"}
        assert len(events(parameterization, "run_finished")) == 3

    def test_too_few_cores_found_before_anything_runs(
        self, tmp_path, monkeypatch, topology
    ):
        boxes = []
        monkeypatch.setattr(operations, "water_box", lambda *a: boxes.append(a))
        parameterization = make(tmp_path, "dev", cores=(0, 8))

        with pytest.raises(ParameterizationError, match="too few for 3 runs"):
            operations.reruns(parameterization, topology, mapped=None)
        assert boxes == []

    @pytest.mark.parametrize(("profile", "n"), [("production", 1), ("smoke", 0)])
    def test_other_profiles(self, tmp_path, monkeypatch, topology, profile, n):
        monkeypatch.setattr(operations, "runSim", fake_runsim())
        monkeypatch.setattr(
            operations, "water_box", lambda p, t, m, run_dir: run_dir.mkdir()
        )
        cores = None if profile == "production" else (0, 4)
        parameterization = make(tmp_path, profile, cores=cores)

        assert len(operations.reruns(parameterization, topology, mapped=None)) == n


def fake_analyses(monkeypatch, cg, aa_sasa=5.0, cg_sasa=4.8):
    """CG measurement, overlap and SASA faked; record_iteration is the real one."""
    overlap = {
        "bead_names": ["A", "B"],
        "pairs": [("A", "B")],
        "overlaps": np.array([0.7]),
        "matrix": np.array([[1, 0.7], [0.7, 1]]),
    }
    measured = []
    monkeypatch.setattr(operations, "md", SimpleNamespace(Universe=lambda *a: a))
    monkeypatch.setattr(
        operations,
        "measure_bonded_terms",
        lambda u, resname, **targets: measured.append(targets) or cg,
    )
    monkeypatch.setattr(
        operations, "assess_overlap_matrix", lambda *a, **k: (overlap, "fig", "axes")
    )
    monkeypatch.setattr(operations, "run_SASA", lambda *a, **k: None)

    def summary(root, verbose):
        if Path(root).parent.name == "aa":
            return [{"name": "AA", "mean": aa_sasa}, {"name": "CG_Mapped", "mean": 5.1}]
        return [{"name": operations.CG_SASA, "mean": cg_sasa}]

    monkeypatch.setattr(operations, "sasa_summary", summary)
    return measured


class TestAnalyse:  # S2, S5, S6
    def test_every_candidate_compared_and_recorded(self, tmp_path, monkeypatch):
        molecule = Molecule("1MNA")
        cg = {
            category: {**values, "hist": np.asarray(values["hist"])}
            for category, values in molecule.candidates.measured.items()
        }
        measured = fake_analyses(monkeypatch, cg)
        parameterization = make(tmp_path)
        folder = parameterization.path / "cg" / "iter_0_20260101_000000"
        folder.mkdir()
        record = operations.RunRecord("finished", folder.parent, "sha", folder)
        mapped = operations.Mapped(Path("cg_mapped.gro"), Path("cg_mapped.xtc"))

        entry = operations.analyse(
            parameterization, mapped, molecule.candidates, record, "first"
        )

        assert measured == [molecule.candidates.targets]
        assert entry["iteration"] == 0 and entry["note"] == "first"
        assert entry["sasa_pct"] == pytest.approx(96.0)
        assert entry["overlap_mean_oc"] == pytest.approx(0.7)
        # The CG run is the AA itself here: every candidate reproduced.
        assert len(entry["terms"]) == len(molecule.candidates)
        assert {t["status"] for t in entry["terms"]} == {"✓"}
        (analysed,) = events(parameterization, "analysed")
        assert analysed["sasa_pct"] == pytest.approx(96.0)
        assert analysed["bonded"]["✓"] == len(molecule.candidates)

    def test_a_category_without_candidates(self, tmp_path, monkeypatch):
        bins = np.arange(0.1, 50, 0.2)
        hist = np.exp(-0.5 * ((bins - 4.7) / 0.2) ** 2)
        hist /= hist.sum() * 0.2
        pairs = {"targets": [["A", "B"]], "bins": bins, "hist": [hist]}
        candidates = SimpleNamespace(
            measured={"distances": pairs},
            targets={"dist_tgts": [["A", "B"]], "ang_tgts": [], "dihed_tgts": []},
        )
        empty = {"targets": [], "bins": np.arange(1.0, 180, 2.0), "hist": []}
        cg = {"distances": pairs, "angles": empty, "dihedrals": empty}
        fake_analyses(monkeypatch, cg)
        parameterization = make(tmp_path)
        folder = parameterization.path / "cg" / "iter_3_20260101_000000"
        folder.mkdir()
        record = operations.RunRecord("finished", folder.parent, "sha", folder)

        mapped = operations.Mapped(Path("cg_mapped.gro"), Path("cg_mapped.xtc"))

        entry = operations.analyse(parameterization, mapped, candidates, record)

        assert [t["term"] for t in entry["terms"]] == ["A-B"]
        assert entry["iteration"] == 3


class TestAASide:
    """The AA operations call Shaker with the parameterization's inputs and folders."""

    def test_inputs_folders_and_journal(self, tmp_path, monkeypatch, topology):
        calls = {}

        def remember(name, value=None):
            def call(*args, **kwargs):
                calls[name] = (args, kwargs)
                return value

            return call

        found = {
            "neighbours": {"A": ["B"], "B": ["A"]},
            "links": [{"beads": ("A", "B")}],
            "rings": [],
            "dummies": {},
            "angles": [],
            "skip_angles": [],
            "dihedrals": [],
        }
        units = [{"beads": ["A", "B"], "status": "flexible"}]
        sasa = [
            {"name": "AA", "mean": 5.0, "pct": None},
            {"name": "CG_Mapped", "mean": 4.9, "pct": 98.0},
        ]
        monkeypatch.setattr(operations, "map_aa2cg", remember("map"))
        monkeypatch.setattr(operations, "run_SASA", remember("sasa"))
        monkeypatch.setattr(operations, "sasa_summary", remember("summary", sasa))
        monkeypatch.setattr(operations, "bead_neighbours", remember("survey", found))
        monkeypatch.setattr(operations, "rigid_units", remember("units", units))
        monkeypatch.setattr(operations, "measure_bonded_terms", remember("measure", {}))
        monkeypatch.setattr(operations, "Candidates", lambda survey, aa: [1, 2])
        monkeypatch.setattr(operations, "start_topology", remember("start", topology))
        parameterization = make(tmp_path)
        aa = parameterization.path / "aa"
        structure = parameterization.info["inputs"]["structure"]["path"]

        mapped = operations.map_aa(parameterization)
        mapped.universe = lambda: "u"
        records = operations.mapping_sasa(parameterization, mapped)
        survey, found_units = operations.survey(parameterization, mapped)
        candidates = operations.measure_aa(parameterization, mapped, survey)
        start = operations.first_topology(
            parameterization, mapped, candidates, found_units
        )

        assert calls["map"][0][0] == structure and calls["map"][1]["outdir"] == aa
        assert mapped == operations.Mapped(aa / "cg_mapped.gro", aa / "cg_mapped.xtc")
        assert calls["sasa"][1]["dir_out"] == aa  # the last: CG_Mapped
        assert calls["sasa"][1]["gmx_loc"] == "/opt/gmx/bin"
        assert records["CG_Mapped"]["pct"] == 98.0
        assert calls["survey"][0][:3] == (structure, MAPPING, "MOL")
        assert calls["units"][0][:2] == ("u", "MOL")
        assert (survey, found_units, candidates) == (found, units, [1, 2])
        assert calls["start"][0][3:5] == (mapped.gro, mapped.xtc)
        assert calls["start"][0][5] == aa and start is topology
        assert [e["event"] for e in parameterization.journal()[1:]] == [
            "mapped",
            "mapping_sasa",
            "surveyed",
            "aa_measured",
            "constructions",
        ]


class TestAddedTargets:  # S11, M43, Resume
    """Candidates added after the survey: measured in AA, then in the runs."""

    @staticmethod
    def chain():
        aa = {
            "distances": {"A-B": [(3.5, 0.3, 1)], "B-C": [(3.6, 0.3, 1)]},
            "angles": {"A-B-C": [(100, 8, 1)]},
        }
        return Candidates(CHAIN, measured(**aa))

    @staticmethod
    def measuring(monkeypatch, peaks, calls):
        """`measure_bonded_terms` of made-up peaks, every category as the real one."""

        def measure(u, resname, dist_tgts, ang_tgts, dihed_tgts):
            calls.append((u, [dist_tgts, ang_tgts, dihed_tgts]))
            found = {}
            for category, targets in zip(
                BINS, (dist_tgts, ang_tgts, dihed_tgts), strict=True
            ):
                found[category] = {
                    "targets": targets,
                    "bins": BINS[category],
                    "hist": [gauss(category, *peaks["-".join(t)]) for t in targets],
                }
            return found

        monkeypatch.setattr(operations, "measure_bonded_terms", measure)

    def test_measured_in_aa_and_added(self, tmp_path, monkeypatch):
        candidates, calls = self.chain(), []
        peaks = {"B-C-D": [(110, 8, 1)], "A-B-C-D": [(60, 20, 1)]}
        self.measuring(monkeypatch, peaks, calls)
        parameterization = make(tmp_path)
        mapped = operations.Mapped(Path("cg_mapped.gro"), Path("cg_mapped.xtc"))
        mapped.universe = lambda: "u"

        new = operations.measure_targets(
            parameterization,
            mapped,
            candidates,
            [("A", "B", "C", "D"), ("B", "C", "D")],
        )

        assert calls == [("u", [[], [["B", "C", "D"]], [["A", "B", "C", "D"]]])]
        assert [(c.id, c.name) for c in new] == [("A02", "B-C-D"), ("D01", "A-B-C-D")]
        (event,) = events(parameterization, "targets_measured")
        assert event["added"] == {"A02": "B-C-D", "D01": "A-B-C-D"}

    def test_a_run_compared_on_what_it_lacks(self, tmp_path, monkeypatch):
        candidates, calls = self.chain(), []
        peaks = {"B-C-D": [(110, 8, 1)]}
        candidates.add(measured(angles=peaks))
        self.measuring(monkeypatch, peaks, calls)  # the run reproduces it
        monkeypatch.setattr(operations, "md", SimpleNamespace(Universe=lambda *a: a))
        parameterization = make(tmp_path)
        folder = parameterization.path / "cg" / "iter_0_20260101_000000"
        old = measured(
            distances={"A-B": [(3.5, 0.3, 1)], "B-C": [(3.6, 0.3, 1)]},
            angles={"A-B-C": [(100, 8, 1)]},
        )
        comparison = compare_bonded(old, old, categories=("distances", "angles"))

        records = operations.compare_missing(
            parameterization, candidates, folder, comparison
        )

        assert calls[0][0] == (str(folder / "pbc.pdb"), str(folder / "pbc.xtc"))
        assert calls[0][1] == [[], [["B", "C", "D"]], []]
        assert [(r["term"], r["status"]) for r in records] == [("B-C-D", "✓")]
        # nothing missing: nothing measured
        again = operations.compare_missing(
            parameterization, candidates, folder, [*comparison, *records]
        )
        assert again == [] and len(calls) == 1

    def test_g3_on_the_inputs(self, tmp_path, monkeypatch):
        seen = []
        monkeypatch.setattr(
            operations, "check_inputs", lambda *args: seen.append(args) or "G3"
        )
        parameterization = make(tmp_path)
        mapped = operations.mapped(parameterization)
        mapped.universe = lambda: "u"
        assert operations.inputs_whole(parameterization, mapped, {"links": []}) == "G3"
        structure = parameterization.info["inputs"]["structure"]["path"]
        assert seen == [(structure, MAPPING, "MOL", "u", {"links": []})]
        assert mapped.gro == parameterization.path / "aa" / "cg_mapped.gro"
