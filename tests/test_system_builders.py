"""Tests for shaker/system_builders.py — runs, checkpoints and history."""

import hashlib
import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pytest

import shaker.system_builders as sb
from shaker.system_builders import (
    _checkpoint,
    _run_mdrun,
    _stage_report,
    _stage_result,
    _StageLine,
    iteration_history,
    list_iterations,
    record_iteration,
)

DATA = Path(__file__).parent / "data"
FINISHED_LOG = DATA / "prod_finished.log"


def _make_cleaned_traj(dir_path, pdb_text="ATOM\n", xtc_text="xtc"):
    (dir_path / "pbc.pdb").write_text(pdb_text)
    (dir_path / "pbc.xtc").write_text(xtc_text)


class TestListIterations:
    def test_missing_dir_returns_empty(self, tmp_path):
        assert list_iterations(tmp_path / "does_not_exist") == []

    def test_no_iterations_returns_empty(self, tmp_path):
        (tmp_path / "some_other_dir").mkdir()
        assert list_iterations(tmp_path) == []

    def test_finds_and_sorts_by_index(self, tmp_path):
        for name in (
            "iter_2_20260101_000200",
            "iter_0_20260101_000000",
            "iter_1_20260101_000100",
        ):
            (tmp_path / name).mkdir()

        result = list_iterations(tmp_path)
        assert [p.name for p in result] == [
            "iter_0_20260101_000000",
            "iter_1_20260101_000100",
            "iter_2_20260101_000200",
        ]

    def test_ignores_non_matching_names(self, tmp_path):
        (tmp_path / "iter_0_20260101_000000").mkdir()
        (tmp_path / "iterations").mkdir()
        (tmp_path / "iter_abc_20260101_000000").mkdir()
        (tmp_path / "iter_1_20260101_000000").write_text("not a dir")

        result = list_iterations(tmp_path)
        assert [p.name for p in result] == ["iter_0_20260101_000000"]

    def test_crashed_runs_are_not_listed(self, tmp_path):
        (tmp_path / "iter_0_20260101_000000").mkdir()
        (tmp_path / "failed_1_20260101_000100").mkdir()

        assert [p.name for p in list_iterations(tmp_path)] == ["iter_0_20260101_000000"]


class TestCheckpoint:
    def test_returns_none_without_cleaned_trajectory(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        assert _checkpoint() is None
        assert list_iterations(tmp_path) == []

    def test_creates_first_iteration(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        _make_cleaned_traj(tmp_path)
        (tmp_path / "initial_CG.itp").write_text("; itp contents")

        iter_dir = _checkpoint()

        assert iter_dir is not None
        assert iter_dir.name.startswith("iter_0_")
        assert (iter_dir / "pbc.pdb").exists()
        assert (iter_dir / "pbc.xtc").exists()
        assert (iter_dir / "initial_CG.itp").read_text() == "; itp contents"

    def test_increments_index_across_runs(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        _make_cleaned_traj(tmp_path)

        first = _checkpoint()
        second = _checkpoint()

        assert first.name.startswith("iter_0_")
        assert second.name.startswith("iter_1_")
        assert [p.name for p in list_iterations(tmp_path)] == [first.name, second.name]

    def test_saves_mapping_json_when_provided(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        _make_cleaned_traj(tmp_path)
        mapping = {"MOL": {"B1": {"type": "SC3", "charge": 0, "atoms": ["C1"]}}}

        iter_dir = _checkpoint(mapping=mapping)

        saved = json.loads((iter_dir / "mapping.json").read_text())
        assert saved == mapping

    def test_no_mapping_json_when_not_provided(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        _make_cleaned_traj(tmp_path)

        iter_dir = _checkpoint()

        assert not (iter_dir / "mapping.json").exists()

    def test_multiple_itp_files_all_copied(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        _make_cleaned_traj(tmp_path)
        (tmp_path / "a.itp").write_text("a")
        (tmp_path / "b.itp").write_text("b")

        iter_dir = _checkpoint()

        assert (iter_dir / "a.itp").read_text() == "a"
        assert (iter_dir / "b.itp").read_text() == "b"

    def test_keep_last_prunes_old_iterations(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        _make_cleaned_traj(tmp_path)

        for _ in range(3):
            _checkpoint(keep_last=2)

        remaining = list_iterations(tmp_path)
        assert [p.name.split("_")[1] for p in remaining] == ["1", "2"]

    def test_numbers_continue_after_a_crashed_run(self, tmp_path):
        _make_cleaned_traj(tmp_path)
        (tmp_path / "iter_0_20260101_000000").mkdir()
        (tmp_path / "failed_1_20260101_000100").mkdir()

        assert _checkpoint().name.startswith("iter_2_")

    def test_keep_last_prunes_crashed_runs_older_than_the_kept(self, tmp_path):
        _make_cleaned_traj(tmp_path)
        for name in (
            "iter_0_20260101_000000",
            "failed_1_20260101_000100",
            "iter_2_20260101_000200",
            "failed_3_20260101_000300",
        ):
            (tmp_path / name).mkdir()

        _checkpoint(keep_last=2)  # iter_4

        names = sorted(p.name.split("_")[:2] for p in tmp_path.iterdir() if p.is_dir())
        assert names == [["failed", "3"], ["iter", "2"], ["iter", "4"]]

    def test_keep_last_minus_one_keeps_everything(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        _make_cleaned_traj(tmp_path)

        for _ in range(3):
            _checkpoint(keep_last=-1)

        assert len(list_iterations(tmp_path)) == 3

    def test_keep_last_none_disables_checkpointing(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        _make_cleaned_traj(tmp_path)

        result = _checkpoint(keep_last=None)

        assert result is None
        assert list_iterations(tmp_path) == []

    @pytest.mark.parametrize("bad_value", [0, -2, -5])
    def test_keep_last_invalid_values_raise(self, tmp_path, monkeypatch, bad_value):
        monkeypatch.chdir(tmp_path)
        _make_cleaned_traj(tmp_path)

        with pytest.raises(ValueError, match="keep_last must be"):
            _checkpoint(keep_last=bad_value)


class TestRunMdrun:
    """_run_mdrun with a fake mdrun (a python one-liner)."""

    def _fake(self, code):
        return [sys.executable, "-c", code]

    def test_echoes_output_and_returns(self, capsys):
        _run_mdrun(self._fake("print('step 100, will finish soon')"))
        assert "step 100" in capsys.readouterr().out

    def test_nonzero_exit_raises_with_output_tail(self, tmp_path, capsys):
        code = "import sys; print('bad topology'); sys.exit(1)"
        with (
            open(tmp_path / "gmx_run.log", "w") as log,
            pytest.raises(subprocess.CalledProcessError, match="bad topology"),
        ):
            _run_mdrun(self._fake(code), log=log)

        # Quiet: output went to the log, not the cell.
        assert "bad topology" in (tmp_path / "gmx_run.log").read_text()
        assert capsys.readouterr().out == ""

    def test_kills_process_stuck_after_fatal_error(self):
        code = "import time; print('Fatal error:', flush=True); time.sleep(60)"
        start = time.monotonic()
        with pytest.raises(RuntimeError, match="fatal error"):
            _run_mdrun(self._fake(code), fatal_grace=0.5, poll=0.1)
        assert time.monotonic() - start < 15

    def test_kills_silent_process(self):
        start = time.monotonic()
        with pytest.raises(RuntimeError, match="no output"):
            _run_mdrun(
                self._fake("import time; time.sleep(60)"), hang_timeout=1, poll=0.1
            )
        assert time.monotonic() - start < 15


class TestStageLogs:
    """The m/r/p .log parsing behind runSim's per-stage lines."""

    def test_finished_minimization_and_production(self):
        m = _stage_report(DATA / "min_finished.log")
        p = _stage_report(FINISHED_LOG)

        assert m["steps_done"] == 3491 and m["fmax"] == pytest.approx(24.808376)
        assert p["finished"] and not p["stopped_early"]
        assert p["steps_done"] == p["nsteps"] == 10000000
        assert _stage_result(m) == "3491 steps   Fmax 24.8 (target 10)   ✓"
        assert _stage_result(p) == "200.0/200.0 ns   31733 ns/day   0:09:05   ✓"

    def test_flags_truncated_run_with_lincs_warnings(self, tmp_path):
        log = FINISHED_LOG.read_text()
        log = log.replace("Statistics over 10000001", "Statistics over 3000001")
        log = log.replace(
            "Writing checkpoint",
            "Step 0, time 0 (ps)  LINCS WARNING\nWriting checkpoint",
        )
        (tmp_path / "p.log").write_text(log)

        result = _stage_result(_stage_report(tmp_path / "p.log"))

        assert result.startswith("60.0/200.0 ns")
        assert result.endswith("⚠ stopped early · 1 LINCS warnings")


def test_stage_line_is_append_only(tmp_path, capsys):
    shutil.copy(FINISHED_LOG, tmp_path / "p.log")  # nsteps = 10000000
    line = _StageLine("", tmp_path / "p.log")

    for step in (100, 600000, 2500000, 5000000, 7600000, 9999900):
        line(f"\rstep {step}, will finish soon")
    line.finish("RESULT")

    out = capsys.readouterr().out
    assert re.match(r"ETA \d\d:\d\d \(.+\) · 25 · 50 · 75 +RESULT\n$", out)
    assert out.index("RESULT") == _StageLine.WIDTH


# assess_overlap_matrix-style results for beads A, B, C.
_OVERLAP = {
    "bead_names": ["A", "B", "C"],
    "pairs": [("A", "B"), ("A", "C"), ("B", "C")],
    "overlaps": np.array([0.8, 0.6, 0.4]),
    "matrix": np.array([[1, 0.8, 0.6], [0.8, 1, 0.4], [0.6, 0.4, 1]]),
}


class TestRecordIteration:
    def _bonded(self, mu):
        x = np.arange(0.1, 50, 0.2)
        h = np.exp(-0.5 * ((x - mu) / 0.1) ** 2)
        h /= h.sum() * 0.2  # density, like measure_bonded_terms
        empty = {"targets": [], "bins": x, "hist": np.empty((0, x.size))}
        return {
            "distances": {"targets": [["A", "B"]], "bins": x, "hist": h[None]},
            "angles": empty,
            "dihedrals": empty,
        }

    def test_sasa_from_summary_records(self, tmp_path):
        (tmp_path / "iter_0_20260101_000000").mkdir()
        records = [
            {"name": "AA", "mean": 5.0, "sd": 0.1},
            {"name": "CG_Simulated", "mean": 5.3, "sd": 0.1},
        ]
        path = record_iteration(tmp_path, sasa=records, verbose=False)
        assert json.loads(path.read_text())["sasa_pct"] == pytest.approx(106.0)

    def test_writes_latest_and_prints_history(self, tmp_path, capsys):
        (tmp_path / "iter_0_20260101_000000").mkdir()
        latest = tmp_path / "iter_1_20260101_000100"
        latest.mkdir()

        path = record_iteration(
            tmp_path,
            note="bond A-B tweak",
            overlap=_OVERLAP,
            bonded=(self._bonded(2.2), self._bonded(2.2)),
            sasa=[("AA", 5.0, 0.1), ("CG_Simulated", 4.8, 0.1)],
        )

        assert path == latest / "metrics.json"
        m = json.loads(path.read_text())
        assert m["overlap_mean_oc"] == pytest.approx(0.6)
        assert m["bonded"]["✓"] == 1 and m["sasa_pct"] == pytest.approx(96.0)
        rows = capsys.readouterr().out.splitlines()
        assert rows[1].split() == ["0", "–", "–", "–", "–", "–"]
        assert rows[2].split() == [
            "1",
            "96.0",
            "✓",
            "0.60",
            "1",
            "0",
            "0",
            "bond",
            "A-B",
            "tweak",
        ]

    def test_no_iterations_raises(self, tmp_path):
        with pytest.raises(ValueError, match="run runSim first"):
            record_iteration(tmp_path)

    def test_history_has_per_term_and_overlap_data(self, tmp_path):
        first = tmp_path / "iter_0_20260101_000000"
        first.mkdir()
        latest = tmp_path / "iter_1_20260101_000100"
        latest.mkdir()

        record_iteration(
            tmp_path,
            note="shift",
            overlap=_OVERLAP,
            bonded=(self._bonded(2.2), self._bonded(2.5)),
            verbose=False,
        )
        history = iteration_history(tmp_path)

        assert history[0] == {"iteration": 0, "dir": first}  # never recorded
        h = history[1]
        assert h["iteration"] == 1 and h["dir"] == latest and h["note"] == "shift"
        assert h["overlap_beads"] == pytest.approx({"A": 0.7, "B": 0.6, "C": 0.5})
        assert h["overlap_pairs"] == pytest.approx({"A-B": 0.8, "A-C": 0.6, "B-C": 0.4})
        (term,) = h["terms"]
        assert term["term"] == "A-B" and term["status"] == "✗"
        assert term["mean_off"] is True and term["delta"] == pytest.approx(0.3)
        assert h["bonded"] == {"✓": 0, "⚠": 0, "✗": 1, "mean_off": 1}


def test_failure_reason_has_the_fatal_error():
    hung = RuntimeError(
        "mdrun hung (still running 30 s after a fatal error) and was killed.\n"
        "Command: gmx mdrun\nLast output:\nFatal error:\nNo particles\nmore"
    )
    assert sb._failure_reason(hung) == (
        "mdrun hung (still running 30 s after a fatal error) and was killed: No particles"
    )
    assert (
        sb._failure_reason(sb._GmxError(2, ["gmx"], output="")) == "gmx exit status 2"
    )
    assert sb._failure_reason(KeyboardInterrupt()) == "interrupted"


def test_runsim_status_file(monkeypatch, capsys):
    Path("memion_2.gro").write_text("gro")
    Path("topol.top").write_text("top")

    def mdrun_failing_in_prod(cmd, **kwargs):
        if cmd[4] == "p":  # -deffnm p
            raise RuntimeError("mdrun hung (no output for 600 s) and was killed.\nmore")

    monkeypatch.setattr(sb, "_run", lambda *args, **kwargs: None)
    monkeypatch.setattr(sb, "_run_mdrun", mdrun_failing_in_prod)
    with pytest.raises(RuntimeError):
        sb.runSim(cleanTraj=False, verbose=False)
    status = Path("runSim.status").read_text().splitlines()
    assert status[0].startswith("runSim · failed prod")
    assert status[0].endswith("mdrun hung (no output for 600 s) and was killed.")
    assert [line.split()[0] for line in status[1:]] == ["min", "rel"]

    monkeypatch.setattr(sb, "_run_mdrun", lambda *args, **kwargs: None)
    sb.runSim(cleanTraj=False, verbose=True)
    assert Path("runSim.status").read_text().startswith("runSim · done")
    out = capsys.readouterr().out  # default run_dir: output as before
    assert out.startswith("runSim · output → gmx_run.log\n  min    ⚠ no log\n")


class TestRunSimRunDir:
    """runSim/prepare_setup_water with run_dir, GROMACS faked."""

    def test_wrong_folder_raises_before_deleting(self):
        Path("p.notes").write_text("keep")  # matches the cleanup's "p.*"
        Path("step7b.pdb").write_text("keep")

        with pytest.raises(FileNotFoundError, match="Nothing was deleted"):
            sb.runSim(verbose=False)

        assert Path("p.notes").exists() and Path("step7b.pdb").exists()

    def test_missing_mdp_raises_before_deleting(self):
        for name in ("memion_2.gro", "topol.top"):
            Path(name).write_text(name)
        Path("p.notes").write_text("keep")

        with pytest.raises(FileNotFoundError, match="MDP file not found: rel_typo.mdp"):
            sb.runSim(relMDP="rel_typo.mdp", verbose=False)

        assert Path("p.notes").exists()

    def test_runs_in_run_dir_and_returns_the_run(self, tmp_path, monkeypatch):
        run_dir = tmp_path / "CG_WAT"
        run_dir.mkdir()
        for name in ("memion_2.gro", "topol.top"):
            (run_dir / name).write_text(name)
        itp = run_dir / "initial_CG.itp"
        itp.write_text("v1")
        elsewhere = tmp_path / "elsewhere"
        elsewhere.mkdir()
        (elsewhere / "p.notes").write_text("keep")  # cleanup must not touch it
        monkeypatch.chdir(elsewhere)

        cwds = []
        logs = {
            "m": "min_finished.log",
            "r": "prod_finished.log",
            "p": "prod_finished.log",
        }

        def fake_mdrun(cmd, *, cwd, **kwargs):
            cwds.append(cwd)
            prefix = cmd[cmd.index("-deffnm") + 1]
            shutil.copy(DATA / logs[prefix], cwd / f"{prefix}.log")
            if prefix == "r":
                itp.write_text("v2")  # edited before prod's grompp: prod reads v2
            if prefix == "p":
                (cwd / "step123b.pdb").write_text("crash")
                itp.write_text("v3")  # edited after prod's grompp: not simulated

        monkeypatch.setattr(sb, "_run", lambda *a, cwd, **k: cwds.append(cwd))
        monkeypatch.setattr(sb, "_run_mdrun", fake_mdrun)
        monkeypatch.setattr(
            sb, "_traj_cleanup", lambda *a, run_dir, **k: _make_cleaned_traj(run_dir)
        )

        run = sb.runSim(run_dir="../CG_WAT", verbose=False)

        assert cwds == [run_dir] * 6  # 3 x grompp + mdrun
        assert run["run_dir"] == run_dir and run["iter_dir"].parent == run_dir
        assert [s["flags"] for s in run["stages"].values()] == [
            [],
            [],
            ["1 crash files"],
        ]
        assert run["stages"]["prod"]["crash_files"] == ["step123b.pdb"]
        assert run["stages"]["min"]["fmax"] == pytest.approx(24.808376)
        assert run["ok"] is False
        assert (run["iter_dir"] / "initial_CG.itp").read_text() == "v2"
        assert run["itp_sha256"] == {
            "initial_CG.itp": hashlib.sha256(b"v2").hexdigest()
        }
        stored = {k: run[k] for k in ("ok", "stages", "itp_sha256")}
        assert iteration_history(run_dir)[0]["run"] == stored
        status = (run_dir / "runSim.status").read_text().splitlines()
        assert status[0].startswith("runSim · done")
        assert status[3].endswith("⚠ 1 crash files")
        assert (run_dir / "gmx_run.log").exists()
        assert sorted(p.name for p in elsewhere.iterdir()) == ["p.notes"]

    def test_mdrun_runs_in_cwd(self, tmp_path, capsys):
        (tmp_path / "x").mkdir()
        _run_mdrun(
            [sys.executable, "-c", "import os; print(os.getcwd())"], cwd=tmp_path / "x"
        )
        assert capsys.readouterr().out.strip() == str(tmp_path / "x")

    def test_prepare_setup_water_builds_in_run_dir(self, tmp_path, monkeypatch):
        (tmp_path / "cg_mapped.gro").write_text("gro")
        run_dir = tmp_path / "CG_WAT"
        run_dir.mkdir()
        (run_dir / "initial_CG.itp").write_text("itp")
        (tmp_path / "elsewhere").mkdir()
        monkeypatch.chdir(tmp_path / "elsewhere")  # relative paths: from run_dir
        gro = (
            "water\n    2\n"
            "    1W        W    1   0.000   0.000   0.000\n"
            "    2W        W    2   0.500   0.000   0.000\n"
            "   4.00000   4.00000   4.00000\n"
        )
        cwds = []

        def fake_run(cmd, *, cwd, **kwargs):
            cwds.append(cwd)
            if "memion.gro" in cmd:  # genion's output, read back for the ions
                (cwd / "memion.gro").write_text(gro)

        monkeypatch.setattr(sb, "_run", fake_run)

        sb.prepare_setup_water("../cg_mapped.gro", resname="MOL", run_dir=run_dir)

        assert cwds == [run_dir] * 6
        top = (run_dir / "topol.top").read_text()
        assert f'#include "{run_dir / "initial_CG.itp"}"' in top
        assert (run_dir / "gmx_setup_water.log").exists()
        assert list((tmp_path / "elsewhere").iterdir()) == []
        with pytest.raises(FileNotFoundError, match="initial_CG.itp not found"):
            sb.prepare_setup_water(
                tmp_path / "cg_mapped.gro", resname="MOL", run_dir=tmp_path / "new"
            )
        assert not (tmp_path / "new").exists()  # checked before creating it


_MAPPING = {"MOL": {"B1": {"type": "SC3", "charge": 0, "atoms": ["C1"]}}}


class TestCrashedRun:
    """runSim keeps a run that failed in its stages as failed_<N>_* (GROMACS faked)."""

    @pytest.fixture
    def run_dir(self, tmp_path):
        run_dir = tmp_path / "CG_WAT"
        run_dir.mkdir()
        for name in ("memion_2.gro", "topol.top"):
            (run_dir / name).write_text(name)
        (run_dir / "initial_CG.itp").write_text("v1")
        (run_dir / "iter_0_20260101_000000").mkdir()
        (run_dir / "step0a.pdb").write_text("an earlier run's")  # cleaned away
        return run_dir

    def _fake(
        self,
        monkeypatch,
        error=None,
        at="p",
        grompp_error=None,
        grompp_at=None,
        cleanup_error=None,
    ):
        """
        GROMACS that writes the stage logs. Stage `at`'s mdrun leaves a log cut
        short and a crash file, then raises `error` (if any); stage
        `grompp_at`'s grompp raises `grompp_error`; the cleanup `cleanup_error`.
        """
        logs = {"m": "min_finished.log", "r": "prod_finished.log"}

        def grompp(cmd, *, cwd, **kwargs):
            if grompp_error and cmd[cmd.index("-o") + 1] == f"{grompp_at}.tpr":
                raise grompp_error

        def mdrun(cmd, *, cwd, **kwargs):
            prefix = cmd[cmd.index("-deffnm") + 1]
            if prefix != at:
                shutil.copy(DATA / logs[prefix], cwd / f"{prefix}.log")
                return
            text = FINISHED_LOG.read_text().split("Finished mdrun")[0]
            (cwd / f"{prefix}.log").write_text(text + "LINCS WARNING\n")
            (cwd / "step12b.pdb").write_text("crash")
            if error is not None:
                raise error

        def cleanup(*args, run_dir, **kwargs):
            if cleanup_error is not None:
                raise cleanup_error
            _make_cleaned_traj(run_dir)

        monkeypatch.setattr(sb, "_run", grompp)
        monkeypatch.setattr(sb, "_run_mdrun", mdrun)
        monkeypatch.setattr(sb, "_traj_cleanup", cleanup)

    def test_kept_with_its_logs_and_itp(self, run_dir, monkeypatch, capsys):
        output = (
            "Fatal error:\nToo many LINCS warnings (1000)\n"
            "If you know what you are doing you can adjust the lincs warning threshold"
        )
        error = sb._GmxError(1, ["gmx", "mdrun"], output=output)
        reason = "gmx exit status 1: Too many LINCS warnings (1000)"
        self._fake(monkeypatch, error)

        with pytest.raises(subprocess.CalledProcessError) as raised:
            sb.runSim(run_dir=run_dir, mapping=_MAPPING, verbose=False)

        assert raised.value is error  # raised as before, with a note
        (failed,) = run_dir.glob("failed_*")
        assert failed.name.startswith("failed_1_")
        assert raised.value.__notes__ == [f"runSim kept the crashed run in {failed}"]
        assert sorted(p.name for p in failed.iterdir()) == [
            "gmx_run.log",
            "initial_CG.itp",
            "m.log",
            "mapping.json",
            "p.log",
            "r.log",
            "run.json",
            "step12b.pdb",
        ]
        run = json.loads((failed / "run.json").read_text())
        assert run["ok"] is False
        assert run["failed"] == {"stage": "prod", "reason": reason}
        assert list(run["stages"]) == ["min", "rel", "prod"]
        assert run["stages"]["prod"]["flags"] == [
            "did not finish",
            "1 LINCS warnings",
            "1 crash files",
        ]
        assert run["itp_sha256"] == {
            "initial_CG.itp": hashlib.sha256(b"v1").hexdigest()
        }
        status = (run_dir / "runSim.status").read_text().splitlines()
        assert status[0].startswith("runSim · failed prod")
        assert status[0].endswith(f"{reason} → {failed.name}")

        # In the history, in order; list_iterations still sees only iter_*.
        history = iteration_history(run_dir)
        assert [h["iteration"] for h in history] == [0, 1]
        assert history[1] == {"iteration": 1, "dir": failed, "run": run}
        assert [p.name for p in list_iterations(run_dir)] == ["iter_0_20260101_000000"]

        # The next run is iteration 2, and the table shows the crash.
        self._fake(monkeypatch)
        assert sb.runSim(run_dir=run_dir, verbose=False)["iter_dir"].name.startswith(
            "iter_2_"
        )
        record_iteration(run_dir, note="fixed")
        rows = capsys.readouterr().out.splitlines()
        crashed = f"✗ crashed in prod: {reason}"
        assert rows[2].rstrip().split(None, 6) == ["1", *["–"] * 5, crashed]
        assert rows[3].split()[-1] == "fixed"

    def test_hang_in_minimization(self, run_dir, monkeypatch):
        self._fake(monkeypatch, RuntimeError("mdrun hung (no output for 600 s)"), "m")

        with pytest.raises(RuntimeError, match="hung"):
            sb.runSim(run_dir=run_dir, verbose=False, stream_gmx=True)

        (failed,) = run_dir.glob("failed_*")
        run = json.loads((failed / "run.json").read_text())
        assert run["failed"] == {
            "stage": "min",
            "reason": "mdrun hung (no output for 600 s)",
        }
        assert list(run["stages"]) == ["min"]
        # Streamed output: no gmx_run.log of this run to keep.
        assert sorted(p.name for p in failed.iterdir()) == [
            "initial_CG.itp",
            "m.log",
            "run.json",
            "step12b.pdb",
        ]

    def test_grompp_after_a_blown_up_stage(self, run_dir, monkeypatch):
        """rel's mdrun leaves crash files and broken coordinates without failing;
        prod's grompp fails on them (the Phase 3 step 2 smoke run)."""
        output = (
            "Fatal error:\nA coordinate in file r.gro does not contain a '.'\n"
            "For more information and tips for troubleshooting, please check"
        )
        error = sb._GmxError(1, ["gmx", "grompp"], output=output)
        self._fake(monkeypatch, at="r", grompp_error=error, grompp_at="p")

        with pytest.raises(subprocess.CalledProcessError):
            sb.runSim(run_dir=run_dir, verbose=False)

        (failed,) = run_dir.glob("failed_*")
        run = json.loads((failed / "run.json").read_text())
        reason = "gmx exit status 1: A coordinate in file r.gro does not contain a '.'"
        assert run["failed"] == {"stage": "prod", "reason": reason}
        assert run["stages"]["rel"]["flags"] == [
            "did not finish",
            "1 LINCS warnings",
            "1 crash files",
        ]
        assert run["stages"]["prod"] == {"crash_files": [], "flags": ["grompp failed"]}
        assert sorted(p.name for p in failed.iterdir()) == [
            "gmx_run.log",
            "initial_CG.itp",
            "m.log",
            "r.log",
            "run.json",
            "step12b.pdb",
        ]

    @pytest.mark.parametrize(
        ("fake", "options"),
        [
            # the inputs: fails again on rerun
            (
                {"grompp_error": sb._GmxError(1, ["gmx", "grompp"]), "grompp_at": "m"},
                {},
            ),
            ({"error": KeyboardInterrupt()}, {}),
            ({"cleanup_error": sb._GmxError(1, ["gmx", "trjconv"])}, {}),
            ({"error": sb._GmxError(1, ["gmx", "mdrun"])}, {"keep_last": None}),
            ({"error": sb._GmxError(1, ["gmx", "mdrun"])}, {"cleanTraj": False}),
        ],
        ids=[
            "minimization grompp",
            "interrupted",
            "cleanup",
            "keep_last=None",
            "cleanTraj=False",
        ],
    )
    def test_nothing_kept(self, run_dir, monkeypatch, fake, options):
        self._fake(monkeypatch, **fake)

        with pytest.raises(
            (subprocess.CalledProcessError, KeyboardInterrupt)
        ) as raised:
            sb.runSim(run_dir=run_dir, verbose=False, **options)

        assert not list(run_dir.glob("failed_*"))
        assert not getattr(raised.value, "__notes__", None)
