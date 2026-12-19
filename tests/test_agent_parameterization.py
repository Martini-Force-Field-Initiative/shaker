"""Tests for shaker/agent/parameterization.py: a molecule's parameterization on disk."""

import json
import os
import socket
import subprocess
import sys

import numpy as np
import pytest

from shaker.agent import Parameterization, ParameterizationError, Term, Topology
from shaker.agent import parameterization as parameterization_module

MAPPING = {"MOL": {"A": {"type": "TC1", "charge": 0, "atoms": ["C1", "C2"]}}}


@pytest.fixture(autouse=True)
def quick_probes(monkeypatch):
    """No nvidia-smi, gmx or git calls in every test (one test calls them)."""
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
    return Parameterization.create(path, *inputs, "MOL", MAPPING, **options)


def lock_of(pid, host=None):
    return json.dumps({"pid": pid, "host": host or socket.gethostname(), "since": "-"})


class TestCreate:
    def test_a_relative_folder_is_made_absolute(self, tmp_path, inputs, monkeypatch):
        # prepare_setup_water and runSim read paths from their own run folder
        monkeypatch.chdir(tmp_path)
        with create("p", inputs) as parameterization:
            assert parameterization.path == tmp_path / "p"
        with Parameterization.open("p") as parameterization:
            assert parameterization.path == tmp_path / "p"

    def test_the_folder(self, tmp_path, inputs):
        with create(
            tmp_path / "p", inputs, profile="dev", cores=(8, 16)
        ) as parameterization:
            names = {p.name for p in parameterization.path.iterdir()}
            assert names == {
                "parameterization.json",
                "state.json",
                "journal.jsonl",
                "mapping.json",
                "lock",
                "aa",
                "cg",
                "replicates",
            }
            info = json.loads(
                (parameterization.path / "parameterization.json").read_text()
            )
            assert info["inputs"]["structure"] == {
                "path": str(inputs[0].resolve()),
                "sha256": parameterization_module._sha256(b"structure"),
            }
            assert info["profile"] == "dev" and info["cores"] == {
                "first": 8,
                "count": 16,
            }
            assert info["hardware"] == {"cpus": 4} and info["versions"] == {"x": "1"}
            assert parameterization.mapping == MAPPING
            assert [e["event"] for e in parameterization.journal()] == ["created"]
            assert parameterization.state["stage"] == "created"
        assert not (tmp_path / "p" / "lock").exists()

    def test_never_over_an_existing_folder(self, tmp_path, inputs):  # phase3-plan.md
        create(tmp_path / "p", inputs).close()
        with pytest.raises(ParameterizationError, match="isn't an empty folder"):
            create(tmp_path / "p", inputs)
        (tmp_path / "other").mkdir()
        (tmp_path / "other" / "notes.txt").write_text("mine")
        with pytest.raises(ParameterizationError, match="isn't an empty folder"):
            create(tmp_path / "other", inputs)
        (tmp_path / "empty").mkdir()
        create(tmp_path / "empty", inputs).close()

    @pytest.mark.parametrize(
        "options, error",
        [
            ({"profile": "fast"}, "unknown profile"),
            ({"profile": "dev"}, "needs the cores"),
            ({"profile": "smoke", "cores": (0, 0)}, "a first CPU"),
            ({"cores": (0, 4)}, "doesn't pin"),
        ],
    )
    def test_options(self, tmp_path, inputs, options, error):  # I
        with pytest.raises(ParameterizationError, match=error):
            create(tmp_path / "p", inputs, **options)

    def test_gmx_loc_is_kept(self, tmp_path, inputs):
        with create(tmp_path / "p", inputs, gmx_loc="/opt/gromacs/bin") as made:
            assert made.info["gmx_loc"] == "/opt/gromacs/bin"

    def test_inputs(self, tmp_path, inputs):
        with pytest.raises(ParameterizationError, match="no residue"):
            Parameterization.create(tmp_path / "p", *inputs, "LIG", MAPPING)
        with pytest.raises(ParameterizationError, match="not found"):
            create(tmp_path / "p", (inputs[0], tmp_path / "missing.xtc"))
        assert not (tmp_path / "p").exists()  # nothing written

    def test_the_machine_is_recorded(self, tmp_path, inputs, monkeypatch):  # I
        monkeypatch.undo()
        with create(tmp_path / "p", inputs) as parameterization:
            assert parameterization.info["hardware"]["cpus"] == os.cpu_count()
            versions = parameterization.info["versions"]
            assert set(versions) == {
                "shaker",
                "shaker_commit",
                "shaker_changed",
                "gromacs",
                "python",
            }


class TestLock:
    def test_a_second_process_refuses_to_start(self, tmp_path, inputs):
        parameterization = create(tmp_path / "p", inputs)
        with pytest.raises(ParameterizationError, match="in use by process"):
            Parameterization.open(tmp_path / "p")  # also from the same process
        parameterization.close()
        Parameterization.open(tmp_path / "p").close()

    def test_a_lock_left_by_a_finished_process(self, tmp_path, inputs):
        create(tmp_path / "p", inputs).close()
        finished = subprocess.Popen([sys.executable, "-c", "pass"])
        finished.wait()
        (tmp_path / "p" / "lock").write_text(lock_of(finished.pid))
        with Parameterization.open(tmp_path / "p") as parameterization:
            stale = parameterization.journal()[-2]
            assert stale["event"] == "stale_lock" and stale["pid"] == finished.pid

    def test_a_lock_from_another_machine(self, tmp_path, inputs):
        create(tmp_path / "p", inputs).close()
        (tmp_path / "p" / "lock").write_text(lock_of(1, host="elsewhere"))
        with pytest.raises(ParameterizationError, match="on elsewhere"):
            Parameterization.open(tmp_path / "p")
        assert (tmp_path / "p" / "lock").exists()  # not taken from its owner

    def test_an_unreadable_lock(self, tmp_path, inputs):
        create(tmp_path / "p", inputs).close()
        (tmp_path / "p" / "lock").write_text("")
        with pytest.raises(ParameterizationError, match="can't be read"):
            Parameterization.open(tmp_path / "p")

    def test_closed(self, tmp_path, inputs):
        parameterization = create(tmp_path / "p", inputs)
        parameterization.close()
        with pytest.raises(ParameterizationError, match="closed"):
            parameterization.log("late")
        with pytest.raises(ParameterizationError, match="closed"):
            parameterization.save_state()


class TestState:
    def test_read_back(self, tmp_path, inputs):
        top = Topology("MOL", {"A": {}, "B": {}})
        top.add(Term("bond", "AB", 1, 0.35, k=5000))
        with create(tmp_path / "p", inputs) as parameterization:
            parameterization.set_topology(1, top)
            parameterization.state["stage"] = "run"
            parameterization.save_state()
        with Parameterization.open(tmp_path / "p") as parameterization:
            assert parameterization.state["stage"] == "run"
            assert parameterization.topology(1) == top
            with pytest.raises(
                ParameterizationError, match="no topology for iteration 2"
            ):
                parameterization.topology(2)

    def test_only_the_last_topology_changes(self, tmp_path, inputs):
        top = Topology("MOL", {"A": {}})
        with create(tmp_path / "p", inputs) as parameterization:
            with pytest.raises(ParameterizationError, match="only iteration 0 or 1"):
                parameterization.set_topology(2, top)
            parameterization.set_topology(1, top)
            parameterization.set_topology(2, top)
            parameterization.set_topology(2, top)  # not run yet: can be replaced
            with pytest.raises(ParameterizationError, match="only iteration 2 or 3"):
                parameterization.set_topology(1, top)
            assert len(parameterization.state["topologies"]) == 2

    def test_written_atomically(self, tmp_path, inputs, monkeypatch):
        parameterization = create(tmp_path / "p", inputs)
        before = (parameterization.path / "state.json").read_text()

        def interrupted(*args):
            raise OSError("disk full")

        monkeypatch.setattr(os, "replace", interrupted)
        parameterization.state["stage"] = "run"
        with pytest.raises(OSError):
            parameterization.save_state()
        assert (parameterization.path / "state.json").read_text() == before
        assert not (parameterization.path / "state.json.tmp").exists()
        monkeypatch.undo()
        parameterization.close()

    def test_schema(self, tmp_path, inputs):
        create(tmp_path / "p", inputs).close()
        state = json.loads((tmp_path / "p" / "state.json").read_text())
        state["schema"] = 2
        (tmp_path / "p" / "state.json").write_text(json.dumps(state))
        with pytest.raises(ParameterizationError, match="state.json has schema 2"):
            Parameterization.open(tmp_path / "p")
        assert not (tmp_path / "p" / "lock").exists()  # released on the error


class TestResumeChecks:
    def test_changed_inputs(self, tmp_path, inputs):  # never on trust
        create(tmp_path / "p", inputs).close()
        inputs[1].write_bytes(b"another trajectory")
        with pytest.raises(ParameterizationError, match="trajectory .* changed"):
            Parameterization.open(tmp_path / "p")
        inputs[1].unlink()
        with pytest.raises(ParameterizationError, match="not found"):
            Parameterization.open(tmp_path / "p")

    def test_changed_mapping(self, tmp_path, inputs):  # S01
        create(tmp_path / "p", inputs).close()
        (tmp_path / "p" / "mapping.json").write_text(json.dumps({"MOL": {}}))
        with pytest.raises(ParameterizationError, match="mapping.json changed"):
            Parameterization.open(tmp_path / "p")

    def test_nothing_to_resume(self, tmp_path):
        with pytest.raises(ParameterizationError, match="no parameterization"):
            Parameterization.open(tmp_path)

    def test_a_journal_shorter_than_the_state(self, tmp_path, inputs):
        with create(tmp_path / "p", inputs) as parameterization:
            parameterization.log("stage", stage="map")
            parameterization.save_state()
        (tmp_path / "p" / "journal.jsonl").write_text("")
        with pytest.raises(
            ParameterizationError, match="has 0 events, but state.json covers 2"
        ):
            Parameterization.open(tmp_path / "p")


class TestJournal:
    def test_events(self, tmp_path, inputs):
        with create(tmp_path / "p", inputs) as parameterization:
            parameterization.log(
                "run", ns_per_day=np.float64(1.5e4), stages=np.array([1, 2])
            )
            parameterization.log("analysis", path=tmp_path)
            run, analysis = parameterization.journal(since=1)
            assert run["event"] == "run" and run["ns_per_day"] == 1.5e4
            assert run["stages"] == [1, 2] and analysis["path"] == str(tmp_path)
            assert "time" in run
            with pytest.raises(TypeError, match="can't go in the journal"):
                parameterization.log("bad", value=object())

    def test_a_line_cut_short(self, tmp_path, inputs):
        create(tmp_path / "p", inputs).close()
        with open(tmp_path / "p" / "journal.jsonl", "a") as f:
            f.write('{"event": "ru')  # the process was killed while writing
        with Parameterization.open(tmp_path / "p") as parameterization:
            events = [e["event"] for e in parameterization.journal()]
            assert events == ["created", "journal_line_dropped", "resumed"]
            assert parameterization.journal()[1]["line"] == '{"event": "ru'

    def test_a_damaged_line(self, tmp_path, inputs):
        create(tmp_path / "p", inputs).close()
        path = tmp_path / "p" / "journal.jsonl"
        path.write_text("garbage\n" + path.read_text())
        with pytest.raises(ParameterizationError, match="line 1 is damaged"):
            Parameterization.open(tmp_path / "p")
