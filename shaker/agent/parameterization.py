"""
One molecule's parameterization on disk: its folder, state, journal and lock
(plans/phase3-plan.md).

- `parameterization.json`: the inputs (paths, SHA-256), the options, the
  hardware and the versions. Written once, when the folder is created.
- `mapping.json`: the user's mapping, never changed (S01).
- `state.json`: where the run is, every iteration's topology, the open
  objections and the outcome. Written atomically after each completed step,
  with the number of journal lines it covers.
- `journal.jsonl`: one line per event, on disk as it happens.
- `lock`: the process working on it; a second one refuses to start.
- `aa/`, `cg/`, `replicates/`: the AA analysis, runSim's run folder, and one
  run folder per rerun of the final itp.

`Parameterization.create` starts one in a new folder and `Parameterization.open`
resumes one. Both check what they read and hold the lock until `close`.
"""

import hashlib
import json
import os
import platform
import socket
import subprocess
import threading
from dataclasses import asdict, is_dataclass
from datetime import UTC, datetime
from importlib.metadata import version
from pathlib import Path

from ..helper import _gmx
from .topology import Topology

SCHEMA = 1  # of parameterization.json and state.json
PROFILES = ("smoke", "dev", "production")  # phase3-plan.md I
FOLDERS = ("aa", "cg", "replicates")
INPUTS = ("structure", "trajectory")


class ParameterizationError(Exception):
    """A parameterization that can't be created or resumed as asked."""


class Parameterization:
    """
    One molecule's parameterization on disk. Make one with `create` or `open`.

    info : dict
        What `parameterization.json` holds.
    state : dict
        What `state.json` holds; changed in place, written by `save_state`.
    """

    def __init__(self, path, info, state, lines):
        self.path = Path(
            path
        ).absolute()  # runSim and GROMACS take paths from other folders
        self.info = info
        self.state = state
        self._lines = lines  # events in the journal
        self._open = True
        self._journal_lock = threading.Lock()  # the reruns log from threads

    # ------------------------------------------------------- create and resume

    @classmethod
    def create(
        cls,
        path,
        structure,
        trajectory,
        resname,
        mapping,
        profile="production",
        cores=None,
        mdrun=None,
        force_mapping=False,
        gmx_loc="",
    ):
        """
        Start a parameterization in a folder that doesn't exist yet or is
        empty.

        Parameters
        ----------
        path : str or Path
            Its folder.
        structure, trajectory : str or Path
            The AA structure and trajectory. Read only; their paths and
            SHA-256 are kept.
        resname : str
            The residue to parameterize, a key of `mapping`.
        mapping : dict
            The Shaker mapping dict with bead types. A copy is kept.
        profile : {"production", "dev", "smoke"}
            How runs are made and judged (phase3-plan.md I).
        cores : (int, int), optional
            First logical CPU and number of CPUs it may use. Needed
            for "smoke" and "dev", whose runs are pinned; not for
            "production".
        mdrun : str, optional
            mdrun options to use instead of the profile's defaults.
        force_mapping : bool
            Go on with a mapping beyond 10 % of the AA SASA (M11).
        gmx_loc : str
            Folder of the GROMACS executable, as in `runSim`; "" for the
            `gmx` on the PATH. Kept for every GROMACS call.
        """
        path = Path(path)
        if path.exists() and (not path.is_dir() or any(path.iterdir())):
            raise ParameterizationError(
                f"{path} isn't an empty folder; resume a parameterization with "
                "Parameterization.open"
            )
        if profile not in PROFILES:
            raise ParameterizationError(
                f"unknown profile {profile!r}; one of {PROFILES}"
            )
        if resname not in mapping:
            raise ParameterizationError(f"no residue {resname!r} in the mapping")
        inputs = {
            name: _input(file)
            for name, file in zip(INPUTS, (structure, trajectory), strict=True)
        }
        text = json.dumps(mapping, indent=1)
        info = {
            "schema": SCHEMA,
            "created": _now(),
            "inputs": inputs,
            "mapping_sha256": _sha256(text.encode()),
            "resname": resname,
            "profile": profile,
            "cores": _cores(cores, profile),
            "mdrun": mdrun,
            "force_mapping": bool(force_mapping),
            "gmx_loc": gmx_loc,
            "hardware": hardware(),
            "versions": versions(gmx_loc),
        }
        state = {
            "schema": SCHEMA,
            "stage": "created",
            "topologies": [],
            "objections": [],
            "outcome": None,
            "journal_lines": 0,
        }

        path.mkdir(parents=True, exist_ok=True)
        _lock(path)
        try:
            for folder in FOLDERS:
                (path / folder).mkdir()
            _write(path / "mapping.json", text)
            (path / "journal.jsonl").touch()
            _write(path / "state.json", _dumps(state))
            _write(
                path / "parameterization.json", _dumps(info)
            )  # last: the folder is complete
        except BaseException:
            _unlock(path)
            raise
        parameterization = cls(path, info, state, 0)
        parameterization.log("created", profile=profile)
        parameterization.save_state()
        return parameterization

    @classmethod
    def open(cls, path):
        """
        Resume the parameterization in `path`, after checking that its inputs,
        mapping, schema and journal are as they were left.
        """
        path = Path(path)
        if not (path / "parameterization.json").is_file():
            raise ParameterizationError(f"no parameterization in {path}")
        stale = _lock(path)
        try:
            info, state = (
                _read(path / "parameterization.json"),
                _read(path / "state.json"),
            )
            for name, data in (("parameterization.json", info), ("state.json", state)):
                if data.get("schema") != SCHEMA:
                    raise ParameterizationError(
                        f"{name} has schema {data.get('schema')}; this version reads "
                        f"schema {SCHEMA}"
                    )
            for name, recorded in info["inputs"].items():
                if _input(recorded["path"])["sha256"] != recorded["sha256"]:
                    raise ParameterizationError(
                        f"the {name} {recorded['path']} changed since the folder was "
                        "created"
                    )
            text = (path / "mapping.json").read_text(encoding="utf-8")
            if _sha256(text.encode()) != info["mapping_sha256"]:
                raise ParameterizationError("mapping.json changed since it was created")
            cut = _drop_cut_line(path / "journal.jsonl")
            parameterization = cls(path, info, state, 0)
            lines = parameterization._lines = len(parameterization.journal())
            if lines < state["journal_lines"]:
                raise ParameterizationError(
                    f"journal.jsonl has {lines} events, but state.json covers "
                    f"{state['journal_lines']}"
                )
        except BaseException:
            _unlock(path)
            raise
        if stale:
            parameterization.log("stale_lock", **stale)
        if cut:
            parameterization.log("journal_line_dropped", line=cut)
        parameterization.log("resumed", stage=state["stage"])
        return parameterization

    def close(self):
        """Release the lock. The parameterization can't be written to any more."""
        if self._open:
            _unlock(self.path)
            self._open = False

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def _check_open(self):
        if not self._open:
            raise ParameterizationError(
                f"the parameterization in {self.path} is closed"
            )

    # ------------------------------------------------------------------ state

    @property
    def mapping(self):
        """The user's mapping (S01)."""
        return json.loads((self.path / "mapping.json").read_text(encoding="utf-8"))

    def save_state(self):
        """Write `state` atomically, with the number of journal lines it covers."""
        self._check_open()
        self.state["journal_lines"] = self._lines
        _write(self.path / "state.json", _dumps(self.state))

    def topology(self, iteration):
        """The topology of an iteration (1, 2, ...)."""
        records = self.state["topologies"]
        if not 1 <= iteration <= len(records):
            raise ParameterizationError(f"no topology for iteration {iteration}")
        return Topology.from_dict(records[iteration - 1])

    def set_topology(self, iteration, topology):
        """
        Keep the topology of an iteration in `state` (written by `save_state`).
        Only the last iteration can be replaced, or the next one added.
        """
        records = self.state["topologies"]
        if not len(records) <= iteration <= len(records) + 1 or iteration < 1:
            raise ParameterizationError(
                f"iteration {iteration}: the state has {len(records)} topologies, so "
                f"only iteration {len(records)} or {len(records) + 1} can be set"
            )
        records[iteration - 1 :] = [topology.to_dict()]

    # ---------------------------------------------------------------- journal

    def log(self, event, **data):
        """Append one event to the journal, on disk at once."""
        self._check_open()
        line = json.dumps({"time": _now(), "event": event, **data}, default=_plain)
        with (
            self._journal_lock,
            open(self.path / "journal.jsonl", "a", encoding="utf-8") as f,
        ):
            f.write(line + "\n")
            f.flush()
            os.fsync(f.fileno())
            self._lines += 1

    def journal(self, since=0):
        """The events of the journal, from line `since` (0: all)."""
        events = []
        text = (self.path / "journal.jsonl").read_text(encoding="utf-8")
        for n, line in enumerate(text.splitlines()[since:], since + 1):
            try:
                events.append(json.loads(line))
            except json.JSONDecodeError as error:
                raise ParameterizationError(
                    f"journal.jsonl line {n} is damaged"
                ) from error
        return events


# ------------------------------------------------------------ machine and files


def hardware():
    """CPU model, logical CPUs and GPUs of this machine; None where unknown."""
    model = None
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                model = line.partition(":")[2].strip()
                break
    except OSError:
        pass
    gpus = _output(["nvidia-smi", "--query-gpu=name", "--format=csv,noheader"])
    return {
        "cpu": model or platform.processor() or None,
        "cpus": os.cpu_count(),
        "gpus": gpus.splitlines() if gpus else [],
    }


def versions(gmx_loc=""):
    """Shaker (and its git commit, if it runs from a checkout), GROMACS, Python."""
    here = Path(__file__).parent
    gmx = _output([_gmx(gmx_loc), "--version"]) or ""
    gromacs = next(
        (
            line.partition(":")[2].strip()
            for line in gmx.splitlines()
            if line.strip().startswith("GROMACS version")
        ),
        None,
    )
    commit = _output(["git", "-C", str(here), "rev-parse", "HEAD"])
    changed = _output(
        ["git", "-C", str(here), "status", "--porcelain", "--untracked-files=no"]
    )
    return {
        "shaker": version("martini-shaker"),
        "shaker_commit": commit.strip() if commit else None,
        "shaker_changed": None if commit is None else bool(changed and changed.strip()),
        "gromacs": gromacs,
        "python": platform.python_version(),
    }


def _output(command):
    """A command's standard output, or None if it can't run or fails."""
    try:
        done = subprocess.run(
            command, capture_output=True, text=True, timeout=60, check=True
        )
    except (OSError, subprocess.SubprocessError):
        return None
    return done.stdout


def _cores(cores, profile):
    if profile == "production":
        if cores is not None:
            raise ParameterizationError(
                "the production profile doesn't pin its runs; leave cores out"
            )
        return None
    if cores is None:
        raise ParameterizationError(
            f"the {profile} profile needs the cores the parameterization may use"
        )
    first, count = cores
    if (
        not (isinstance(first, int) and isinstance(count, int))
        or first < 0
        or count < 1
    ):
        raise ParameterizationError(
            f"cores {cores}: a first CPU (from 0) and a number of CPUs"
        )
    return {"first": first, "count": count}


def _input(file):
    """An input file's absolute path and SHA-256."""
    path = Path(file).resolve()
    if not path.is_file():
        raise ParameterizationError(f"input file {path} not found")
    digest = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            digest.update(block)
    return {"path": str(path), "sha256": digest.hexdigest()}


def _sha256(data):
    return hashlib.sha256(data).hexdigest()


def _now():
    return datetime.now(UTC).isoformat(timespec="seconds")


def _plain(value):
    """What `json` can't write by itself: numpy values, paths, dataclasses."""
    if hasattr(value, "tolist"):  # numpy scalars and arrays
        return value.tolist()
    if isinstance(value, Path):
        return str(value)
    if is_dataclass(value) and not isinstance(value, type):
        return asdict(value)
    raise TypeError(f"{type(value).__name__} can't go in the journal or state")


def _dumps(data):
    return json.dumps(data, indent=1, default=_plain)


def _read(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def _write(path, text):
    """Write a file atomically: a temporary file next to it, then a rename."""
    path = Path(path)
    temporary = path.with_name(path.name + ".tmp")
    try:
        with open(temporary, "w", encoding="utf-8") as f:
            f.write(text)
            f.flush()
            os.fsync(f.fileno())
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def _drop_cut_line(journal):
    """
    Drop a last line that an interruption cut short (no newline at the end),
    so that the next event starts on a line of its own. Returns it, or None.
    """
    text = journal.read_text(encoding="utf-8")
    if not text or text.endswith("\n"):
        return None
    keep, _, cut = text.rpartition("\n")
    _write(journal, keep + "\n" if keep else "")
    return cut


# ------------------------------------------------------------------------ lock


def _lock(path):
    """
    Take the lock, or refuse if a live process holds it. A lock left by a
    process on this machine that no longer runs is taken over; its record is
    returned, else None.
    """
    lock, host = Path(path) / "lock", socket.gethostname()
    me = {"pid": os.getpid(), "host": host, "since": _now()}
    stale = None
    while True:
        try:
            fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        except FileExistsError:
            try:
                holder = _read(lock)
            except (OSError, ValueError):
                raise ParameterizationError(
                    f"{lock} can't be read; delete it if no process works on this "
                    "parameterization"
                ) from None
            if holder["host"] != host or _alive(holder["pid"]):
                raise ParameterizationError(
                    f"{path} is in use by process {holder['pid']} on {holder['host']} "
                    f"since {holder['since']}"
                ) from None
            lock.unlink()
            stale = holder
            continue
        with os.fdopen(fd, "w", encoding="utf-8") as f:
            json.dump(me, f)
        return stale


def _unlock(path):
    """Release the lock if this process holds it."""
    lock = Path(path) / "lock"
    try:
        holder = _read(lock)
    except (OSError, ValueError):
        return
    if holder.get("pid") == os.getpid() and holder.get("host") == socket.gethostname():
        lock.unlink(missing_ok=True)


def _alive(pid):
    """Whether a process with this pid runs on this machine."""
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True  # it runs, under another user
    return True
