"""
One molecule's parameterization from its inputs to a label, unattended
(plans/phase3-plan.md, "The run, stage by stage").

`Orchestrator(parameterization, decider).run()` goes through the stages:

- the mapping and its SASA gate (G1);
- the survey and the rigid units (G2, G3);
- the AA measurements and the constructions (`first_topology`);
- the iterations: D1 for iteration 1, then each run, its analysis, the
  judgement (C1–C5 and `outcome`), D4, and D2 or D3 for the next topology;
- after an unstable run that no repair fixes, the way back to the last
  stable run, from which D3 plans again (M48);
- the reruns of the final itp, once C1–C5 pass (M10).

Code is authoritative. The label comes from `outcome`, never from the
decider's D4. Whether a change is left (F) is the RulesDecider's own D3 code,
whatever decider answers. Every step a decider proposes is checked by the
policy before it is applied, and re-asked once with the reasons if it is
refused. When the rules have nothing left and a criterion fails, a model's
D3 is asked once more, with every stage open, before the run ends (M50).

A model's calls are written to ``llm/``, one file per call, which the
`decision` event names with its SHA-256 (plans/phase4-plan.md, "Files"); the
model's thinking, when the endpoint returns it, also goes next to it as plain
text (``.thinking.txt``). The decider of each run or resume is in
`state.json` ("deciders").

Every completed step is in `state.json`, so `run` on a reopened
parameterization goes on from where it stopped (Resume). A technical failure
that happens again after one retry, or an answer refused twice, ends the run
with the label "failed". Anything else that goes wrong is journalled and
raised, and the parameterization can be resumed once it is fixed.

The labels and their reasons, the iterations and the itps are written to
`summary.json` when the run ends. When the last run was unstable, the message
names the last stable itp, the one to use (M48).

Rule IDs (R.., S.., X..) are the rows of plans/rule-classification.md.
"""

import json
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, replace
from pathlib import Path

from ..system_builders import iteration_history
from . import operations as default_operations
from .criteria import (
    Check,
    Outcome,
    check_mapping,
    check_units,
    criteria,
    itp_to_use,
    outcome,
)
from .deciders import (
    NoAnswer,
    Question,
    RulesDecider,
    acted_without_action,
    actions,
    alternatives,
    answer_problems,
    evidence,
    missing_alternatives,
    rejection,
    rejections,
)
from .operations import ITP, RERUNS, RunRecord, mdrun_options
from .parameterization import ParameterizationError, _dumps, _sha256, _write
from .policy import BORDERLINE_FROM, MAX_ITERATIONS, Policy, Run
from .topology import Topology

# What `state.json` holds besides `Parameterization`'s own keys.
STATE = {
    "gates": [],  # G1–G3, as dicts of `Check`
    "start": None,  # the topology before any action
    "added_targets": [],  # added after the survey: {"id", "beads", "alternative"?}
    "boxes": [],  # run folders with a water box
    "runs": [],  # one per iteration run: folder, status, passed, rerun_failed, undone
    "steps": [],  # one per topology: the decision that made it
    "rerun_sets": [],  # {"iteration", "runs"}: the reruns of a final itp
    "d4": None,  # the iteration whose D4 is answered
    "deciders": [],  # the decider of each run or resume, when it changed
    "wall_s": 0.0,
}
# What a model call's record in the `decision` event keeps (the rest is in llm/)
CALL = (
    "model",
    "endpoint",
    "attempts",
    "failure",
    "http_retries",
    "latency_s",
    "wait_s",
    "prompt_tokens",
    "completion_tokens",
    "max_context",
    "context_full",
)


class Failed(Exception):
    """A technical failure after its retry, or an answer refused twice."""


class Orchestrator:
    """
    Runs one parameterization to its outcome.

    Parameters
    ----------
    parameterization : Parameterization
        New, or reopened to resume.
    decider : optional
        Answers D1–D4 (`deciders.py`); the RulesDecider by default.
    operations : optional
        What needs no decision (`operations.py`, the default); tests give a
        fake.

    Examples
    --------
    >>> with Parameterization.open("runs/1MNA") as p:
    ...     summary = Orchestrator(p).run()
    >>> summary["label"], summary["itp"]
    """

    def __init__(self, parameterization, decider=None, operations=None):
        self.p = parameterization
        self.root = self.p.path.resolve()
        self.decider = decider or RulesDecider()
        self.ops = operations or default_operations
        self.rules = RulesDecider()  # F: whether a change is left
        self.mapped = self.candidates = self.start = None
        self.gates, self.runs = [], []
        self._mark = time.monotonic()

    @property
    def state(self):
        return self.p.state

    # ------------------------------------------------------------------ run

    def run(self):
        """
        Go on to the outcome and return the summary, also in `summary.json`.
        A parameterization that has its outcome already isn't touched.
        """
        if self.state["outcome"] is not None:
            return json.loads((self.p.path / "summary.json").read_text())
        for key, value in STATE.items():
            self.state.setdefault(key, json.loads(json.dumps(value)))
        self._record_decider()
        try:
            self._setup()
            while self.state["outcome"] is None:
                self._advance()
        except Failed as error:
            self.p.log("failed", reason=str(error))
            self._finish(Outcome("failed", str(error), self.gates))
        except BaseException as error:
            self.p.log("error", error=f"{type(error).__name__}: {error}")
            raise
        return json.loads((self.p.path / "summary.json").read_text())

    def _save(self):
        now = time.monotonic()
        self.state["wall_s"] = round(self.state["wall_s"] + now - self._mark, 1)
        self._mark = now
        self.p.save_state()

    def _record_decider(self):
        """The decider of this run or resume, in state.json and the journal, if it changed."""
        described = self.decider.describe()
        known = self.state["deciders"]
        if known and {k: v for k, v in known[-1].items() if k != "from"} == described:
            return
        iteration = len(self.state["topologies"]) + 1
        known.append({**described, "from": iteration})
        self.p.log("decider", iteration=iteration, **described)
        self._save()

    def _stage(self, name):
        self.state["stage"] = name
        self.p.log("stage", stage=name)
        self._save()

    def _rel(self, path):
        """A path inside the parameterization, relative to its folder."""
        return Path(path).resolve().relative_to(self.root).as_posix()

    # ---------------------------------------------------------------- setup

    def _setup(self):
        """Mapping, gates, survey, AA, constructions; on a resume, what they gave."""
        st, info = self.state, self.p.info
        if st["stage"] == "created":
            self.mapped = self.ops.map_aa(self.p)
            sasa = self.ops.mapping_sasa(self.p, self.mapped)
            g1 = check_mapping(sasa["CG_Mapped"]["pct"], info["force_mapping"])
            st["gates"] = [asdict(g1)]
            self._stage("mapped")
        else:
            self.mapped = self.ops.mapped(self.p)
        self.gates = [Check(**g) for g in st["gates"]]
        if self._gate_label():
            return
        found, units = self.ops.survey(self.p, self.mapped)
        if st["stage"] == "mapped":
            g3 = self.ops.inputs_whole(self.p, self.mapped, found)
            st["gates"] += [asdict(check_units(found, units)), asdict(g3)]
            self.gates = [Check(**g) for g in st["gates"]]
            self._stage("surveyed")
            if self._gate_label():
                return
        self.candidates = self.ops.measure_aa(self.p, self.mapped, found)
        if st["start"] is None:
            surveyed = len(self.candidates)
            self.start = self.ops.first_topology(
                self.p, self.mapped, self.candidates, units
            )
            st["start"] = self.start.to_dict()
            st["added_targets"] = [_target(c) for c in self.candidates][surveyed:]
            self._stage("iterating")
        else:
            self.start = Topology.from_dict(st["start"])
            self._measure_again()

    def _gate_label(self):
        """End the run if a gate fails (needs_mapping, needs_review)."""
        result = outcome(self.gates, self.candidates, [])
        if result.label is not None:
            self._finish(result)
            return True
        return False

    def _measure_again(self):
        """
        On a resume, the candidates added after the survey, measured again in
        the order they came, so every one gets its ID back.
        """
        targets = self.state["added_targets"]
        new = []
        for batch in _batches([t["beads"] for t in targets]):
            new += self.ops.measure_targets(self.p, self.mapped, self.candidates, batch)
        for c, target in zip(new, targets, strict=False):
            if target.get("alternative"):
                c.tags.append("alternative")
        if [_target(c) for c in new] != targets:
            raise ParameterizationError(
                "the candidates added after the survey came back as "
                f"{[_target(c) for c in new]}, not as state.json has them"
            )

    # ----------------------------------------------------------- iterations

    def _advance(self):
        """One completed step: a topology, a run, or a judgement and what follows."""
        k = len(self.state["topologies"])
        if k == 0:
            return self._iteration1()
        if len(self.state["runs"]) < k:
            return self._run_iteration(k)
        self._load_runs()
        return self._judge()

    def _iteration1(self):
        """The constructions and D1's bonds (R05)."""
        policy = Policy(self.candidates, self.start)
        question = Question.at("D1", policy)
        if question.ids:
            answer, verdict = self._ask(question)
        else:  # the units and links hold every pair
            answer, verdict = {"decisions": []}, policy.check([])
            if not verdict.ok:
                raise Failed(f"iteration 1: {'; '.join(map(str, verdict.errors))}")
        self._apply(1, question, answer, verdict.topology)

    def _apply(self, iteration, question, answer, topology):
        """Keep the topology of `iteration`, the step that made it, its changes."""
        st = self.state
        changes = [
            {"term": "-".join(item.beads), "rule": c.rule, "reason": c.reason}
            for item in (*topology.terms, *topology.exclusions)
            for c in item.changes
            if c.iteration == iteration
        ]
        self.p.set_topology(iteration, topology)
        done = actions(question, answer) if question.ids else []
        step = {
            "iteration": iteration,
            "point": question.point,
            "stage": question.policy.stage,
            "decider": self.decider.name,
            "diagnosis": answer.get("diagnosis", ""),
            "actions": [
                {"action": a.action, "target": a.target, "reason": a.reason}
                for a in done
            ],
        }
        if question.nothing_left:
            step["nothing_left"] = True  # M50
        if question.point == "D3" and done:  # marks for the score (N, P13)
            step["kinds"] = sorted({_step_kind(a.action) for a in done})
            step["on_failing"] = _on_failing(question.policy, done)
        st["steps"][iteration - 1 :] = [step]
        self.p.log("step", **step, changes=changes)
        self._save()

    def _run_iteration(self, k):
        """Iteration k's run, or the one a resume finds for its itp."""
        st, cg = self.state, self.p.path / "cg"
        topology = self.p.topology(k)
        if "cg" not in st["boxes"]:
            self.ops.water_box(self.p, topology, self.mapped)
            st["boxes"].append("cg")
            self._save()
        recorded = {self.root / r["folder"] for r in st["runs"]}
        record = self._recover(cg, topology, recorded)
        if record is None:
            record = self._run(topology, cg, 0, f"iteration {k}")
        st["runs"].append(self._entry(record))
        self._save()

    def _recover(self, run_dir, topology, recorded):
        """
        A run of this topology's itp that was started but isn't recorded, as
        a `RunRecord`, crash included; None if there is none.
        """
        sha = self.ops.write_itp(topology, run_dir)
        found = [
            e
            for e in iteration_history(run_dir)
            if Path(e["dir"]).resolve() not in recorded
            and e.get("run", {}).get("itp_sha256", {}).get(ITP) == sha
        ]
        if not found:
            return None
        entry = found[-1]
        status = "crashed" if "failed" in entry["run"] else "finished"
        self.p.log("run_recovered", folder=entry["dir"], status=status)
        return RunRecord(status, Path(run_dir), sha, Path(entry["dir"]), entry["run"])

    def _run(self, topology, run_dir, slot, what):
        """One run, retried once after a technical failure (E)."""
        record = self.ops.run(self.p, topology, run_dir, slot)
        if record.status == "technical":
            self.p.log("retry", what=what, error=record.error)
            record = self.ops.run(self.p, topology, run_dir, slot)
            if record.status == "technical":
                raise Failed(f"{what}: technical failure, twice: {record.error}")
        return record

    def _entry(self, record):
        return {
            "folder": self._rel(record.folder),
            "status": record.status,
            "wall_s": round(record.wall_s, 1),
        }

    def _load_runs(self):
        """
        `Run`s of the iterations recorded and not loaded yet: analysed if
        they finished and weren't, and compared on every candidate.
        """
        st, cg = self.state, self.p.path / "cg"
        if len(self.runs) == len(st["runs"]):
            return
        history = {Path(e["dir"]).resolve(): e for e in iteration_history(cg)}
        for i in range(len(self.runs), len(st["runs"])):
            recorded = st["runs"][i]
            folder = self.root / recorded["folder"]
            entry = history.get(folder)
            if entry is None:
                raise ParameterizationError(
                    f"iteration {i + 1}: {recorded['folder']} is recorded but gone"
                )
            if recorded["status"] == "finished" and "terms" not in entry:
                record = RunRecord("finished", cg, "", folder, entry.get("run"))
                note = self._note(i + 1)
                entry = self.ops.analyse(
                    self.p, self.mapped, self.candidates, record, note
                )
            run = Run.from_history(self.p.topology(i + 1), entry)
            if recorded.get("rerun_failed"):
                run.result = recorded["rerun_failed"]["result"]
            run.undone = recorded.get("undone")
            self.runs.append(run)
            self._complete(i)

    def _note(self, iteration):
        step = self.state["steps"][iteration - 1]
        done = ", ".join(f"{a['action']} {a['target']}" for a in step["actions"])
        return f"{step['point']}: {done or 'no action'}"

    def _complete(self, i):
        """Compare run i on the candidates added after it."""
        run, recorded = self.runs[i], self.state["runs"][i]
        if recorded["status"] != "finished" or run.comparison is None:
            return
        folder = self.root / recorded["folder"]
        extra = self.ops.compare_missing(
            self.p, self.candidates, folder, run.comparison
        )
        if extra:
            run.comparison = [*run.comparison, *extra]

    # ------------------------------------------------------------- judging

    def _judge(self):
        """The label, or the reruns, or the next step."""
        st, k = self.state, len(self.runs)
        plan = self._plan()
        result = self._outcome(plan is not None)
        passed = all(c.passed for c in result.checks if c.id.startswith("C"))
        self.p.log(
            "judged",
            iteration=k,
            label=result.label,
            message=result.message,
            checks=[str(c) for c in result.checks],
            changes_left=plan is not None,
        )
        if passed and not st["runs"][-1].get("passed"):
            st["runs"][-1]["passed"] = True  # C1–C5 in its own run
            self._save()
        if st["d4"] != k:
            self._d4(result, passed)
            st["d4"] = k
            self._save()
        if result.label is not None:
            if plan is None and self._last_question(result):
                stage = max(k + 1, BORDERLINE_FROM)
                policy = Policy(self.candidates, self.start, self.runs, stage)
                return self._next("D3", policy, result)
            return self._finish(result)
        if passed:
            return self._reruns(k)
        if plan is None:  # outcome would have a label
            raise RuntimeError(f"iteration {k}: nothing to do and no label")
        return self._next(*plan)

    def _last_question(self, result):
        """
        Whether a model is asked before the run ends (M50): the rules have
        nothing left, a criterion fails, and an iteration is left.
        """
        return (
            getattr(self.decider, "asks_when_nothing_left", False)
            and result.label == "not_acceptable"
            and len(self.runs) < MAX_ITERATIONS
        )

    def _outcome(self, changes_left):
        k, sets = len(self.runs), self.state["rerun_sets"]
        replicates = []
        if sets and sets[-1]["iteration"] == k:
            replicates = [r["result"] for r in sets[-1]["runs"]]
        return outcome(
            self.gates,
            self.candidates,
            self.runs,
            replicates,
            self.p.info["profile"],
            changes_left,
        )

    def _plan(self):
        """
        The next decision, ("D2" or "D3", its policy), or None when no allowed
        change is left (F). After an unstable run only a repair can come (G).
        If none applies, or the unstable run was a repair already, the runs
        since the last stable one are undone, and the step is planned from
        that run (M48). When nothing is left at the iteration's stage, the
        next stage's changes are allowed at once (M45): at iteration 2 the
        iteration-3 terms, at iteration 3 the borderline torsions. The
        alternatives of a stuck term are measured before D3 is asked (S11,
        M43).
        """
        runs, k = self.runs, len(self.runs)
        if k >= MAX_ITERATIONS:
            return None
        if runs[-1].stable is False and runs[-1].undone is None:
            policy = Policy(self.candidates, self.start, runs, max(k + 1, 3))
            if not self._repaired() and self.rules.step(policy)[0]:
                return "D3", policy
            if not self._go_back():
                return None
        for stage in range(k + 1, max(k + 1, BORDERLINE_FROM) + 1):
            policy = Policy(self.candidates, self.start, runs, stage)
            if stage == 2:
                if self.candidates.iteration2(policy.comparison, policy.topology):
                    return "D2", policy
                continue
            while self._measure_alternatives(policy):
                policy = Policy(self.candidates, self.start, runs, stage)
            if self.rules.step(policy)[0]:
                return "D3", policy
        return None

    def _repaired(self):
        """Whether the last run's itp was a repair: it followed an unstable run (G)."""
        runs = self.runs
        return len(runs) > 1 and runs[-2].stable is False and runs[-2].undone is None

    def _go_back(self):
        """
        Undo the runs since the last stable one, whose itp has run already, so
        the next step starts from it (M48); the policy refuses the changes they
        made. False if no kept run was stable.
        """
        st, runs = self.state, self.runs
        stable = [i for i, run in enumerate(runs) if run.stable and run.undone is None]
        if not stable:
            return False
        to = stable[-1] + 1
        undone = [i + 1 for i in range(to, len(runs)) if runs[i].undone is None]
        for n in undone:
            runs[n - 1].undone = st["runs"][n - 1]["undone"] = to
        itp = f"{st['runs'][to - 1]['folder']}/{ITP}"
        self.p.log("went_back", iteration=len(runs), to=to, undone=undone, itp=itp)
        self._save()
        return True

    def _measure_alternatives(self, policy):
        """
        Measure the alternatives of the stuck terms that aren't candidates, in
        AA and in every finished run (S11). True if any was added.
        """
        missing = missing_alternatives(policy)
        if not missing:
            return False
        new = self.ops.measure_targets(self.p, self.mapped, self.candidates, missing)
        if not new:
            return False
        for c in new:
            c.tags.append("alternative")  # counts in C3 once it has a term (M47)
        self.state["added_targets"] += [_target(c) for c in new]
        for i in range(len(self.runs)):
            self._complete(i)
        self._save()
        return True

    def _d4(self, result, passed):
        """D4, for the record: code decides, a disagreement is journalled."""
        k = len(self.runs)
        policy = Policy(self.candidates, self.start, self.runs)
        answer, _ = self._ask(Question.at("D4", policy, outcome=result))
        code = "stop" if result.label is not None or passed else "continue"
        if answer["decision"] != code:
            self.p.log("d4_disagreement", iteration=k, decider=answer, code=code)

    def _next(self, point, policy, ending=None):
        """
        D2 or D3, and the topology of the next iteration. `ending`: the
        outcome the run ends with unless the model's D3 proposes a step
        (M50); `no_change` ends it.
        """
        iteration = policy.iteration
        objections = self._open_objections(policy) if point == "D3" else []
        question = Question.at(
            point, policy, objections=objections, nothing_left=ending is not None
        )
        answer, verdict = self._ask(question)
        if point == "D2":
            for o in answer.get("objections", []):
                found = {**o, "raised_at": iteration, "status": "open"}
                self.state["objections"].append(found)
                self.p.log("objection_raised", **found)
        else:
            self._resolve(answer, iteration)
        if ending is not None and not actions(question, answer):
            self.p.log("no_change", iteration=iteration, reason=answer["diagnosis"])
            return self._finish(ending)
        self._apply(iteration, question, answer, verdict.topology)

    # ----------------------------------------------------------- objections

    def _open_objections(self, policy):
        """The open objections, each with the evidence code attaches (M13)."""
        return [
            {key: o[key] for key in ("id", "code", "reason", "raised_at")}
            | {"evidence": evidence(policy, o["id"])}
            for o in self.state["objections"]
            if o["status"] == "open"
        ]

    def _resolve(self, answer, iteration):
        """acted and dismissed close an objection; keep_open leaves it open."""
        for r in answer.get("objection_resolutions", []):
            for o in self.state["objections"]:
                if o["id"] == r["id"] and o["status"] == "open":
                    if r["resolution"] != "keep_open":
                        o["status"] = r["resolution"]
                        o["resolved_at"] = iteration
                    o.setdefault("resolutions", []).append(
                        {"iteration": iteration, **r}
                    )
            self.p.log("objection_resolved", iteration=iteration, **r)

    # -------------------------------------------------------------- asking

    def _ask(self, question):
        """
        The decider's answer and the policy's verdict on its step. Refused
        answers (schema, coverage, policy) are re-asked once with the reasons;
        a second refusal ends the run (`Failed`).
        """
        for attempt in (1, 2):
            event = {
                "point": question.point,
                "decider": self.decider.name,
                "attempt": attempt,
                "iteration": question.policy.iteration,
                "stage": question.policy.stage,
                "ids": len(question.ids),
            }
            if question.nothing_left:
                event["nothing_left"] = True
            try:
                answer = self.decider.decide(question)
            except NoAnswer as error:
                call = self._record_call(question, attempt)
                self.p.log(
                    "decision", **event, answer=None, problems=[str(error)], model=call
                )
                raise Failed(str(error)) from error
            call = self._record_call(question, attempt)
            if call is not None:
                event["model"] = call
            problems, verdict = answer_problems(question, answer), None
            if not problems and question.point != "D4":
                verdict = question.policy.check(actions(question, answer))
                problems = [str(e) for e in verdict.errors]
                problems += acted_without_action(question, answer)
            self.p.log(
                "decision",
                **event,
                answer=answer,
                problems=problems,
                warnings=[str(w) for w in verdict.warnings] if verdict else [],
            )
            if not problems:
                return answer, verdict
            question.rejected = problems
        raise Failed(
            f"{question.point} at iteration {question.policy.iteration}: the "
            f"{self.decider.name} decider's answer was refused twice: "
            + "; ".join(problems)
        )

    def _record_call(self, question, attempt):
        """
        The decider's last model call, written to ``llm/``; for the
        `decision` event, its file, SHA-256 and what it cost. None without one.
        """
        call = getattr(self.decider, "last_call", None)
        if call is None:
            return None
        self.decider.last_call = None
        folder = self.p.path / "llm"
        folder.mkdir(exist_ok=True)
        n = len(list(folder.glob("*.json"))) + 1  # a resume goes on numbering
        name = f"{n:03d}_{question.point}_i{question.policy.iteration}_a{attempt}.json"
        text = _dumps(call)
        _write(folder / name, text)
        record = call["record"]
        if any(record.get("thinking") or ()):  # for reading; the JSON has it too
            _write(folder / name.replace(".json", ".thinking.txt"), _thinking(call))
        return {
            "file": f"llm/{name}",
            "sha256": _sha256(text.encode()),
            **{key: record.get(key) for key in CALL},
        }

    # -------------------------------------------------------------- reruns

    def _reruns(self, k):
        """
        The final itp rerun (M10), all at once, each on its own cores. A rerun
        that crashes or has LINCS warnings counts as the last run's stability
        (F), so D3 can repair it; the reruns start over after the repair.
        """
        st, info = self.state, self.p.info
        n = RERUNS[info["profile"]]
        for slot in range(n):  # too few cores is found before anything runs
            mdrun_options(info, slot)
        topology = self.p.topology(k)
        folders = [self.p.path / "replicates" / f"r{i}" for i in range(1, n + 1)]
        for folder in folders:
            if self._rel(folder) not in st["boxes"]:
                self.ops.water_box(self.p, topology, self.mapped, folder)
                st["boxes"].append(self._rel(folder))
                self._save()
        recorded = {
            self.root / r["folder"] for s in st["rerun_sets"] for r in s["runs"]
        }
        records = [self._recover(f, topology, recorded) for f in folders]
        for attempt in (1, 2):
            todo = [i for i, r in enumerate(records) if r is None or _technical(r)]
            if not todo:
                break
            if attempt == 2:
                self.p.log("retry", what="reruns", slots=todo)
            with ThreadPoolExecutor(max_workers=len(todo)) as pool:
                jobs = {
                    i: pool.submit(self.ops.run, self.p, topology, folders[i], i)
                    for i in todo
                }
                for i, job in jobs.items():
                    records[i] = job.result()
        failed = [r for r in records if _technical(r)]
        if failed:
            raise Failed(f"rerun: technical failure, twice: {failed[0].error}")
        st["rerun_sets"].append(
            {
                "iteration": k,
                "runs": [{**self._entry(r), "result": r.result} for r in records],
            }
        )
        unstable = [r for r in records if not r.result.get("ok")]
        if unstable:
            first = unstable[0]
            failure = {"folder": self._rel(first.folder), "result": first.result}
            st["runs"][k - 1]["rerun_failed"] = failure
            self.runs[k - 1].result = first.result
            st["d4"] = None  # a new judgement
            self.p.log("rerun_unstable", iteration=k, folder=failure["folder"])
        self._save()

    # --------------------------------------------------------------- finish

    def _finish(self, result):
        """`summary.json`, then the outcome in `state.json`."""
        st = self.state
        n, stable, note = self._to_use(result), self._last_stable(), None
        if self.runs and self.runs[-1].stable is False and n is None:
            note = "no run was stable, so there is no itp to use"
        elif n is not None and n != stable:
            note = self._better(n, stable)
        elif n is not None and n != len(self.runs):
            note = (
                f"the last stable itp is iteration {n}'s, "
                f"{st['runs'][n - 1]['folder']}/{ITP}: use it (M48)"
            )
        if note:
            result = replace(result, message=f"{result.message}; {note}")
        summary = self._summary(result, n)
        _write(self.p.path / "summary.json", _dumps(summary))
        st["outcome"] = {
            "label": result.label,
            "message": result.message,
            "caveats": result.caveats,
            "notes": result.notes,
            "checks": [asdict(c) for c in result.checks],
        }
        self.p.log("outcome", label=result.label, message=result.message)
        st["stage"] = "done"
        self._save()

    def _summary(self, result, to_use=None):
        """
        What `summary.json` holds (plans/phase3-plan.md, "Not in Phase 3"):
        `itp` is the last run's, `itp_to_use` the one to use (U).
        """
        st, runs = self.state, self.runs
        itp = passing = use = None
        if st["runs"]:
            itp = f"{st['runs'][-1]['folder']}/{ITP}"
            good = [r for r in st["runs"] if r.get("passed")]
            if good and good[-1] is not st["runs"][-1]:
                passing = f"{good[-1]['folder']}/{ITP}"
        if to_use is not None:
            use = f"{st['runs'][to_use - 1]['folder']}/{ITP}"
        history = []
        for i, run in enumerate(runs):
            c3 = criteria(self.candidates, runs[: i + 1])[2]
            step = st["steps"][i] if i < len(st["steps"]) else {}
            history.append(
                {
                    "iteration": i + 1,
                    "folder": st["runs"][i]["folder"],
                    "status": st["runs"][i]["status"],
                    "stable": run.stable,
                    "rerun_failed": (st["runs"][i].get("rerun_failed") or {}).get(
                        "folder"
                    ),
                    "undone": run.undone,
                    "sasa_pct": run.sasa,
                    "overlap_mean_oc": run.overlap,
                    "c3": c3.status,
                    "c3_failing": c3.terms if c3.status == "fail" else [],
                    "made_by": step.get("point"),
                    "actions": len(step.get("actions", [])),
                }
            )
        events = self.p.journal()
        decisions = [e for e in events if e["event"] == "decision"]
        return {
            "label": result.label,
            "message": result.message,
            "caveats": result.caveats,
            "notes": result.notes,
            "checks": [asdict(c) for c in result.checks],
            "profile": self.p.info["profile"],
            "decider": self.decider.name,
            "iterations": len(st["runs"]),
            "itp": itp,
            "last_passing_itp": passing,
            "itp_to_use": use,
            "history": history,
            "reruns": [
                {
                    "iteration": s["iteration"],
                    "runs": [
                        {
                            "folder": r["folder"],
                            "status": r["status"],
                            "ok": r["result"].get("ok"),
                        }
                        for r in s["runs"]
                    ],
                }
                for s in st["rerun_sets"]
            ],
            "unfixable": self._unfixable(result),
            "objections": st["objections"],
            "decisions": len(decisions),
            "re_asks": sum(e["attempt"] > 1 for e in decisions),
            "model": _model_totals(decisions, st["deciders"]),
            "wall_s": round(st["wall_s"] + time.monotonic() - self._mark, 1),
        }

    def _to_use(self, result):
        """
        The iteration whose itp to use (U): the last one when the model is
        accepted, else as `itp_to_use` says; None if there is none.
        """
        if not self.runs:
            return None
        if result.label in ("accepted", "accepted_with_caveats"):
            return len(self.runs)
        return itp_to_use(self.candidates, self.runs)

    def _better(self, n, stable):
        """Why an earlier itp is used than the last stable one (U)."""
        found, last = self.runs[n - 1], self.runs[stable - 1]
        failing = [
            len(criteria(self.candidates, self.runs[:k])[2].terms) for k in (n, stable)
        ]
        terms = "failing term" if failing[0] == 1 else "failing terms"
        return (
            f"iteration {n}'s itp, {self.state['runs'][n - 1]['folder']}/{ITP}, is "
            f"clearly better than the last stable one (iteration {stable}): "
            f"{failing[0]} {terms} against {failing[1]}, mean overlap "
            f"{found.overlap:.3f} against {last.overlap:.3f}, SASA {found.sasa:.1f} % "
            f"against {last.sasa:.1f} % of AA; use it (U)"
        )

    def _last_stable(self):
        """
        The newest iteration whose itp ran without a crash or LINCS warnings,
        in its own run and its reruns; None if there is none.
        """
        stable = [n for n, run in enumerate(self.runs, 1) if run.stable]
        return stable[-1] if stable else None

    def _unfixable(self, result):
        """
        For a run that ends not_acceptable: each term still failing C3 in the
        last kept run, with why the rules didn't act on it and on each of its
        alternatives (S11).
        """
        if result.label != "not_acceptable" or not self.runs:
            return []
        k = len(self.runs)
        stage = max(k + 1, BORDERLINE_FROM)
        policy = Policy(self.candidates, self.start, self.runs, stage)
        # The rules' reasons, not the iteration limit (S10): the label says that.
        policy.iteration = min(policy.iteration, MAX_ITERATIONS)
        c3 = criteria(self.candidates, policy.kept)[2]
        if c3.status != "fail":
            return []
        found = []
        for name in c3.terms:
            c = self.candidates.find(name.split("-"))
            found.append(
                {
                    "term": name,
                    "own": rejection(policy, c),
                    "alternatives": rejections(policy, c),
                }
            )
        return found


# ------------------------------------------------------------------ helpers


def _target(candidate):
    target = {"id": candidate.id, "beads": list(candidate.beads)}
    if "alternative" in candidate.tags:
        target["alternative"] = True  # measured for S11 (M47)
    return target


def _batches(targets):
    """
    Targets in batches that `Candidates.add` takes in the given order: it
    adds pairs, then angles, then dihedrals, so a batch ends where a shorter
    target follows a longer one.
    """
    batches, last = [], 5
    for beads in targets:
        if len(beads) < last:
            batches.append([])
        batches[-1].append(beads)
        last = len(beads)
    return batches


def _technical(record):
    return record is None or record.status == "technical"


def _step_kind(action):
    """The kind of fix an action is, for the step's marks (N)."""
    if action in ("shift_ref", "scale_k"):
        return "refinement"
    if action == "set_type10":
        return "repair"
    if action == "remove_term":
        return "removal"
    return "addition"


def _on_failing(policy, done):
    """
    Whether a D3 step acts on a term failing C3 in the last kept run, or on
    one of its S11 alternatives; None if nothing fails (N, P13).
    """
    found = policy.candidates
    c3 = criteria(found, policy.kept)[2] if policy.kept else None
    if c3 is None or c3.status != "fail":
        return None
    failing = [found.find(name.split("-")) for name in c3.terms]
    ids = {c.id for c in failing if c is not None}
    ids |= {a.id for c in failing if c is not None for a in alternatives(found, c)}
    return any(a.target in ids for a in done)


def _model_totals(decisions, deciders):
    """A model's calls, tokens and time over the run (S); None without a model."""
    calls = [e["model"] for e in decisions if e.get("model")]
    if not calls:
        return None
    models = sorted({d["model"] for d in deciders if d.get("model")})
    return {
        "models": models,
        "requests": sum(c["attempts"] for c in calls),
        "prompt_tokens": sum(c["prompt_tokens"] for c in calls),
        "completion_tokens": sum(c["completion_tokens"] for c in calls),
        "latency_s": round(sum(c["latency_s"] for c in calls), 1),
        "wait_s": round(sum(c["wait_s"] for c in calls), 1),
    }


def _thinking(call):
    """
    A model call's thinking as plain text, for a person to read: on a re-ask,
    code's reasons first; then each reply's thinking and its answer.
    """
    record = call["record"]
    head = f"{record['model']}: {call['point']} at iteration {call['iteration']}"
    lines = [head + (", the last question (M50)" if call.get("nothing_left") else "")]
    if call.get("prior"):
        lines += [
            "",
            "=== asked again; code's reasons",
            call["prior"][-1]["content"].strip(),
        ]
    replies = list(zip(record["thinking"], record["raw"], strict=True))
    for i, (thinking, raw) in enumerate(replies, 1):
        lines += ["", f"=== reply {i} of {len(replies)}: thinking"]
        lines += [
            thinking.strip() or "(none returned)",
            "",
            "=== its answer",
            raw.strip(),
        ]
    return "\n".join(lines) + "\n"
