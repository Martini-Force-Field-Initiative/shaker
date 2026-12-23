"""
Is a proposed step allowed by the rules?

A step is the list of actions for the next iteration. It is checked in two
passes: each action on its own (is it the right stage, is there evidence from
the runs so far), then the topology they give together (constraints per bead,
no dihedral without its angles, ...). If anything fails, the whole step is
rejected and nothing is applied; each finding names the rule, the terms and
the reason, so that the model can correct its answer.

Rule IDs (R.., S.., X..) are the rows of plans/rule-classification.md.
"""

import math
from collections import Counter
from dataclasses import dataclass, field
from functools import cached_property
from itertools import combinations, pairwise

from .build import ACTIONS, ADDED, ANGLE_CAP, Action, apply_step
from .tags import is_off, reproduced
from .topology import Topology

MAX_ITERATIONS = 10  # S10
MAX_CONSTRAINTS = 4  # R11, per bead
BORDERLINE_FROM = 4  # R24, the first iteration with borderline torsions
MAX_ALTERNATIVES = 3  # S11
NO_EFFECT_OC = 0.02  # S16: a refinement that moved the term's OC less had no effect

# What each action can act on.
_TARGETS = {
    "add_bond": "pair",
    "add_1_3_bond": "pair",
    "add_exclusion": "pair",
    "add_angle": "angle",
    "add_proper": "dihedral",
    "add_improper": "dihedral",
}


@dataclass
class Run:
    """
    One finished iteration: the topology it ran and what `iteration_history`
    stored for it. None wherever nothing was stored.

    comparison : `compare_bonded` against AA for all candidates ("terms").
    result : `runSim`'s result ("run"): ok and the stages.
    sasa : SASA as % of AA ("sasa_pct").
    overlap : mean OC of the overlap matrix ("overlap_mean_oc").
    undone : the iteration the orchestrator went back to past this run, after
        an unstable run that no repair fixed (M48); None for a kept run. An
        undone run isn't part of the history the rules read, and the model
        doesn't get all the changes of its itp again.
    """

    topology: Topology
    comparison: list | None = None
    result: dict | None = None
    sasa: float | None = None
    overlap: float | None = None
    undone: int | None = None

    @classmethod
    def from_history(cls, topology, entry):
        """From one entry of `iteration_history` and the topology it ran."""
        return cls(
            topology,
            entry.get("terms"),
            entry.get("run"),
            entry.get("sasa_pct"),
            entry.get("overlap_mean_oc"),
        )

    @property
    def stable(self):
        """No crash, no LINCS warnings, every stage finished; None if unknown."""
        return None if self.result is None else bool(self.result["ok"])


@dataclass
class Finding:
    """
    A rule that a step breaks, or a warning about it. `rule` is "invalid" when
    the request itself makes no sense, e.g. an unknown ID.
    """

    rule: str
    terms: list
    message: str

    def __str__(self):
        return f"{self.rule} {', '.join(self.terms)}: {self.message}"


@dataclass
class Verdict:
    """`topology` is what the step gives; None if it is rejected."""

    topology: Topology | None = None
    errors: list[Finding] = field(default_factory=list)
    warnings: list[Finding] = field(default_factory=list)

    @property
    def ok(self):
        return not self.errors


def _name(beads):
    return "-".join(beads)


def _comparable(old, term):
    """Whether two versions of a term have values to compare (same kind and type)."""
    return (
        old is not None
        and term is not None
        and (old.kind, old.funct) == (term.kind, term.funct)
    )


def _direction(old, term, value):
    """1 or -1 if the term's "ref" or "k" went up or down, else 0."""
    if not _comparable(old, term):
        return 0
    before, after = getattr(old, value), getattr(term, value)
    if before is None or after is None:
        return 0
    change = after - before
    if value == "ref" and term.kind in ("proper", "improper"):
        change = (change + 180) % 360 - 180
    return (change > 0) - (change < 0)


def _term_changes(before, after, beads):
    """
    What going from one topology to another did on these beads, as a set:
    ("added",), ("removed",), ("made", kind, funct) when the term changed type,
    ("ref" or "k", 1 or -1) for a value moved up or down, ("excluded",).
    """
    old, term = before.find(beads), after.find(beads)
    changes = set()
    if old is None and term is not None:
        changes.add(("added",))
    elif old is not None and term is None:
        changes.add(("removed",))
    elif old is not None and not _comparable(old, term):
        changes.add(("made", term.kind, term.funct))
    elif old is not None:
        changes |= {(v, d) for v in ("ref", "k") if (d := _direction(old, term, v))}
    if len(beads) == 2 and after.is_excluded(*beads) and not before.is_excluded(*beads):
        changes.add(("excluded",))
    return changes


def _changes(candidates, before, after):
    """(ID, `_term_changes`) of every candidate that changed."""
    found = [(c.id, _term_changes(before, after, c.beads)) for c in candidates]
    return [(id, changes) for id, changes in found if changes]


def _said(change, name=None):
    """A change of `_term_changes`, in words, on "it" or on the term `name`."""
    what, it, its = change[0], name or "it", f"the {{}} of {name}" if name else "its {}"
    if what in ("added", "removed"):
        return f"{what} {it}"
    if what == "excluded":
        return f"excluded {name}" if name else "excluded the pair"
    if what == "made":
        kind, funct = change[1:]
        return f"made {it} " + (
            "a constraint" if kind == "constraint" else f"type {funct}"
        )
    way = "raised" if change[1] > 0 else "lowered"
    return f"{way} " + its.format("reference" if what == "ref" else "k")


class Policy:
    """
    The checks for the next iteration of one molecule.

    Parameters
    ----------
    candidates : Candidates
    start : Topology
        The topology before any action: the beads, plus the rigid units and
        divide-and-conquer links that are built in full in iteration 1.
    runs : list of Run, optional
        The iterations done so far, in order. The undone ones count towards
        the limit (S10), but the step starts from the last kept run, and the
        rules read only the kept runs (M48).
    stage : int, optional
        Whose rules apply to what enters the topology (R05, R24, R28, R32,
        R02, S06, S07): the iteration's own by default. When nothing is left
        to do at an iteration's stage, the next stage's changes are allowed at
        once (M44): at iteration 2 those of iteration 3, at iteration 3 the
        borderline torsions of iteration 4. Never an earlier stage.

    Examples
    --------
    >>> policy = Policy(candidates, start, runs)
    >>> verdict = policy.check([Action("add_angle", "A01", "stiff in AA")])
    >>> verdict.topology if verdict.ok else [str(e) for e in verdict.errors]
    """

    def __init__(self, candidates, start, runs=(), stage=None):
        self.candidates = candidates
        self.runs = list(runs)
        self.iteration = len(self.runs) + 1
        self.stage = self.iteration if stage is None else stage
        if self.stage < self.iteration:
            raise ValueError(
                f"iteration {self.iteration} can't take the rules of stage {self.stage}"
            )
        self.kept = [run for run in self.runs if run.undone is None]
        self.topology = self.kept[-1].topology if self.kept else start
        self.comparison = self.kept[-1].comparison if self.kept else None

    @property
    def repairing(self):
        """Whether the step repairs an unstable run (G): the last kept one."""
        return bool(self.kept) and self.kept[-1].stable is False

    def _history(self):
        """(iteration, run) of each kept run, in order."""
        return [(n, run) for n, run in enumerate(self.runs, 1) if run.undone is None]

    def check(self, actions):
        """The `Verdict` on a step, a list of `Action`."""
        return self._check(actions, whole_step=True)

    def allowed(self, id):
        """
        The actions that would pass on this candidate, each on its own and with
        a reason.
        """
        candidate = self.candidates[id]
        return [
            name
            for name in ACTIONS
            if _TARGETS.get(name, candidate.kind) == candidate.kind
            and self._check([Action(name, id, "?")], whole_step=False).ok
        ]

    def _check(self, actions, whole_step):
        verdict = Verdict()
        if self.iteration > MAX_ITERATIONS:
            message = f"the limit is {MAX_ITERATIONS} iterations"
            verdict.errors.append(Finding("S10", [], message))
            return verdict

        removed = {a.target for a in actions if a.action == "remove_term"}
        for a in actions:
            verdict.errors += self._action(a, removed)
        asked = Counter(
            ("a new term" if a.action in ADDED else a.action, a.target) for a in actions
        )
        verdict.errors += [
            Finding("invalid", [id], f"{what} is asked for {n} times")
            for (what, id), n in asked.items()
            if n > 1
        ]
        if whole_step and self.stage == 2 and not verdict.errors:
            errors, verdict.warnings = self._iteration2(actions)
            verdict.errors += errors
        if verdict.errors:
            return verdict

        new = apply_step(
            actions,
            self.candidates,
            self.topology,
            self.comparison,
            self.iteration,
            self.stage,
        )
        verdict.errors += self._without_effect(actions, new)
        verdict.errors += self._back_and_forth(actions, new)
        verdict.errors += self._undone(actions, new)
        before = self._topology(self.topology)
        for finding in self._topology(new):
            # A step isn't blamed for what was there before it.
            old = finding in before
            (verdict.warnings if old else verdict.errors).append(finding)
        if whole_step or self.runs:
            verdict.errors += _split_findings(new)
        verdict.warnings += self._not_needed(actions)
        if verdict.ok:
            verdict.topology = new
        return verdict

    # -------------------------------------------------- each action on its own

    def _action(self, action, removed):
        """The findings on one action, before applying anything."""
        name, id = action.action, action.target
        if name not in ACTIONS:
            return [Finding("invalid", [id], f"unknown action {name!r}")]
        try:
            candidate = self.candidates[id]
        except KeyError:
            return [Finding("invalid", [id], "there is no candidate with this ID")]
        wanted = _TARGETS.get(name, candidate.kind)
        if candidate.kind != wanted:
            message = f"{name} is for {wanted}s, not for {candidate.kind}s"
            return [Finding("invalid", [candidate.name], message)]

        term = self.topology.find(candidate.beads)
        if name in ADDED:
            if term is not None and id not in removed:
                found = [("invalid", "there is already a term")]
            else:
                found = self._stage(name, candidate)
                found += self._removed_before(candidate)
                found += getattr(self, f"_{name}")(candidate, action)
        elif name == "add_exclusion":
            found = self._add_exclusion(candidate, action, removed)
        elif term is None:
            found = [("invalid", "there is no such term in the topology")]
        elif name != "remove_term" and id in removed:
            found = [("invalid", "the same step removes this term")]
        else:
            found = self._unit_term(name, term)
            found += getattr(self, f"_{name}")(candidate, term, removed)
        return [Finding(rule, [candidate.name], message) for rule, message in found]

    def _record(self, candidate, run=None):
        """The candidate's line of the last comparison, or of another run's."""
        comparison = self.comparison if run is None else run.comparison
        name = candidate.name
        return next((r for r in comparison or () if r["term"] == name), None)

    def _missed(self, candidate, run=None):
        """Whether the last run, or another, clearly misses this candidate."""
        record = self._record(candidate, run)
        return record is not None and is_off(record)

    def _stage(self, name, candidate):
        """Which terms can enter at this stage (R05, R20, R28, R32)."""
        found = []
        if self.stage == 1 and name != "add_bond":
            found.append(("R05", "iteration 1 has only bonds and constraints"))
        if self.stage == 2 and name != "add_angle":
            found.append(("R05", "iteration 2 only adds the first angles"))
        if self.stage < 3 and "skip_bead" in candidate.tags:
            found.append(("R28", "skip-bead terms only from iteration 3 on"))
        if self.stage < 3 and "multimodal" in candidate.tags:
            found.append(("R32", "multimodal terms only from iteration 3 on"))
        if self.topology.is_inside_unit(candidate.beads):
            message = "all its beads are in a rigid unit, whose frame fixes them"
            found.append(("X05", message))
        return found

    def _add_bond(self, candidate, action):
        if self.stage == 1 and self.candidates.never_interact(*candidate.beads):
            message = "iteration 1 joins the two fragments only through their dummies"
            return [("X08", message)]
        if candidate.link is None:
            message = "not neighbouring beads; that needs add_1_3_bond and its evidence"
            return [("R19", message)]
        return []

    def _add_angle(self, candidate, action):
        if self.stage != 2 or {"skip_bead", "multimodal"} & set(candidate.tags):
            return []  # `_stage` judges those
        if self.comparison is None:
            return [("R05", "iteration 1 gave no comparison to choose angles from")]
        if candidate.id in self._iteration2_set:
            return []
        message = (
            "not in the iteration-2 set: neither stiff and missed by the CG run, "
            "nor across a close pair that the run distorts"
        )
        return [("R05", message)]

    def _add_proper(self, candidate, action):
        found = []
        if "flat" in candidate.tags:
            found.append(("R24", "flat torsion: no clear minima in AA"))
        elif "borderline" in candidate.tags:
            if self.stage < BORDERLINE_FROM:
                message = (
                    f"borderline torsion: only from iteration {BORDERLINE_FROM}, or "
                    f"{BORDERLINE_FROM - 1} when nothing else is left (M44)"
                )
                found.append(("R24", message))
            elif not action.reason.strip():
                found.append(("R24", "a borderline torsion needs a reason"))
        return found + self._skip_dihedral(candidate)

    def _add_improper(self, candidate, action):
        return self._skip_dihedral(candidate)

    def _skip_dihedral(self, candidate):
        """A skip-bead dihedral needs both its angles below 140° (R31)."""
        if "skip_bead" not in candidate.tags:
            return []
        found = []
        for beads in (candidate.beads[:3], candidate.beads[1:]):
            angle = self.candidates.find(beads)
            if angle is None:
                found.append(("R31", f"measure its angle {_name(beads)} in AA first"))
            elif "reaches_140" in angle.tags:
                message = f"skip-bead dihedral whose angle {angle.name} reaches 140°"
                found.append(("R31", message))
        return found

    def _add_1_3_bond(self, candidate, action):
        """
        Only if no angle can hold the pair (R19): an earlier run had the angle
        and the pair was still off, or that angle's k was capped. The sides of
        a ring triangle are neighbouring beads, so they come as `add_bond`.
        """
        if candidate.link is not None:
            return [("R19", "neighbouring beads; use add_bond")]
        if self._was_capped(candidate) or (
            self._was_tried(candidate, "angle") and self._missed(candidate)
        ):
            return []
        message = (
            "only after a run in which the angle spanning this pair didn't hold it, "
            "or if that angle's k was capped"
        )
        return [("R19", message)]

    def _add_exclusion(self, candidate, action, removed):
        """The last resort: an angle and a 1-3 bond were tried and failed (R02)."""
        found = []
        if self.topology.is_excluded(*candidate.beads):
            found.append(("invalid", "there is already an exclusion"))
        if self.topology.find(candidate.beads) and candidate.id not in removed:
            found.append(("R02", "bonded beads are excluded already"))
        if self.stage < 3:
            found.append(("R02", "exclusions only from iteration 3 on"))
        missing = [
            what
            for kind, what in (("angle", "an angle"), ("bond", "a 1-3 bond"))
            if not self._was_tried(candidate, kind)
        ]
        if missing:
            message = f"{' and '.join(missing)} must be tried for this pair first"
            found.append(("R02", message))
        elif not self._missed(candidate):
            found.append(("R02", "the last run doesn't show this pair off"))
        if not action.reason.strip():
            found.append(("R02", "an exclusion needs a reason"))
        return found

    def _holds(self, topology, candidate, kind):
        """The terms that hold a pair: on it, or the angles between its beads."""
        if kind == "bond":
            term = topology.find(candidate.beads)
            return [term] if term else []
        pair = set(candidate.beads)
        return [
            t
            for t in topology.terms
            if t.kind == "angle" and {t.beads[0], t.beads[2]} == pair
        ]

    def _was_tried(self, candidate, kind):
        """Whether a run had such a term and the pair was still ✗ or `mean-off`."""
        return any(
            self._holds(run.topology, candidate, kind) and self._missed(candidate, run)
            for run in self.kept
        )

    def _was_capped(self, candidate):
        return any(
            term.capped_from is not None
            for run in self.kept
            for term in self._holds(run.topology, candidate, "angle")
        )

    def _unit_term(self, name, term):
        """What holds a rigid unit isn't touched; its improper can be refined (X05)."""
        if not self.topology.is_inside_unit(term.beads):
            return []
        if term.kind == "improper" and name in ("shift_ref", "scale_k"):
            return []
        return [("X05", "part of a rigid unit, which doesn't change any more")]

    def _remove_term(self, candidate, term, removed):
        return []  # what still needs the term shows in the resulting topology

    def _shift_ref(self, candidate, term, removed):
        if term.kind == "proper":
            return [("R35", "a proper dihedral has no single reference to shift")]
        if "multimodal" in candidate.tags:
            return [("R32", "the mean of a multimodal term isn't a target")]
        record = self._record(candidate)
        if record is None:
            return [("R35", "the last run has no comparison for it")]
        if not record["mean_off"]:
            return [("R35", "only for a term whose CG mean is off (mean-off)")]
        return self._no_effect(candidate)

    def _scale_k(self, candidate, term, removed):
        if term.k is None:
            return [("R36", f"a {term.kind} has no single k to scale")]
        if self._record(candidate) is None:
            return [("R36", "the last run has no comparison for it")]
        return self._no_effect(candidate)

    def _no_effect(self, candidate):
        """
        A term whose last two refinements each moved its OC by less than 0.02
        isn't refined again (S16): something else holds it.
        """
        last = self._refinements(candidate)[-2:]
        # to the 3 decimals the message gives, so that it never reads "0.020 < 0.02"
        if len(last) < 2 or any(
            g is None or round(abs(g), 3) >= NO_EFFECT_OC for _, g in last
        ):
            return []
        (n, x), (m, y) = last
        message = (
            f"its refinements in iterations {n} and {m} moved its OC by {x:+.3f} and "
            f"{y:+.3f}, less than {NO_EFFECT_OC} each; something else holds it"
        )
        return [("S16", message)]

    def _refinements(self, candidate):
        """
        (iteration, change in OC) for each run whose topology changed the
        term's reference or k, since it last got its values from AA; the change
        is None when either run has no OC for it.
        """
        found = []
        for (_, before), (n, after) in pairwise(self._history()):
            old = before.topology.find(candidate.beads)
            term = after.topology.find(candidate.beads)
            if not _comparable(old, term):
                found = []
            elif (old.ref, old.k) != (term.ref, term.k):
                ocs = [self._oc(candidate, run) for run in (before, after)]
                found.append((n, None if None in ocs else ocs[1] - ocs[0]))
        return found

    def _oc(self, candidate, run):
        record = self._record(candidate, run)
        oc = None if record is None else record.get("oc")
        return oc if oc is not None and math.isfinite(oc) else None

    def _set_type10(self, candidate, term, removed):
        """Only a repair: code sets the type that the AA data call for (R16)."""
        if term.kind != "angle" or term.funct == 10:
            return [("R16", "not a type-1 angle")]
        through = [
            t
            for t in self.topology.dihedrals_through(term.beads)
            if self.candidates.find(t.beads).id not in removed
        ]
        if not through:
            return [("R16", "no dihedral runs through it, so type 1 is fine")]
        if not self.repairing:
            message = "only to repair a run that crashed or had LINCS warnings"
            return [("R16", message)]
        return []

    # ------------------------------------------------------- the step as a whole

    @property
    def _iteration2_set(self):
        return self.candidates.iteration2(self.comparison, self.topology)

    def _iteration2(self, actions):
        """
        The iteration-2 set is binding (S07, S15): all of it goes in, but only
        one of the angles that fix the same geometry (R20), by preference the
        one R21 gives.
        """
        if self.comparison is None:
            return [], []
        errors, warnings, c = [], [], self.candidates
        added = [c[a.target] for a in actions if a.action == "add_angle"]
        for x, y in combinations(added, 2):
            if c.same_dof(x, y):
                message = (
                    "they fix the same geometry, and a second angle waits for "
                    f"iteration 3; keep {c.preferred(x, y).name}"
                )
                errors.append(Finding("R20", [x.name, y.name], message))
        for id, why in self._iteration2_set.items():
            left_out = c[id]
            if left_out in added:
                continue
            instead = [x for x in added if c.same_dof(x, left_out)]
            if not instead:
                message = f"has to be added in iteration 2 ({', '.join(why)})"
                errors.append(Finding("S07", [left_out.name], message))
            elif all(c.preferred(x, left_out) is left_out for x in instead):
                message = f"preferred over {instead[0].name} for the same geometry"
                warnings.append(Finding("R21", [left_out.name], message))
        return errors, warnings

    def _without_effect(self, actions, new):
        """Corrections that would leave the term as it is, or get lost."""
        found = []
        for a in actions:
            if a.action not in ("shift_ref", "scale_k"):
                continue
            c = self.candidates[a.target]
            old, term = self.topology.find(c.beads), new.find(c.beads)
            rule = "R35" if a.action == "shift_ref" else "R36"
            if term.funct != old.funct:
                message = (
                    f"{self._switched_by(c, new)}the same step makes it type "
                    f"{term.funct} and estimates it again from AA; correct it after the "
                    "next run"
                )
                found.append(Finding(rule, [c.name], message))
            elif a.action == "shift_ref" and term.ref == old.ref:
                message = "changes nothing: its reference is at the limit"
                found.append(Finding(rule, [c.name], message))
            elif a.action == "scale_k" and term.k == old.k:
                rule, why = "R36", "its width is right"
                if term.capped_from is not None:
                    rule, why = "R17", "its k is at the cap"
                found.append(Finding(rule, [c.name], f"changes nothing: {why}"))
        return found

    def _switched_by(self, angle, new):
        """The dihedrals this step adds or removes that switch the angle's type."""

        def through(topology):
            found = topology.dihedrals_through(angle.beads)
            return sorted(self.candidates.find(t.beads).id for t in found)

        before, after = through(self.topology), through(new)
        if before and not after:
            return f"removing {', '.join(before)} leaves no dihedral through it, so "
        if after and not before:
            return f"adding {', '.join(after)} runs a dihedral through it, so "
        return ""

    def _back_and_forth(self, actions, new):
        """
        A term's reference or k may change direction once (S16): the correction
        that would take it back a second time is refused.
        """
        found = []
        for a in actions:
            if a.action not in ("shift_ref", "scale_k"):
                continue
            c = self.candidates[a.target]
            value = "ref" if a.action == "shift_ref" else "k"
            step = _direction(self.topology.find(c.beads), new.find(c.beads), value)
            moves = [m for m in (*self._moves(c.beads, value), step) if m]
            if sum(x != y for x, y in pairwise(moves)) >= 2:
                what = "reference" if value == "ref" else "k"
                message = (
                    f"its {what} has gone one way and back already; moving it "
                    "back again would make it oscillate"
                )
                found.append(Finding("S16", [c.name], message))
        return found

    def _moves(self, beads, value):
        """
        The directions in which the runs so far moved a term's "ref" or "k",
        since it last got its values from AA (added, or estimated again when
        its type changed).
        """
        moves, topologies = [], [run.topology for run in self.kept]
        for before, after in pairwise(topologies):
            old, term = before.find(beads), after.find(beads)
            if _comparable(old, term):
                moves.append(_direction(old, term, value))
            else:
                moves = []
        return moves

    def _removed_before(self, candidate):
        """A term that an earlier step removed isn't added again (S16)."""
        for (_, before), (n, after) in pairwise(self._history()):
            if (
                before.topology.find(candidate.beads) is not None
                and after.topology.find(candidate.beads) is None
            ):
                message = f"removed in iteration {n}; adding it again would oscillate"
                return [("S16", message)]
        return []

    def _undone(self, actions, new):
        """
        The model doesn't get every change of an itp that the orchestrator
        went back past again (M48), counted from the itp it went back to: a
        term added or removed, a reference or k moved the same way (by any
        step), a term made type 10 or a constraint. When that itp had a single
        change, the change isn't made again; when it had several, they come
        back one at a time (M63), and not all of them together.
        """
        found, rebuilt, back = [], [], set()
        targets = {a.target for a in actions}
        for n, to, base, changes in self._attempts:
            if not changes:
                continue
            beads = {id: self.candidates[id].beads for id, _ in changes}

            def there(topology, base=base, changes=changes, beads=beads):
                made = {id: _term_changes(base, topology, b) for id, b in beads.items()}
                return {(id, change) for id, change in changes if change in made[id]}

            before, after = there(self.topology), there(new)
            # Not a type that code switches itself, on a term no action is on (R40).
            back |= {(id, change) for id, change in after - before if id in targets}
            if before == changes or after != changes:
                continue  # a step isn't blamed for what was there before it
            names = [
                self.candidates[id].name
                for id, b in beads.items()
                if _term_changes(self.topology, new, b)
            ] or [self.candidates[id].name for id in beads]
            if len(changes) == 1:
                [(_, change)] = changes
                message = (
                    f"iteration {n} {_said(change)}, and its run was unstable; the "
                    f"run went back to iteration {to}'s itp, and the change isn't "
                    "made again (M48)"
                )
                found.append(Finding("S16", sorted(set(names)), message))
            else:
                message = (
                    f"with this step the topology would have every change of iteration "
                    f"{n}'s itp again ({self._listed(changes)}), whose run was unstable; "
                    f"the run went back to iteration {to}'s itp. Some of these changes "
                    "can come back, not all of them together (M48)"
                )
                rebuilt.append(Finding("S16", sorted(set(names)), message))
        # The terms removed to make room for one that comes back go with it.
        several = {b for b in back if b[1] != ("removed",)} or back
        if len(several) > 1:
            message = (
                f"this step brings back {len(several)} changes of runs that were "
                f"unstable and undone ({self._listed(several)}). They come back one at "
                "a time, so that the runs show which one is unstable: keep one (M48)"
            )
            names = {self.candidates[id].name for id, _ in several}
            return [*found, Finding("S16", sorted(names), message)]
        return found + rebuilt

    def _listed(self, changes):
        """Changes of `_attempts`, in words."""
        return ", ".join(
            _said(change, self.candidates[id].name)
            for id, change in sorted(changes, key=str)
        )

    @cached_property
    def _attempts(self):
        """
        (iteration, iteration gone back to, its topology, changes) of each run
        gone back past; the changes are those of its itp from the one gone back
        to, as {(ID, change of `_term_changes`)}.
        """
        found = []
        for n, run in enumerate(self.runs, 1):
            if run.undone is not None:
                base = self.runs[run.undone - 1].topology
                changes = {
                    (id, change)
                    for id, made in _changes(self.candidates, base, run.topology)
                    for change in made
                }
                found.append((n, run.undone, base, changes))
        return found

    def _not_needed(self, actions):
        """Terms that the CG run already reproduces without help (S06)."""
        if self.stage < 3:
            return []
        added = [self.candidates[a.target] for a in actions if a.action in ADDED]
        return [
            Finding("S06", [c.name], "the CG run already reproduces it without a term")
            for c in added
            if (record := self._record(c)) is not None and reproduced(record)
        ]

    # ----------------------------------------------------- the resulting topology

    def _topology(self, topology):
        """The findings on a topology, however it came about."""
        return [
            *_constraint_findings(topology),
            *self._angle_findings(topology),
            *self._dihedral_findings(topology),
            *_unit_findings(topology),
        ]

    def _angle_findings(self, topology):
        found = []
        angles = [t for t in topology.terms if t.kind == "angle"]
        for t in angles:
            name = _name(t.beads)
            if topology.is_constraint_triangle(t.beads):
                message = "angle inside a constraint triangle, which already fixes it"
                found.append(Finding("R18", [name], message))
            if t.k > ANGLE_CAP:
                message = f"k {t.k:.1f} is above the cap of {ANGLE_CAP:.0f}"
                found.append(Finding("R17", [name], message))
            candidate = self.candidates.find(t.beads)
            if candidate is None or "skip_bead" not in candidate.tags:
                continue
            chain = [
                c
                for c in self.candidates.spanned(candidate)
                if topology.find(c.beads) is not None
            ]
            if chain:
                angles = "angle" if len(chain) == 1 else "angles"
                message = (
                    f"the skip-bead angle {candidate.id} spans the chain {angles} "
                    f"{', '.join(c.id for c in chain)} (the same geometry): keep the "
                    f"skip-bead angle or the chain {angles}, not both"
                )
                terms = [name, *(c.name for c in chain)]
                found.append(Finding("R30", terms, message))
        return found

    def _dihedral_findings(self, topology):
        found = []
        for t in topology.terms:
            if len(t.beads) != 4:
                continue
            for beads in (t.beads[:3], t.beads[1:]):
                angle, terms = topology.find(beads), [_name(t.beads), _name(beads)]
                if angle is None:
                    if topology.find((beads[0], beads[2])) is None:
                        message = (
                            "a dihedral needs both its angles, or a 1-3 bond in "
                            f"place of one; {terms[1]} is missing"
                        )
                        found.append(Finding("R22", terms, message))
                elif angle.funct == 1:
                    candidate = self.candidates.find(beads)
                    if candidate and "reaches_140" in candidate.tags:
                        message = "this angle reaches 140° and has to be type 10"
                        found.append(Finding("R16", terms, message))
        return found

    # ------------------------------------------------------------ before stopping

    def unfixable(self, id, rejected):
        """
        What is missing before a failing term can be called unfixable (S11):
        up to 3 other coordinates for the same degree of freedom, measured,
        each with the reason it was rejected.

        rejected : dict
            ``{"A-B-C": reason}`` of the alternatives already looked at.
        """
        found = []
        others = self.candidates.alternatives(self.candidates[id])
        for beads in others[:MAX_ALTERNATIVES]:
            names = _name(beads), _name(beads[::-1])
            if self.candidates.find(beads) is None:
                found.append(Finding("S11", [names[0]], "measure this alternative"))
            elif not any(rejected.get(n, "").strip() for n in names):
                message = "say why this alternative was rejected"
                found.append(Finding("S11", [names[0]], message))
        return found


def _constraint_findings(topology):
    """Constraints per bead (R11), doubly fixed geometry (R10), sites (X04)."""
    found = []
    constraints = [t.beads for t in topology.terms if t.kind == "constraint"]
    count = Counter(bead for beads in constraints for bead in beads)
    for bead, n in count.items():
        if n > MAX_CONSTRAINTS:
            message = f"{n} constraints on this bead; the maximum is {MAX_CONSTRAINTS}"
            found.append(Finding("R11", [bead], message))
    # n beads can have at most 3n - 6 constraints. With at most 4 per bead there
    # are at most 2n, so only five beads that are all joined can break this.
    joined = {frozenset(beads) for beads in constraints}
    full = [bead for bead, n in count.items() if n >= MAX_CONSTRAINTS]
    for five in combinations(full, 5):
        if all(frozenset(pair) in joined for pair in combinations(five, 2)):
            message = "10 constraints between 5 beads fix the same geometry twice"
            found.append(Finding("R10", list(five), message))
    sites = {s.bead for s in topology.sites}
    for beads in constraints:
        if sites & set(beads):
            message = "a virtual site can't be constrained"
            found.append(Finding("X04", [_name(beads)], message))
    return found


def _split_findings(topology):
    """Pieces that no bond, constraint or virtual site joins to the rest (R41)."""
    joined = [t.beads for t in topology.terms if len(t.beads) == 2]
    joined += [(s.bead, *s.frame) for s in topology.sites]
    pieces = []
    for beads in [*joined, *((bead,) for bead in topology.beads)]:
        touched = [p for p in pieces if p & set(beads)]
        pieces = [p for p in pieces if p not in touched]
        pieces.append(set(beads).union(*touched))
    pieces.sort(key=len)
    message = "no bond, constraint or virtual site joins it to the rest of the molecule"
    return [
        Finding("R41", [b for b in topology.beads if b in piece], message)
        for piece in pieces[:-1]
    ]


def _unit_findings(topology):
    """Inside a rigid unit there are only its frame's own terms (X05)."""
    found = []
    for t in topology.terms:
        for unit in topology.units:
            if set(t.beads) <= set(unit["beads"]) and not (
                t.kind in ("constraint", "improper")
                and set(t.beads) <= set(unit["frame"])
            ):
                message = "only the frame's own terms can be inside a rigid unit"
                found.append(Finding("X05", [_name(t.beads)], message))
    return found


def check_frame(frame, frames):
    """
    Whether a rigid unit can be built on this frame (X02), one of the
    `vsite_frames` list: a triangle only if no hinge is buildable, and a hinge
    whose triangles share a side only if none shares a diagonal.
    """
    terms = [_name(frame["frame"])]
    if not frame["buildable"]:
        return [Finding("X02", terms, f"not buildable: {frame['problem']}")]
    hinges = [f for f in frames if f["buildable"] and f["kind"] == "hinge"]
    if frame["kind"] == "triangle" and hinges:
        message = f"a hinge is buildable: {_name(hinges[0]['frame'])}"
        return [Finding("X02", terms, message)]
    diagonal = [f for f in hinges if f["diagonal"]]
    if frame["kind"] == "hinge" and not frame["diagonal"] and diagonal:
        message = f"a diagonal hinge is buildable: {_name(diagonal[0]['frame'])}"
        return [Finding("X02", terms, message)]
    return []
