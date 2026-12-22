"""
Who decides at D1–D4, and what an answer looks like (plans/phase3-plan.md,
"RulesDecider").

A decider gets a `Question` and answers with plain data in the Phase 0 output
schemas (evals/phase0/scenarios.py), so that the rules and, in Phase 4, a
language model fit the same interface:

- D1 bonds and D2 angles: one decision per candidate,
  ``{"decisions": [{"id", "include", "reason"}]}``; D2 may add objections.
- D3 fixes: ``{"diagnosis", "actions": [{"action", "target", "reason"}]}``,
  and ``"objection_resolutions"`` when objections are open.
- D4 stop or go on: ``{"decision", "rationale", "focus"}``.

A decider never changes the topology: `actions` turns an answer into
`Action`s, which the policy checks before anything is applied.

- `RulesDecider`: the skill's rules applied without judgement, the baseline
  that Phase 4's language model has to match or beat.
- `ReplayDecider`: answers given earlier, in order, for tests and to replay a
  journal.

Rule IDs (R.., S.., X..) are the rows of plans/rule-classification.md.
"""

import copy
import json
from dataclasses import dataclass, field

from .build import ACTIONS, ADDED, CHANGED, Action
from .criteria import Outcome, criteria
from .policy import MAX_ALTERNATIVES, Policy
from .tags import reproduced

POINTS = ("D1", "D2", "D3", "D4")
OBJECTION_CODES = ("redundant", "wrong_tag", "other")
RESOLUTIONS = ("acted", "dismissed", "keep_open")
# Phase 0's D3 actions, and add_bond for neighbouring beads that D1 left apart (R41)
D3_ACTIONS = (*ADDED, *CHANGED, "add_exclusion", "remove_term", "no_change")
BONDED = {"direct", "shared_atom"}  # S03: how chemically bonded beads are linked


@dataclass
class Question:
    """
    What a decider is asked at one decision point.

    point : "D1", "D2", "D3" or "D4".
    policy : Policy
        Of the iteration the answer is for: the candidates, the topology so far
        and the runs. For D4, of the iteration after the run just judged.
    ids : the candidate IDs the answer can name.
    schema : the JSON schema of the answer.
    outcome : Outcome
        D4 only: the label after the last run, or None to go on.
    objections : D3 and D4: the open objections, ``{"id", "code", "reason",
        "raised_at"}`` and any evidence code attached. D3 resolves them; at D4
        they are only shown, as they never block stopping (M13).
    rejected : on a re-ask, the policy's reasons for refusing the last answer.
    nothing_left : D3 only: the rules have no change left to make while a
        criterion fails, so the run ends unless the decider proposes a step
        the policy accepts (M50).
    """

    point: str
    policy: Policy
    ids: list
    schema: dict
    outcome: Outcome | None = None
    objections: list = field(default_factory=list)
    rejected: list = field(default_factory=list)
    nothing_left: bool = False

    @classmethod
    def at(cls, point, policy, outcome=None, objections=(), nothing_left=False):
        """The question at `point`, with its IDs and schema."""
        if point not in POINTS:
            raise ValueError(f"Unknown decision point {point!r}")
        if point == "D4" and outcome is None:
            raise ValueError("D4 needs the outcome of the last run")
        if nothing_left and point != "D3":
            raise ValueError("Only D3 is asked when the rules have nothing left")
        ids = question_ids(point, policy)
        objections = list(objections) if point in ("D3", "D4") else []
        found = schema(point, ids, objections)
        return cls(point, policy, ids, found, outcome, objections, [], nothing_left)


def question_ids(point, policy):
    """
    The candidates a question covers:

    - D1: the pairs of neighbouring beads and the close pairs, without the
      ones a rigid unit or a divide-and-conquer link already holds;
    - D2: the angles without a term, outside the rigid units;
    - D3 and D4: every candidate.
    """
    topology, found = policy.topology, policy.candidates

    def open_(c):
        return topology.find(c.beads) is None and not topology.is_inside_unit(c.beads)

    if point == "D1":
        return [
            c.id
            for c in found
            if c.kind == "pair"
            and (c.link is not None or "close_pair" in c.tags)
            and open_(c)
            and not found.never_interact(*c.beads)
        ]
    if point == "D2":
        return [c.id for c in found if c.kind == "angle" and open_(c)]
    return [c.id for c in found]


# ------------------------------------------------------------------- schemas


def schema(point, ids, objections=()):
    """
    The JSON schema of an answer at `point`, as in Phase 0. D3 sets no limit
    on the number of actions: a step holds every fix of its kind (G).
    """
    if point in ("D1", "D2"):
        decision = {
            "type": "object",
            "additionalProperties": False,
            "required": ["id", "include", "reason"],
            "properties": {
                "id": {"type": "string", "enum": list(ids)},
                "include": {"type": "boolean"},
                "reason": {"type": "string"},
            },
        }
        found = {
            "type": "object",
            "additionalProperties": False,
            "required": ["decisions"],
            "properties": {
                "decisions": {
                    "type": "array",
                    "minItems": len(ids),
                    "maxItems": len(ids),
                    "items": decision,
                }
            },
        }
        if point == "D2":
            found["properties"]["objections"] = _objections_schema(ids)
        return found
    if point == "D3":
        return _d3_schema(ids, [o["id"] for o in objections])
    if point == "D4":
        return {
            "type": "object",
            "additionalProperties": False,
            "required": ["decision", "rationale", "focus"],
            "properties": {
                "decision": {"type": "string", "enum": ["continue", "stop"]},
                "rationale": {"type": "string"},
                "focus": {
                    "type": "array",
                    "items": {"type": "string", "enum": list(ids)},
                }
                if ids
                else {"type": "array", "maxItems": 0},
            },
        }
    raise ValueError(f"Unknown decision point {point!r}")


def _objections_schema(ids):
    return {
        "type": "array",
        "maxItems": len(ids),
        "items": {
            "type": "object",
            "additionalProperties": False,
            "required": ["id", "code", "reason"],
            "properties": {
                "id": {"type": "string", "enum": list(ids)},
                "code": {"type": "string", "enum": list(OBJECTION_CODES)},
                "reason": {"type": "string"},
            },
        },
    }


def _d3_schema(ids, open_ids):
    found = {
        "type": "object",
        "additionalProperties": False,
        "required": ["actions", "diagnosis"],
        "properties": {
            "diagnosis": {"type": "string"},
            "actions": {
                "type": "array",
                "minItems": 1,
                "items": {
                    "type": "object",
                    "additionalProperties": False,
                    "required": ["action", "target", "reason"],
                    "properties": {
                        "action": {"type": "string", "enum": list(D3_ACTIONS)},
                        "target": {"type": "string", "enum": [*ids, "none"]},
                        "reason": {"type": "string"},
                    },
                },
            },
        },
    }
    if open_ids:
        found["required"].append("objection_resolutions")
        found["properties"]["objection_resolutions"] = {
            "type": "array",
            "minItems": len(open_ids),
            "maxItems": len(open_ids),
            "items": {
                "type": "object",
                "additionalProperties": False,
                "required": ["id", "resolution", "reason"],
                "properties": {
                    "id": {"type": "string", "enum": list(open_ids)},
                    "resolution": {"type": "string", "enum": list(RESOLUTIONS)},
                    "reason": {"type": "string"},
                },
            },
        }
    return found


def actions(question, answer):
    """
    The `Action`s of a D1–D3 answer: ``add_bond`` (D1) or ``add_angle`` (D2)
    for every candidate included, the D3 actions without ``no_change``.
    """
    if question.point in ("D1", "D2"):
        name = "add_bond" if question.point == "D1" else "add_angle"
        return [
            Action(name, d["id"], d["reason"])
            for d in answer["decisions"]
            if d["include"]
        ]
    if question.point == "D3":
        return [
            Action(a["action"], a["target"], a["reason"])
            for a in answer["actions"]
            if a["action"] != "no_change"
        ]
    raise ValueError(f"A {question.point} answer has no actions")


def answer_problems(question, answer):
    """
    What makes an answer unusable before the policy sees it: the schema, then
    the coverage checks (`coverage_problems`).
    """
    try:
        import jsonschema
    except ImportError:  # the checks below still hold
        jsonschema = None
    if jsonschema is not None:
        try:
            jsonschema.validate(answer, question.schema)
        except jsonschema.ValidationError as error:
            return [f"the answer doesn't follow the schema: {error.message}"]
    try:
        return coverage_problems(question, answer)
    except (KeyError, TypeError, AttributeError):  # without jsonschema
        return ["the answer doesn't follow the schema"]


def coverage_problems(question, answer):
    """
    What the schema can't say: each ID once, `no_change` alone and only when
    the rules have nothing left to do (F, M43).
    """
    point, problems = question.point, []
    if point == "D4" and answer["decision"] not in ("continue", "stop"):
        problems.append("the decision is either continue or stop")
    if point in ("D1", "D2"):
        seen = [d["id"] for d in answer["decisions"]]
        problems += _once(seen, question.ids, "decided")
        objected = [o["id"] for o in answer.get("objections", [])]
        problems += _once(objected, (), "objected to")
    if point == "D3":
        proposed = answer["actions"]
        nothing = [a for a in proposed if a["action"] == "no_change"]
        if nothing and len(proposed) > 1:
            problems.append("no_change can't be combined with other actions")
        problems += [
            f"{a['action']} needs a target ID"
            for a in proposed
            if a["action"] != "no_change" and a["target"] == "none"
        ]
        resolved = [r["id"] for r in answer.get("objection_resolutions", [])]
        problems += _once(resolved, [o["id"] for o in question.objections], "resolved")
        if nothing and not problems:
            left, _ = RulesDecider().step(question.policy)
            if left:
                problems.append(
                    "no change proposed, but these are allowed: "
                    + ", ".join(f"{a.action} {a.target}" for a in left)
                )
    return problems


def acted_without_action(question, answer):
    """An objection marked acted needs an action on its own term (M13)."""
    targets = {a["target"] for a in answer.get("actions", [])}
    return [
        f"objection on {r['id']} marked acted, but no action targets it"
        for r in answer.get("objection_resolutions", [])
        if r["resolution"] == "acted" and r["id"] not in targets
    ]


def _once(seen, expected, what):
    """IDs given more than once, and the expected ones not given."""
    problems = []
    if twice := sorted({i for i in seen if seen.count(i) > 1}):
        problems.append(f"{what} more than once: {', '.join(twice)}")
    if missing := [i for i in expected if i not in seen]:
        problems.append(f"not {what}: {', '.join(missing)}")
    return problems


# -------------------------------------------------------------- RulesDecider


class RulesDecider:
    """
    The skill's rules applied mechanically (plans/phase3-plan.md,
    "RulesDecider"). It raises no objections and never removes a term. Its
    answers always pass the policy, so a rejection is a bug.

    - D1: every pair of neighbouring beads joined directly or through a
      shared atom (S03); a pair joined only through unmapped atoms only if the
      molecule would be in pieces without it, the shortest first (R41).
    - D2: the iteration-2 set, one angle per geometry, the one R21 prefers.
    - D3: after an unstable run, the repairs alone (G, F); otherwise for
      each term that fails C3 (its alternatives in its place if it has
      nothing allowed left, S11), then each S08 term, the first allowed
      action in the skill's order (R38), and one kind of fix per step (G):
      the additions, else the refinements.
    - D4: stop when there is a label, or when C1–C5 pass and the reruns of
      the final itp follow; otherwise go on.
    """

    name = "rules"
    asks_when_nothing_left = False  # it would answer no_change (M50)

    def describe(self):
        """What a parameterization records for its decider."""
        return {"decider": self.name}

    def decide(self, question):
        """The answer to a `Question`, in its schema."""
        return getattr(self, f"_{question.point.lower()}")(question)

    # ---------------------------------------------------------------- D1

    def _d1(self, q):
        policy = q.policy
        found, topology = policy.candidates, policy.topology
        open_pairs = [
            c
            for c in found
            if c.kind == "pair"
            and c.link is not None
            and topology.find(c.beads) is None
            and not topology.is_inside_unit(c.beads)
            and not found.never_interact(*c.beads)
        ]
        bonded = [c for c in open_pairs if BONDED & set(c.link["kinds"])]
        piece = _pieces(topology, [c.beads for c in bonded])
        joining = []  # R41: the fewest unmapped links that make the molecule whole
        unmapped = [c for c in open_pairs if c not in bonded]
        for c in sorted(unmapped, key=lambda c: (c.aa["mean"], c.id)):
            a, b = c.beads
            if piece[a] is not piece[b]:
                joining.append(c)
                _join(piece, c.beads)
        decisions = []
        for id in q.ids:
            c = found[id]
            include = c in bonded or c in joining
            if c in bonded:
                how = (
                    "directly"
                    if "direct" in c.link["kinds"]
                    else "through a shared atom"
                )
                reason = f"S03: neighbouring beads joined {how}"
            elif c in joining:
                reason = (
                    "R41: joined only through unmapped atoms, and the molecule would "
                    "be in pieces without it"
                )
            else:
                reason = _no_bond(c, found, topology)
            decisions.append({"id": id, "include": include, "reason": reason})
        return {"decisions": decisions}

    # ---------------------------------------------------------------- D2

    def _d2(self, q):
        policy = q.policy
        found = policy.candidates
        chosen = found.iteration2(policy.comparison, policy.topology)
        keep = _one_per_geometry(found, chosen)
        decisions = []
        for id in q.ids:
            c = found[id]
            if id in keep:
                reason = _iteration2_reason(chosen[id])
            elif id in chosen:
                other = next(k for k in keep if found.same_dof(found[k], c))
                reason = (
                    f"R20: fixes the same geometry as {other}, which R21 prefers; a "
                    "second angle waits for iteration 3"
                )
            else:
                reason = _not_iteration2(c, policy)
            decisions.append({"id": id, "include": id in keep, "reason": reason})
        return {"decisions": decisions}

    # ---------------------------------------------------------------- D3

    def step(self, policy):
        """
        The D3 step the rules take with this policy, and its diagnosis; no
        action if nothing allowed is left. After a crash or LINCS warnings
        only a repair can come (G), so nothing else is looked at. When the
        orchestrator has gone back past the unstable run (M48), the step is
        planned from the last kept run like any other. The orchestrator's
        check that a change is left (F) is this method.
        """
        allowed = _Allowed(policy)
        if policy.repairing:
            return self._repairs(policy, allowed)
        records = {r["term"]: r for r in policy.comparison or ()}
        return self._fixes(policy, records, allowed)

    def _d3(self, q):
        step, diagnosis = self.step(q.policy)
        step = step or [Action("no_change", "none", "nothing allowed is left")]
        answer = {
            "diagnosis": diagnosis,
            "actions": [
                {"action": a.action, "target": a.target, "reason": a.reason}
                for a in step
            ],
        }
        if q.objections:
            answer["objection_resolutions"] = [
                {
                    "id": o["id"],
                    "resolution": "keep_open",
                    "reason": "the rules have no test for it; left for the report",
                }
                for o in q.objections
            ]
        return answer

    def _repairs(self, policy, allowed):
        """After a crash or LINCS warnings: type 10 on every angle it applies to."""
        reason = "R16: repair after a run that crashed or had LINCS warnings"
        step = [
            Action("set_type10", c.id, reason)
            for t in policy.topology.terms
            if t.kind == "angle"
            and (c := policy.candidates.find(t.beads)) is not None
            and "set_type10" in allowed(c.id)
        ]
        step = _keep_passing(policy, step)
        if not step:
            return [], (
                "the last run was unstable, and no type-1 angle that a dihedral runs "
                "through is left to repair (R16)"
            )
        return step, f"the last run was unstable; repair: type 10 on {_ids(step)}"

    def _fixes(self, policy, records, allowed):
        failing, s08 = _targets(policy, records)
        plans = []
        for c in failing:
            plan = self._first(policy, c, records, allowed, "failing")
            plans.append(("failing", c, plan))
            if not plan:  # S11: its alternatives in its place, up to 3, skip-bead first
                plans += [
                    ("failing", a, self._first(policy, a, records, allowed, c.id))
                    for a in alternatives(policy.candidates, c)
                ]
        plans += [
            ("S08", c, self._first(policy, c, records, allowed, "S08")) for c in s08
        ]
        kind = next(
            (
                k
                for origins in (("failing",), ("failing", "S08"))
                for k in ("addition", "refinement")
                if any(p and _kind(p[0]) == k for o, _, p in plans if o in origins)
            ),
            None,
        )
        failing_text = f"C3 fails on {_ids(failing)}" if failing else "nothing fails C3"
        if kind is None:
            what = f"; S08 terms {_ids(s08)}" if s08 else ""
            return [], f"{failing_text}{what}; no allowed action is left on any of them"
        step = []
        for _, _, plan in plans:
            for a in plan if plan and _kind(plan[0]) == kind else ():
                if any(x.target == a.target for x in step):
                    continue
                if policy.check([*step, a]).ok:
                    step.append(a)
        what = "additions" if kind == "addition" else "refinements"
        names = ", ".join(f"{a.action} {a.target}" for a in step)
        text = f"{failing_text}; S08 terms {_ids(s08) or 'none'}"
        return step, f"{text}. One kind of fix per step (G), {what}: {names}"

    def _first(self, policy, c, records, allowed, origin):
        """
        The first allowed action on a target in the skill's order (R38): the
        missing term, `shift_ref` for a mean offset, `scale_k` for a width
        that's off. Two actions for a dihedral whose two angles are missing,
        none if nothing is allowed.
        """
        found, topology = policy.candidates, policy.topology
        record = records.get(c.name)
        why = _why(c, record, origin)
        term = topology.find(c.beads)
        if c.kind == "dihedral":
            missing = [
                found.find(beads)
                for beads in (c.beads[:3], c.beads[1:])
                if topology.find(beads) is None
                and topology.find((beads[0], beads[2])) is None
            ]
            if missing:  # angles first (R22, R26); the dihedral later if still needed
                first = f"{why}; an angle of {c.id} goes first (R26)"
                return [
                    action
                    for a in missing
                    if a is not None
                    for action in _try(allowed, "add_angle", a.id, first)
                ]
            if term is None:
                if "planar" in c.tags:
                    return _try(allowed, "add_improper", c.id, f"{why} (R23, planar)")
                return _try(allowed, "add_proper", c.id, f"{why} (R24)")
        elif c.kind == "angle" and term is None:
            return _try(allowed, "add_angle", c.id, why)
        elif c.kind == "pair" and term is None:
            return self._pair(policy, c, why, allowed)
        if term is None or record is None or reproduced(record):
            return []  # nothing to correct in a term the run reproduces
        if record["mean_off"]:
            return _try(allowed, "shift_ref", c.id, f"{why} (R35)")
        return _try(allowed, "scale_k", c.id, f"{why} (R36)")

    def _pair(self, policy, c, why, allowed):
        """
        A pair without a term: its bond if the beads are neighbours; else the
        angle across it, then a 1-3 bond once that angle failed or was capped
        (R19), and an exclusion last (R02).
        """
        found, topology = policy.candidates, policy.topology
        if topology.is_excluded(*c.beads):
            return []
        if c.link is not None:  # neighbouring beads that D1 left apart (R41)
            return _try(allowed, "add_bond", c.id, f"{why} (S03)")
        held = any(
            t.kind == "angle" and {t.beads[0], t.beads[2]} == set(c.beads)
            for t in topology.terms
        )
        if not held:
            angles = [found.find(beads) for beads in found.alternatives(c)]
            angles = [
                a for a in angles if a is not None and "add_angle" in allowed(a.id)
            ]
            if not angles:
                return []
            best = min(angles, key=lambda a: ("skip_bead" in a.tags, a.aa["sd"], a.id))
            return [
                Action("add_angle", best.id, f"{why}; the angle across {c.id} (R19)")
            ]
        for name, rule in (("add_1_3_bond", "R19"), ("add_exclusion", "R02")):
            reason = f"{why}; the angle across it didn't hold it ({rule})"
            if action := _try(allowed, name, c.id, reason):
                return action
        return []

    # ---------------------------------------------------------------- D4

    def _d4(self, q):
        result, found = q.outcome, q.policy.candidates
        checks = [c for c in result.checks if c.id.startswith("C")]
        if result.label is not None:
            decision, rationale = "stop", f"{result.label}: {result.message}"
        elif checks and all(c.passed for c in checks):
            decision, rationale = "stop", f"{result.message}; the reruns follow"
        else:
            decision, rationale = "continue", result.message
        focus = []
        if decision == "continue":
            c3 = next((c for c in checks if c.id == "C3" and c.status == "fail"), None)
            for name in c3.terms if c3 else ():
                c = found.find(name.split("-"))
                if c is not None and c.id in q.ids:
                    focus.append(c.id)
        return {"decision": decision, "rationale": rationale, "focus": focus}


class _Allowed:
    """`Policy.allowed`, asked once per candidate."""

    def __init__(self, policy):
        self.policy, self.cache = policy, {}

    def __call__(self, id):
        if id not in self.cache:
            self.cache[id] = self.policy.allowed(id)
        return self.cache[id]


def _targets(policy, records):
    """
    The terms that fail C3 in the last kept run and the S08 terms (stiff
    enough in AA, not reproduced, not failing, not a dihedral with a
    near-linear angle of its own, M49), each worst OC first, ties by ID.
    """
    found = policy.candidates
    names = []
    if policy.kept:
        c3 = next(c for c in criteria(found, policy.kept) if c.id == "C3")
        names = c3.terms if c3.status == "fail" else []
    failing = [found.find(name.split("-")) for name in names]
    s08 = [
        c
        for c in found
        if "stiff_enough" in c.tags
        and c not in failing
        and found.near_linear_angle(c) is None
        and (record := records.get(c.name)) is not None
        and not reproduced(record)
    ]

    def worst(c):
        return (records.get(c.name, {}).get("oc", 0.0), c.id)

    return sorted(failing, key=worst), sorted(s08, key=worst)


def alternatives(candidates, candidate):
    """
    The alternatives of a failing term that are candidates (S11): up to 3,
    skip-bead first. The orchestrator measures the others in AA and in every
    finished run before it asks D3 (`missing_alternatives`).
    """
    found = [candidates.find(beads) for beads in candidates.alternatives(candidate)]
    return [a for a in found[:MAX_ALTERNATIVES] if a is not None]


def stuck(policy):
    """
    The terms that fail C3 and have no allowed action of their own in the fix
    order, worst OC first (S11): their alternatives stand in for them.
    """
    records = {r["term"]: r for r in policy.comparison or ()}
    failing, _ = _targets(policy, records)
    allowed, rules = _Allowed(policy), RulesDecider()
    return [
        c for c in failing if not rules._first(policy, c, records, allowed, "failing")
    ]


def missing_alternatives(policy):
    """
    What to measure, in AA and in every finished run, before D3 is asked
    (S11, M43): the first 3 alternatives of each stuck term that aren't
    candidates yet, and the angles of a dihedral among them that aren't
    either (R31 judges a skip-bead dihedral by them). Bead tuples, in order,
    each once.
    """
    found, candidates = {}, policy.candidates
    for c in stuck(policy):
        for beads in candidates.alternatives(c)[:MAX_ALTERNATIVES]:
            if candidates.find(beads) is not None:
                continue
            found[tuple(beads)] = None
            if len(beads) == 4:
                for angle in (beads[:3], beads[1:]):
                    if candidates.find(angle) is None:
                        found[tuple(angle)] = None
    return list(found)


def rejections(policy, candidate, short=False):
    """
    Why the rules don't act on each alternative of a failing term (S11), as
    ``{"A-B-C": reason}``, written by code for the report and for
    `Policy.unfixable` (see `rejection`).
    """
    found = {}
    for beads in policy.candidates.alternatives(candidate)[:MAX_ALTERNATIVES]:
        a = policy.candidates.find(beads)
        if a is None:
            found["-".join(beads)] = "not measured"
        else:
            found[a.name] = rejection(policy, a, candidate.id, short)
    return found


def rejection(policy, candidate, origin="failing", short=False):
    """
    Why the rules don't act on a term, written by code: the policy's findings
    against the first action of the fix order (R38), or why there is none.
    `origin` is the failing term it stands in for, if it is an alternative.
    `short` writes the refused step as the D3 digest shows it (`_short`).
    """
    records = {r["term"]: r for r in policy.comparison or ()}
    record = records.get(candidate.name)
    if record is None:
        return "the last run has no comparison for it"
    plan = RulesDecider()._first(policy, candidate, records, lambda id: ACTIONS, origin)
    if not plan:
        if reproduced(record):
            return "the last run reproduces it (S06)"
        return "no action of the fix order applies to it"
    errors = policy.check(plan).errors
    if errors and short:
        return _short(plan, errors, policy.candidates)
    if errors:
        return "; ".join(map(str, errors))
    names = ", ".join(f"{a.action} {a.target}" for a in plan)
    return f"allowed ({names}), but the run ended before it was tried"


def _short(plan, errors, candidates):
    """
    A refused step as the D3 digest shows it (S11): each action, with the
    terms R30 sets against it by id, "add_angle A03 (R30 with A11, A12)";
    any other finding as the policy writes it. R30 repeats on many lines, and
    D3.md says what it means.
    """

    def ids(finding):
        found = [candidates.find(t.split("-")) for t in finding.terms]
        return [c.id if c else t for c, t in zip(found, finding.terms, strict=True)]

    targets = {a.target for a in plan}
    r30 = [(f, ids(f)) for f in errors if f.rule == "R30"]
    steps, shown = [], set()
    for a in plan:
        against = []
        for n, (_, terms) in enumerate(r30):
            others = [t for t in terms if t not in targets]
            if a.target in terms and others:
                shown.add(n)
                against += others
        with_ = f" (R30 with {', '.join(dict.fromkeys(against))})" if against else ""
        steps.append(f"{a.action} {a.target}{with_}")
    rest = [str(f) for n, (f, _) in enumerate(r30) if n not in shown]
    rest += [str(f) for f in errors if f.rule != "R30"]
    return "refused: " + "; ".join([", ".join(steps), *rest])


def evidence(policy, id):
    """
    What code attaches to an open objection on candidate `id` after a run
    (M13): its term, its AA and CG statistics, how C3 stands on it, the
    dihedrals through it (angles) and the actions the policy allows on it.
    """
    c = policy.candidates[id]
    term = policy.topology.find(c.beads)
    record = next((r for r in policy.comparison or () if r["term"] == c.name), None)
    c3 = next(x for x in criteria(policy.candidates, policy.kept) if x.id == "C3")
    if c.name in c3.terms and c3.status == "fail":
        standing = "C3 failing"
    elif record is not None and reproduced(record):
        standing = "reproduced"
    else:
        standing = "C3 pass"
    return {
        "term": None
        if term is None
        else {
            "kind": term.kind,
            "funct": term.funct,
            "k": term.k,
            "capped_from": term.capped_from,
        },
        "aa": {"mean": c.aa["mean"], "sd": c.aa["sd"]},
        "cg": None
        if record is None
        else {key: record[key] for key in ("mean", "sd", "oc", "status", "mean_off")},
        "standing": standing,
        "dihedrals_through": [
            "-".join(t.beads) for t in policy.topology.dihedrals_through(c.beads)
        ]
        if c.kind == "angle"
        else [],
        "allowed": policy.allowed(id),
    }


def _try(allowed, name, id, reason):
    """The action, in a list, if the policy allows it on its own; else []."""
    return [Action(name, id, reason)] if name in allowed(id) else []


def _kind(action):
    return "refinement" if action.action in ("shift_ref", "scale_k") else "addition"


def _keep_passing(policy, step):
    """Each action in turn, kept if the whole step still passes the policy."""
    kept = []
    for a in step:
        if policy.check([*kept, a]).ok:
            kept.append(a)
    return kept


def _why(c, record, origin):
    """origin: "failing", "S08", or the failing term an alternative stands in for."""
    label = {"failing": "C3 fails", "S08": "S08, stiff enough in AA"}.get(
        origin, f"alternative to {origin}, which has nothing allowed left (S11)"
    )
    if record is None:
        return f"{c.id}: {label}"
    mean = ", mean-off" if record["mean_off"] else ""
    return f"{c.id} {record['status']} OC {record['oc']:.2f}{mean}: {label}"


def _ids(candidates_or_actions):
    return ", ".join(getattr(x, "id", None) or x.target for x in candidates_or_actions)


def _pieces(topology, pairs):
    """``{bead: its piece}``, joined by the 2-bead terms, sites and `pairs`."""
    piece = {b: {b} for b in topology.beads}
    for beads in [
        *(t.beads for t in topology.terms if len(t.beads) == 2),
        *((s.bead, *s.frame) for s in topology.sites),
        *pairs,
    ]:
        _join(piece, beads)
    return piece


def _join(piece, beads):
    merged = set().union(*(piece[b] for b in beads))
    for b in merged:
        piece[b] = merged


def _no_bond(c, found, topology):
    if c.link is None:
        return "not neighbouring beads: no bond in iteration 1 (R19)"
    if found.never_interact(*c.beads):
        return "a dummy, or two fragments joined only through their dummies (X08)"
    if topology.is_inside_unit(c.beads):
        return "inside a rigid unit, whose frame fixes it (X05)"
    if topology.find(c.beads) is not None:
        return "already in the topology"
    return (
        "joined only through unmapped atoms, and the molecule is whole without it (R41)"
    )


def _one_per_geometry(found, chosen):
    """
    Of the iteration-2 set, one angle per geometry (R20): repeatedly the angle
    that R21 prefers over every angle left on its geometry, in ID order.
    """
    left, keep = [found[id] for id in chosen], []
    while left:
        best = next(
            (
                c
                for c in left
                if all(
                    found.preferred(c, o) is c
                    for o in left
                    if o is not c and found.same_dof(c, o)
                )
            ),
            left[0],
        )
        keep.append(best.id)
        left = [c for c in left if c is not best and not found.same_dof(c, best)]
    return keep


def _iteration2_reason(why):
    parts = []
    for w in why:
        if w == "obvious":
            parts.append("S07: stiff in AA (sd ≤ 15°) and missed by the CG run")
        else:
            pair = w.removeprefix("spans ")
            parts.append(f"S15: across the close pair {pair}, which the run distorts")
    return "; ".join(parts)


def _not_iteration2(c, policy):
    topology = policy.topology
    if "multimodal" in c.tags:
        return "multimodal: only from iteration 3 on (R32)"
    if "skip_bead" in c.tags:
        return "skip-bead angle: only from iteration 3 on (R28)"
    if topology.is_constraint_triangle(c.beads):
        return "inside a constraint triangle, which already fixes it (R18)"
    record = next((r for r in policy.comparison or () if r["term"] == c.name), None)
    if record is not None and reproduced(record):
        return "the iteration-1 run already reproduces it (S06)"
    return "not in the iteration-2 set: not stiff enough (sd > 15°), and no distorted close pair across it"


# ------------------------------------------------------------- ReplayDecider


class ReplayDecider:
    """
    Answers given earlier, returned in order: a scripted decider for tests,
    or the answers of a journal. Each must be for the point it is asked at.

    Parameters
    ----------
    answers : iterable of (point, answer)

    Examples
    --------
    >>> decider = ReplayDecider([("D1", {"decisions": [...]}), ("D4", {...})])
    >>> decider = ReplayDecider.from_journal(parameterization.journal())
    """

    name = "replay"

    def __init__(self, answers, asks_when_nothing_left=False):
        self.answers = list(answers)
        self.given = 0
        self.asks_when_nothing_left = asks_when_nothing_left

    def describe(self):
        """What a parameterization records for its decider."""
        return {"decider": self.name}

    @classmethod
    def from_journal(cls, events):
        """
        From the `decision` events of a journal, one per answer, re-asks
        included: each has the "point" and the "answer" (None if the model
        gave none, which is skipped). A journal with M50's last question is
        replayed with it.
        """
        decisions = [e for e in events if e.get("event") == "decision"]
        return cls(
            (
                (e["point"], e["answer"])
                for e in decisions
                if e.get("answer") is not None
            ),
            asks_when_nothing_left=any(e.get("nothing_left") for e in decisions),
        )

    def decide(self, question):
        if self.given >= len(self.answers):
            raise LookupError(f"no answer left for {question.point}")
        point, answer = self.answers[self.given]
        if point != question.point:
            raise LookupError(
                f"answer {self.given + 1} is for {point}, but {question.point} was asked"
            )
        self.given += 1
        return copy.deepcopy(answer)


# --------------------------------------------------------------- LLMDecider


class NoAnswer(Exception):
    """
    A model gave no usable answer to a decision: still refused after its
    re-asks, cut off, or no reply from the endpoint (P). The run ends
    "failed". `failure` is the client's ("invalid", "truncated", "endpoint").
    """

    def __init__(self, message, failure):
        super().__init__(message)
        self.failure = failure


def _unlisted(question, answer):
    """
    For the re-ask of a refused D3 answer: its actions that the digest didn't
    list as allowed on their own ("actions the policy allows"), in a line, or
    none.
    """
    if question.point != "D3":
        return []
    policy, ids = question.policy, {c.id for c in question.policy.candidates}
    unlisted = [
        f"{a.action} {a.target}"
        for a in actions(question, answer)
        if a.target in ids and a.action not in policy.allowed(a.target)
    ]
    if not unlisted:
        return []
    line = (
        f"not among the actions allowed on their own: {', '.join(unlisted)}. Such an "
        "action passes only together with the change that unblocks it in the same step."
    )
    return [line]


class LLMDecider:
    """
    Answers D1–D4 from a language model (plans/phase4-plan.md): the package's
    prompt and digest of the `Question` (`digests.prompt`), sent through a
    `ModelClient`.

    Re-asks per decision (P, roadmap M54): up to `client.max_reasks` (2) for
    an answer that breaks the schema or the coverage checks, made by the
    client with the reasons; one for a step the policy refuses, made by the
    orchestrator, which sets `question.rejected` and asks again: the model
    then sees its earlier answer and the reasons. The two re-asks share the
    budget of the first.

    `last_call` holds the last call (the prompts, the turns after them and
    the client's record) until the orchestrator writes it to ``llm/``.

    Parameters
    ----------
    client : ModelClient
    """

    name = "llm"
    asks_when_nothing_left = True  # M50

    def __init__(self, client):
        self.client = client
        self.question = self.last_call = None  # the one being answered, the last call
        self._asked = None  # the last question, its answer and the re-asks used

    def describe(self):
        """What a parameterization records for its decider: no secrets."""
        from .digests import prompts_sha256

        return {
            "decider": self.name,
            **self.client.describe(),
            "prompts_sha256": prompts_sha256(),
        }

    def decide(self, question):
        """The model's answer, in the question's schema; `NoAnswer` if none."""
        from .digests import prompt

        self.question = question
        system, user = prompt(question)
        prior, used = [], 0
        if question.rejected and self._asked and self._asked[0] is question:
            _, earlier, used = self._asked
            reasons = [*question.rejected, *_unlisted(question, earlier)]
            reasons = "\n".join(f"- {r}" for r in reasons)
            prior = [
                {"role": "assistant", "content": json.dumps(earlier)},
                {
                    "role": "user",
                    "content": f"Code rejected part of your answer:\n{reasons}\nGive "
                    "your whole answer again, following the rules above. An action "
                    "refused here is refused again unless the step also changes what "
                    "blocks it. Reply with the corrected JSON only.",
                },
            ]
        record = self.client.ask(
            system,
            user,
            question.schema,
            check=lambda answer: coverage_problems(question, answer),
            prior=prior,
            reasks=max(self.client.max_reasks - used, 0),
        )
        self.last_call = {
            "point": question.point,
            "iteration": question.policy.iteration,
            "nothing_left": question.nothing_left,
            "system": system,
            "user": user,
            "prior": prior,
            "schema": question.schema,
            "record": record,
        }
        if record["failure"] is not None:
            errors = "; ".join(record["errors"][-2:]) or "no reason given"
            raise NoAnswer(
                f"{question.point} at iteration {question.policy.iteration}: no "
                f"answer from {self.client.model} ({record['failure']}): {errors}",
                record["failure"],
            )
        self._asked = (question, record["output"], used + record["attempts"] - 1)
        return copy.deepcopy(record["output"])
