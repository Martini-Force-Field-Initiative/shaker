"""
Candidate rule changes for Phase 4's comparisons (plans/phase4-plan.md, V).

A candidate is run from here, passed in by a comparison's run script, and isn't applied in `shaker/` until the
hold-out check keeps it; then it moves there with its entry in `rule-changes.md`.

    import variants
    variants.use(["one_proper_per_step"])  # before the orchestrator runs; use([]) restores the rules

Each variant adds findings to `Policy.check`, the check of a whole step, and those in `EACH_ACTION` also to the
check of one action that `Policy.allowed` makes. The RulesDecider builds its step through these checks, so it
leaves out what a variant refuses. A model's step is refused like any other, and the re-ask gives the model the
finding.

- **one_proper_per_step** (comparison 2, R27): a step adds at most one proper per central bond. A later step may
  add another on the same bond, if its torsion still fails then. TPP's step 8 run added D02 and D04 on PYR3-THA1
  in one step, and the second added nothing (results/2026-12-21_comparison2_part1.md). With the check, D04 came
  back two steps later and D02 failed again (results/2026-12-21_comparison2_one_proper.md).
- **one_proper_per_bond** (comparison 2, R27; user, 2026-12-21): a central bond holds at most one proper. A step
  adds none on a bond that holds one, unless the same step removes it, and at most one per bond.
- **no_stand_in_near_180** (R22, a candidate, RC26; user, 2026-12-23): R22 lets a 1-3 bond stand in for an angle of a
  dihedral. Here it may not if the angle came near 180° in the last run (its CG mean + 3 sd reaches 160°): the
  dihedral then needs the angle as a term. In the saved runs (4 rounds with the models, and the baseline) a 1-3 bond
  stood in for an angle that reaches 140° in AA 11 times: the 5 with mean + 3 sd at 167° or more crashed (TPP), the 6
  at 154° or less were stable (1MNA, 2T).
  The AA doesn't tell them apart, so forbidding the stand-in for every angle that reaches 140° there would also refuse
  the stable ones, the baseline's 1MNA among them.

Two candidates change what the rules do or how C3 judges, instead of adding a finding:

- **bond_across_capped_angle** (fix order, R38; user, 2026-12-24): a failing angle whose k is at the cap (R17), and for
  which the fix order has nothing else, gets the 1-3 bond across it, which R19 allows then. 2T's S1-U4-U8 and U4-U8-S5
  failed in 24 of 24 stable runs without that bond and passed in 10 of 10 with it; the models found it, the rules can't.
- **angle_held_by_distances** (C3; user, 2026-12-24): a failing angle passes with a caveat if its three distances pass
  in the run and no allowed change is left but removing a term, for it, the 1-3 pair across it or its alternatives, as C2
  has it for SASA. 1MNA's ARO2-CO1-ARO3 failed in 104 of 104 stable runs, 1.1° off at best, with its three distances right
  (results/2026-12-24_comparisons_2_to_4.md). Only the outcome changes: the decider still sees the angle as failing. If
  nothing else fails, a model isn't asked M50's last question.

A prompt variant changes D3's instructions for the models instead, and nothing for the RulesDecider. It is tested on
all six molecules before it is kept (guard 2), not on the hold-outs.

- **exempt_pair** (comparison 1; user, 2026-12-23): an exempt close pair that the run holds too far apart can be what
  makes other terms fail, and gets the angle across it, then a 1-3 bond. TPP's PYR3-THA2 is such a pair. In the saved
  runs only Opus ever gave it the bond, twice: failing terms 19 to 15 and 19 to 9 in that step. In simulations (two
  TPP runs per model) Opus followed the text and both runs passed; qwen4 didn't, in either.
- **two_propers** (comparison 2, R27; 2026-12-24): of two propers on one central bond, the one whose dihedral fails goes.
  In TPP's stable runs with PYR3-THA2 and PYR2-THA1 bonded, D04 failed in all 34 that held D02 and D04, and passed in
  19 of the 20 that held D02 alone. The models found that on their own, after two to six runs with both. It isn't a rule:
  on LTRP two propers on BB0-SC1 pass side by side. In a replay Opus removed the failing one in 37 of 37 questions and
  qwen4 in 31, but the text also changed qwen4's steps on other molecules, 2T's fix among them, so it isn't kept as it is
  (results/2026-12-24_comparisons_2_to_4.md).
- **held_apart** (user, 2026-12-23): `exempt_pair`'s advice, from code instead. The digest marks such a pair HELD
  APART in the C3 column and has a section that says why it matters and lists its next step, checked by the policy:
  the angle across it, with the skip-bead angles to remove for it, or the 1-3 bond. A molecule without such a pair gets
  the package's prompt, unchanged. qwen4 had weighed the pair's angle against a skip-bead angle that excludes it, and
  took the one marked FAILING; later it called the pair the key one, but found no action listed for it. In simulations
  (two TPP runs per model) all four runs gave the pair its angle and its bond at once, and got stuck later.
- **swap** (user, 2026-12-24): a failing pair or angle can have no allowed action because its skip-bead angle is refused
  for the chain angles it spans (R30). If 1-3 bonds already hold the geometry of those chain angles, the digest lists the
  whole swap, checked by the policy. TPP's THA1-P1 needs one, and then a 1-3 bond: only the two runs that passed made
  both; the others softened angles around it, or removed a dihedral alone, which made more terms fail. A dihedral through
  a removed angle that reaches 140° in AA goes too: `no_stand_in_near_180` reads the last run, where the angle's own term
  still held it, and without the term it can open towards 180°. No swap is listed if it costs a dihedral that the last run
  reproduces (1MNA's would), or while a pair is held apart without its 1-3 bond, since that comes first. In simulations
  with `held_apart` (two TPP runs per model) all four runs made the swap and then the bond; three passed, one of them
  qwen4's first, and the fourth missed on one dihedral (results/2026-12-24_comparison1_tpp.md).
"""

import hashlib
import importlib
import math
from collections import defaultdict

from shaker.agent import digests
from shaker.agent.build import ACTIONS, Action
from shaker.agent.criteria import Check, judge
from shaker.agent.deciders import RulesDecider, alternatives, reproduced, stuck
from shaker.agent.orchestrator import Orchestrator
from shaker.agent.policy import (
    BORDERLINE_FROM,
    MAX_ALTERNATIVES,
    MAX_ITERATIONS,
    Finding,
    Policy,
)
from shaker.agent.tags import is_off

NEAR_180 = 160  # degrees, for the CG mean + 3 sd of an angle that isn't a term


def _targets(policy, actions, name):
    """The candidates of this step's actions called `name`; the policy reports unknown IDs."""
    found = []
    for a in actions:
        if a.action == name:
            try:
                found.append(policy.candidates[a.target])
            except KeyError:
                continue
    return found


def _added_propers(policy, actions):
    """This step's new propers, by central bond."""
    bonds = defaultdict(list)
    for candidate in _targets(policy, actions, "add_proper"):
        if candidate.kind == "dihedral":
            bonds[frozenset(candidate.beads[1:3])].append(candidate)
    return bonds


def _bond(candidate):
    return "-".join(candidate.beads[1:3])


def one_proper_per_step(policy, actions, topology):
    """A finding for each central bond that gets more than one proper in this step."""
    return [
        Finding(
            "R27",
            [c.name for c in found],
            f"{len(found)} propers on the central bond {_bond(found[0])} in one step: "
            "add one, and another only in a later step, if its torsion still fails then",
        )
        for found in _added_propers(policy, actions).values()
        if len(found) > 1
    ]


def one_proper_per_bond(policy, actions, topology):
    """
    A finding for each central bond that this step gives a second proper: one beside a proper the topology
    keeps, or two at once.
    """
    removed = {c.name for c in _targets(policy, actions, "remove_term")}
    held = defaultdict(list)
    for term in policy.topology.terms:
        if term.kind == "proper":
            c = policy.candidates.find(term.beads)
            name = c.name if c is not None else "-".join(term.beads)
            if name not in removed:
                held[frozenset(term.beads[1:3])].append(name)
    found = []
    for bond, added in _added_propers(policy, actions).items():
        names = [c.name for c in added]
        if held[bond]:
            message = (
                f"the central bond {_bond(added[0])} holds a proper already ({', '.join(held[bond])}): "
                "one proper per central bond"
            )
            found.append(Finding("R27", names, message))
        elif len(added) > 1:
            message = f"{len(added)} propers on the central bond {_bond(added[0])}: one proper per central bond"
            found.append(Finding("R27", names, message))
    return found


def _uncovered(topology):
    """The dihedrals of a topology with an angle that isn't a term, as (dihedral, angle) beads."""
    return {
        (t.beads, beads)
        for t in topology.terms
        if len(t.beads) == 4
        for beads in (t.beads[:3], t.beads[1:])
        if topology.find(beads) is None
    }


def no_stand_in_near_180(policy, actions, topology):
    """
    A finding for each dihedral that this step leaves without one of its angles, if that angle came near 180° in the
    last run. What was so before the step isn't held against it.
    """
    if topology is None:  # refused already
        return []
    found = []
    for dihedral, beads in sorted(_uncovered(topology) - _uncovered(policy.topology)):
        angle = policy.candidates.find(beads)
        record = angle and policy._record(angle)
        if record and record["mean"] + 3 * record["sd"] >= NEAR_180:
            message = (
                f"the angle {angle.id} came near 180° in the last run, where a dihedral through it is unstable; a 1-3 "
                f"bond doesn't prevent that: the dihedral needs {angle.id} itself as a term"
            )
            found.append(Finding("R22", ["-".join(dihedral), angle.name], message))
    return found


VARIANTS = {
    "one_proper_per_step": one_proper_per_step,
    "one_proper_per_bond": one_proper_per_bond,
    "no_stand_in_near_180": no_stand_in_near_180,
}
# Variants that also judge an action on its own, so that `Policy.allowed` (the RulesDecider's choice of a step's
# kind and the digest's column) leaves out what they refuse. The others judge only a whole step.
EACH_ACTION = {"one_proper_per_bond", "no_stand_in_near_180"}
_RULES = Policy._check

# Candidates that change the rules' choice or C3, by patching the function named here.
CHANGES = ["bond_across_capped_angle", "angle_held_by_distances"]
CRITERIA = importlib.import_module("shaker.agent.criteria")
_FIRST, _TERMS, _OUTCOME = (
    RulesDecider._first,
    CRITERIA._terms,
    Orchestrator._outcome,
)


def _first_with_bond(self, policy, c, records, allowed, origin):
    """The fix order (R38), then the 1-3 bond across a failing angle whose k is at the cap."""
    plan = _FIRST(self, policy, c, records, allowed, origin)
    term, record = policy.topology.find(c.beads), records.get(c.name)
    if plan or c.kind != "angle" or term is None or term.capped_from is None:
        return plan
    pair = policy.candidates.find((c.beads[0], c.beads[2]))
    if pair is None or record is None or "add_1_3_bond" not in allowed(pair.id):
        return plan
    if judge(policy.candidates, c, record, policy.kept[-1].topology)[0] != "failing":
        return plan
    reason = f"{c.id} OC {record['oc']:.2f}, and its k is at the cap (R17): the 1-3 bond across it (R19)"
    return [Action("add_1_3_bond", pair.id, reason)]


def _distances_pass(candidates, angle, records):
    """Whether the run reproduces the three distances between an angle's beads: ✓ or ⚠, and not mean-off."""
    a, b, c = angle.beads
    pairs = [candidates.find(beads) for beads in ((a, b), (b, c), (a, c))]
    found = [records.get(p.name) if p else None for p in pairs]
    return all(r and math.isfinite(r["oc"]) and not is_off(r) for r in found)


def settled_angles(candidates, start, runs):
    """
    The names of the angles that fail C3 in the last run although their three distances pass, and for which no allowed
    change is left, at any stage, but removing a term: none on the angle, on the 1-3 pair across it or on its
    alternatives, all of them measured (S11). The iteration limit isn't such a reason.
    """
    if not runs or not runs[-1].stable or runs[-1].undone is not None:
        return set()
    policy = Policy(candidates, start, runs, max(len(runs) + 1, BORDERLINE_FROM))
    policy.iteration = min(policy.iteration, MAX_ITERATIONS)
    records, found = digests._records(policy), set()
    for name in _TERMS(candidates, runs[-1]).terms:
        c = candidates.find(name.split("-"))
        if c.kind != "angle" or not _distances_pass(candidates, c, records):
            continue
        measured = alternatives(candidates, c)
        if len(measured) < len(candidates.alternatives(c)[:MAX_ALTERNATIVES]):
            continue
        targets = [c, candidates.find((c.beads[0], c.beads[2])), *measured]
        if all(set(policy.allowed(x.id)) <= {"remove_term"} for x in targets):
            found.add(name)
    return found


_SETTLED = set()  # the settled angles, while the orchestrator judges an iteration


def _terms_settled(candidates, run):
    """C3, with a caveat instead of a fail for a settled angle whose distances pass in this run too."""
    check = _TERMS(candidates, run)
    if check.status != "fail" or not _SETTLED:
        return check
    records = {r["term"]: r for r in run.comparison}
    held = [
        name
        for name in check.terms
        if name in _SETTLED
        and _distances_pass(candidates, candidates.find(name.split("-")), records)
    ]
    left = [name for name in check.terms if name not in held]
    caveats = check.caveats + [
        f"{name} OC {records[name]['oc']:.2f}{' mean-off' * records[name]['mean_off']}: its three distances pass, "
        "and no allowed change is left for it"
        for name in held
    ]
    if left:
        terms = "term" if len(left) == 1 else "terms"
        message = f"{len(left)} {terms} ✗ or mean-off: {', '.join(left)}"
        return Check("C3", "fail", message, terms=left, caveats=caveats)
    missing = [c.name for c in candidates if not _finite(records.get(c.name))]
    if missing:
        message = f"no comparison for {', '.join(missing)}"
        return Check("C3", "unknown", message, terms=missing)
    message = f"every term judged ✓ or ⚠, except {', '.join(held)}"
    return Check("C3", "pass_justified", message, caveats=caveats)


def _finite(record):
    return record is not None and math.isfinite(record["oc"])


def _outcome_settled(self, changes_left):
    """The orchestrator's outcome, with the settled angles of the last run known to C3."""
    _SETTLED.update(settled_angles(self.candidates, self.start, self.runs))
    try:
        return _OUTCOME(self, changes_left)
    finally:
        _SETTLED.clear()


def _use_changes(names):
    """These candidates in the RulesDecider, C3 and the orchestrator; the others as the package has them."""
    bond, settled = (name in names for name in CHANGES)
    RulesDecider._first = _first_with_bond if bond else _FIRST
    CRITERIA._terms = _terms_settled if settled else _TERMS
    Orchestrator._outcome = _outcome_settled if settled else _OUTCOME


# Prompt variants: the (text, new text) pairs in D3's instructions. Like the prompts, they hold for every molecule.
PROMPTS = {
    "exempt_pair": [
        (
            "terms don't count in C3; don't chase them. A multimodal dihedral",
            "terms don't count in C3; don't chase them for their own sake. A multimodal dihedral",
        ),
        (
            '- "near the limit" passes, with a caveat in the report.\n',
            """- An exempt pair tagged close_pair can still be what makes FAILING terms fail. Two beads joined through
  one bead between them can repel each other at their AA distance. If the run holds them clearly further
  apart than AA does (the CG mean above the AA mean by more than the AA spread), everything beyond them
  is pushed out of place too. Treat such a pair as a FAILING term, and fix it early: first the angle
  across it, then, if the next run still holds it too far apart, a 1-3 bond, which can keep it closer.
  A skip-bead angle that spans the angle across the pair blocks both (R30): don't add one there, and if
  one is in the topology, trade it for that angle.
- "near the limit" passes, with a caveat in the report.
""",
        ),
    ],
    "two_propers": [
        (
            "- No dihedral without both its angles (or a 1-3 bond in place of one);",
            """- Two propers with the same two middle beads act on the same rotation, and together they can count its
  preference twice. One of the two dihedrals then stays FAILING, and refining the terms around it
  doesn't help. When the topology holds two such propers and one of them is FAILING, remove_term that
  one (if both are, the one with the lower OC), whatever else the step does: the proper that stays can
  hold both.
- No dihedral without both its angles (or a 1-3 bond in place of one);""",
        ),
    ],
}
# Digest variants, which change what code writes about the molecule.
DIGESTS = ["held_apart", "swap"]
NAMES = [*VARIANTS, *CHANGES, *PROMPTS, *DIGESTS]
_PROMPT, _SHA256 = digests.prompt, digests.prompts_sha256
_DIGEST, _STUCK = digests.digest, digests._stuck


def _held_apart(policy):
    """
    The exempt close pairs with one bead between them that the last run holds further apart than AA by more than the AA
    spread, as (pair, its record, the chain angles across it).
    """
    found, records = policy.candidates, digests._records(policy)
    for c in found:
        record = records.get(c.name)
        if (
            "close_pair" not in c.tags
            or record is None
            or not math.isfinite(record["oc"])
            or policy.topology.is_inside_unit(c.beads)
        ):
            continue
        across = [
            a
            for a in found
            if a.kind == "angle"
            and "skip_bead" not in a.tags
            and {a.beads[0], a.beads[2]} == set(c.beads)
        ]
        exempt = judge(found, c, record, policy.kept[-1].topology)[0] == "exempt"
        if across and exempt and record["mean"] - c.aa["mean"] > c.aa["sd"]:
            yield c, record, across


def _make_room(policy, angle, open_angles=False):
    """
    The step that adds an angle and removes what is in its way: the angles on the same geometry (R30), then the
    dihedrals that would lose an angle (R22); with `open_angles`, also every dihedral through a removed angle that
    reaches 140° in AA. As (the angles, the dihedrals, the policy's verdict).
    """
    found, topology = policy.candidates, policy.topology

    def check(removed):
        step = [Action("add_angle", angle.id, "?")]
        return policy.check(step + [Action("remove_term", c.id, "?") for c in removed])

    def named(verdict, rule, first):
        """The candidates of the topology that this rule's findings name (only the first of each, or all)."""
        names = dict.fromkeys(
            name
            for f in verdict.errors
            if f.rule == rule
            for name in (f.terms[:1] if first else f.terms)
        )
        terms = [found.find(name.split("-")) for name in names]
        return [c for c in terms if c is not None and topology.find(c.beads)]

    verdict, dihedrals = check([]), []
    angles = sorted(named(verdict, "R30", first=False), key=lambda c: c.id)
    if angles:
        verdict = check(angles)
        dihedrals = named(verdict, "R22", first=True)
    if open_angles:
        through = [
            found.find(term.beads)
            for a in angles
            if "reaches_140" in a.tags
            for term in topology.dihedrals_through(a.beads)
        ]
        dihedrals += [c for c in through if c is not None and c not in dihedrals]
    if dihedrals:
        verdict = check(angles + dihedrals)
    return angles, dihedrals, verdict


def _pair_step(policy, pair, across):
    """The next step for a pair held apart, as the digest says it; only steps the policy accepts are proposed."""
    found, topology, allowed = (
        policy.candidates,
        policy.topology,
        policy.allowed(pair.id),
    )
    if topology.find(pair.beads) is not None:
        return f"it has its 1-3 bond; allowed on it: {', '.join(allowed) or 'nothing'}"
    if "add_1_3_bond" in allowed:
        return f"add_1_3_bond {pair.id}. An angle across it was tried, or its k capped, and didn't hold it"
    if any(topology.find(a.beads) for a in across):
        return (
            "the angle across it is in the topology, and a 1-3 bond isn't allowed yet"
        )
    angle = min(across, key=lambda a: (a.aa["sd"], a.id))
    spanning = [
        x
        for x in found
        if "skip_bead" in x.tags and x.kind == "angle" and angle in found.spanned(x)
    ]
    present, lost, verdict = _make_room(policy, angle)
    text = f"add_angle {angle.id} {angle.name}, the angle across it"
    if not verdict.ok:
        return f"{text}, is refused: {'; '.join(map(str, verdict.errors))}"
    if present:
        text += f", with {', '.join(f'remove_term {x.id}' for x in present)} in the same step: they span it (R30)"
    if lost:
        text += f"; and remove_term {', remove_term '.join(c.id for c in lost)}, which would lose an angle"
    if others := [x.id for x in spanning if "add_angle" in policy.allowed(x.id)]:
        text += f". Don't add {', '.join(others)}: the same geometry, so they would block it (R30)"
    return text


def _mark_held_apart(text, policy):
    """The digest with these pairs marked in the C3 column."""
    for c, _, _ in _held_apart(policy):
        row = next(
            line
            for line in text.splitlines()
            if line.startswith(f"| {c.id} | pair |") and "exempt: " in line
        )
        text = text.replace(row, row.replace("exempt: ", "HELD APART, exempt: ", 1))
    return text


HELD_APART = (
    "Pairs HELD APART: exempt close pairs of two beads joined through one bead between them. The run holds them further "
    "apart than AA by more than the AA spread, so everything beyond them is pushed out of place too, and that can be "
    "what makes FAILING terms fail. They are the exception to not chasing exempt terms: treat each as a FAILING term "
    "and fix it first, even if its step rules out a skip-bead angle that is FAILING. First comes the angle across the "
    "pair, then, if the next run still holds it too far apart, a 1-3 bond, which can keep it closer. The next step for "
    "each, checked by code:"
)


def _list_held_apart(policy):
    """The section with each pair's step."""
    lines = [
        f"- {c.id} {c.name} (AA {digests._pm(c.aa, 2)} Å, CG {digests._pm(r, 2)} Å): {_pair_step(policy, c, across)}."
        for c, r, across in _held_apart(policy)
    ]
    return "\n".join([HELD_APART, *lines]) if lines else ""


def _swaps(policy):
    """
    The swaps for the failing terms without an allowed action, worst overlap first, as (the skip-bead angle to add, the
    failing terms the fix order wants it for, the chain angles to remove, the 1-3 bonds that hold their geometry, the
    dihedrals that go with them). Only steps the policy accepts, and none that costs a dihedral the last run reproduces.
    """
    found, topology = policy.candidates, policy.topology
    if any(topology.find(c.beads) is None for c, _, _ in _held_apart(policy)):
        return []
    records, wanted = digests._records(policy), defaultdict(list)
    for c in stuck(policy):
        plan = RulesDecider()._first(policy, c, records, lambda _: ACTIONS, "failing")
        if [a.action for a in plan] == ["add_angle"]:
            wanted[plan[0].target].append(c)
    swaps = []
    for target, terms in wanted.items():
        angle = found[target]
        if "skip_bead" not in angle.tags:
            continue
        angles, dihedrals, verdict = _make_room(policy, angle, open_angles=True)
        ends = [(a.beads[0], a.beads[2]) for a in angles]
        costs = any(reproduced(records[c.name]) for c in dihedrals)
        if angles and verdict.ok and all(map(topology.find, ends)) and not costs:
            swaps.append((angle, terms, angles, [*map(found.find, ends)], dihedrals))
    return swaps


SWAPS = (
    "Swaps: each failing term below needs a skip-bead angle, which is refused on its own because chain angles in the "
    "topology fix the same geometry (R30). Those chain angles can make way, even if the run reproduces them: 1-3 bonds "
    "in the topology already hold their geometry. A swap counts as an addition, so it comes before refinements "
    "(scale_k) and before removing a dihedral alone. Put all the actions of a swap in one step. If a pair still fails in "
    "the run after its swap, a 1-3 bond on it is allowed then. The swaps, each accepted by the policy as a whole step:"
)


def _list_swaps(policy):
    """The section with each swap."""
    lines = []
    for angle, terms, angles, bonds, dihedrals in _swaps(policy):
        step = [
            f"add_angle {angle.id}",
            *(f"remove_term {c.id}" for c in angles + dihedrals),
        ]
        text = (
            f"- for {', '.join(f'{c.id} {c.name}' for c in terms)}: {', '.join(step)}. "
        )
        text += f"{', '.join(b.id for b in bonds)} hold{'s' * (len(bonds) == 1)} the geometry of "
        text += ", ".join(a.id for a in angles)
        if dihedrals:
            text += (
                f"; {', '.join(d.id for d in dihedrals)} run{'s' * (len(dihedrals) == 1)} through a removed angle that "
                "can open towards 180°, where a dihedral is unstable"
            )
        lines.append(text + ".")
    return "\n".join([SWAPS, *lines]) if lines else ""


def _mark_swaps(text, policy):
    """The digest with "in a swap" as the allowed action of each angle that a swap adds."""
    for angle, *_ in _swaps(policy):
        row = next(
            line
            for line in text.splitlines()
            if line.startswith(f"| {angle.id} | angle |")
        )
        if row.endswith("| - |"):
            text = text.replace(row, row[:-3] + "add_angle, in a swap (see Swaps) |", 1)
    return text


def _use_digests(names):
    """The digest with these variants' marks, and their sections before the one on failing terms without an action."""
    marks = {"held_apart": _mark_held_apart, "swap": _mark_swaps}
    sections = {"held_apart": _list_held_apart, "swap": _list_swaps}

    def digest(question):
        text = _DIGEST(question)
        for name in names:
            text = marks[name](text, question.policy)
        return text

    def listed(policy, records, failing):
        parts = [sections[name](policy) for name in names] if records else []
        return "\n\n".join(
            part for part in (*parts, _STUCK(policy, records, failing)) if part
        )

    digests.digest = digest if names else _DIGEST
    digests._stuck = listed if names else _STUCK


def _use_prompts(names):
    """The prompt with these variants' texts, and a hash that tells it from the package's."""
    changes = [change for name in names for change in PROMPTS[name]]

    def prompt(question):
        system, user = _PROMPT(question)
        for text, new in changes:
            if user.count(text) != 1:
                raise ValueError(
                    f"D3's instructions don't hold this text once: {text!r}"
                )
            user = user.replace(text, new)
        return system, user

    def prompts_sha256():
        return hashlib.sha256(f"{_SHA256()} {changes}".encode()).hexdigest()

    digests.prompt = prompt if changes else _PROMPT
    digests.prompts_sha256 = prompts_sha256 if changes else _SHA256


def use(names):
    """
    Apply these variants in this process, to every `Policy` or to every D3 prompt; an empty list restores the rules,
    the package's prompt and its digest.
    """
    _use_prompts([name for name in names if name in PROMPTS])
    _use_digests([name for name in DIGESTS if name in names])
    _use_changes(names)
    checks = [(VARIANTS[n], n in EACH_ACTION) for n in names if n in VARIANTS]

    def _check(self, actions, whole_step):
        verdict = _RULES(self, actions, whole_step)
        found = [
            f
            for check, each in checks
            if whole_step or each
            for f in check(self, actions, verdict.topology)
        ]
        if found:
            verdict.errors += found
            verdict.topology = None
        return verdict

    Policy._check = _check if checks else _RULES
