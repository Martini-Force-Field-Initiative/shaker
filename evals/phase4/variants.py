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
"""

from collections import defaultdict

from shaker.agent.policy import Finding, Policy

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


def use(names):
    """Apply these variants to every `Policy` in this process; an empty list restores the rules."""
    checks = [(VARIANTS[name], name in EACH_ACTION) for name in names]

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
