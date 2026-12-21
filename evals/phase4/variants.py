"""
Candidate rule changes for Phase 4's comparisons (plans/phase4-plan.md, V).

A candidate is run from here, passed in by a comparison's run script, and isn't applied in `shaker/` until the
hold-out check keeps it; then it moves there with its entry in `rule-changes.md`.

    import variants
    variants.use(["one_proper_per_step"])  # before the orchestrator runs; use([]) restores the rules

Each variant adds findings to `Policy.check`, the check of a whole step. The RulesDecider builds its step through
that check, so it leaves out what a variant refuses. A model's step is refused like any other, and the re-ask
gives the model the finding.

- **one_proper_per_step** (comparison 2, R27): a step adds at most one proper per central bond. A later step may
  add another on the same bond, if its torsion still fails then. TPP's step 8 run added D02 and D04 on PYR3-THA1
  in one step, and the second added nothing (results/2026-12-21_comparison2_part1.md).
"""

from collections import defaultdict

from shaker.agent.policy import Finding, Policy


def one_proper_per_step(policy, actions):
    """A finding for each central bond that gets more than one proper in this step."""
    bonds = defaultdict(list)
    for a in actions:
        if a.action != "add_proper":
            continue
        try:
            candidate = policy.candidates[a.target]
        except KeyError:  # the policy reports the unknown ID
            continue
        if candidate.kind == "dihedral":
            bonds[frozenset(candidate.beads[1:3])].append(candidate)
    return [
        Finding(
            "R27",
            [c.name for c in found],
            f"{len(found)} propers on the central bond {'-'.join(found[0].beads[1:3])} in one step: "
            "add one, and another only in a later step, if its torsion still fails then",
        )
        for found in bonds.values()
        if len(found) > 1
    ]


VARIANTS = {"one_proper_per_step": one_proper_per_step}
_RULES = Policy._check


def use(names):
    """Apply these variants to every `Policy` in this process; an empty list restores the rules."""
    checks = [VARIANTS[name] for name in names]

    def _check(self, actions, whole_step):
        verdict = _RULES(self, actions, whole_step)
        if whole_step:
            found = [f for check in checks for f in check(self, actions)]
            if found:
                verdict.errors += found
                verdict.topology = None
        return verdict

    Policy._check = _check if checks else _RULES
