"""Phase 4's candidate rule changes (evals/phase4/variants.py), on a made-up branched molecule.

A-B-C branches at C into D and E, so the torsions A-B-C-D and A-B-C-E share the central bond B-C.
"""

import importlib.util
from itertools import combinations
from pathlib import Path

import pytest
from agent_test_data import measured, survey_of

from shaker import compare_bonded
from shaker.agent import Candidates, Policy, Run, Topology
from shaker.agent.build import Action, estimate, set_angle_types
from shaker.agent.deciders import Question, RulesDecider

SPEC = importlib.util.spec_from_file_location(
    "phase4_variants", Path(__file__).parents[1] / "evals" / "phase4" / "variants.py"
)
variants = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(variants)

BEADS = "ABCDE"
BONDS = ("AB", "BC", "CD", "CE")
ANGLES = ("ABC", "BCD", "BCE")
AA = {
    "distances": {
        **{f"{a}-{b}": [(9.0, 0.5, 1)] for a, b in combinations(BEADS, 2)},
        **{"-".join(pair): [(3.5, 0.3, 1)] for pair in BONDS},
    },
    "angles": {
        "A-B-C": [(100, 8, 1)],
        "B-C-D": [(105, 8, 1)],
        "B-C-E": [(110, 8, 1)],
        "D-C-E": [(120, 30, 1)],  # not stiff
    },
    "dihedrals": {"A-B-C-D": [(60, 20, 1)], "A-B-C-E": [(-120, 20, 1)]},
}
OFF = {"A-B-C-D": [(-60, 20, 1)], "A-B-C-E": [(120, 20, 1)]}
CLEAN = {"ok": True, "stages": {}}


@pytest.fixture(autouse=True)
def rules_after():
    yield
    variants.use([])


class Branch:
    """The branched molecule, its candidates and its runs so far."""

    def __init__(self):
        self.candidates = Candidates(survey_of(*BONDS, beads=BEADS), measured(**AA))
        self.start = Topology("MOL", {b: {} for b in BEADS})
        self.runs = []

    def id(self, beads):
        return self.candidates.find(beads).id

    def run(self, *terms, off=(), angles=()):
        """
        A run with the bonds, these terms, the torsions in `off` not matching AA, and other CG `angles`, as
        ``{"A-B-C": (mean, sd)}``.
        """
        top = Topology("MOL", self.start.beads)
        kinds = {2: "bond", 3: "angle", 4: "proper"}
        for beads in (*BONDS, *terms):
            top.add(
                estimate(
                    self.candidates, self.candidates.find(beads), kinds[len(beads)]
                )
            )
        set_angle_types(top, self.candidates, 1)
        cg = {kind: dict(found) for kind, found in AA.items()}
        cg["dihedrals"] |= {name: OFF[name] for name in off}
        cg["angles"] |= {name: [(*values, 1)] for name, values in dict(angles).items()}
        comparison = compare_bonded(measured(**AA), measured(**cg))
        self.runs.append(Run(top, comparison, CLEAN))
        return self

    @property
    def policy(self):
        return Policy(self.candidates, self.start, self.runs)

    def step(self):
        """The RulesDecider's D3 step, as "action A-B-C-D"."""
        answer = RulesDecider().decide(Question.at("D3", self.policy))
        return [
            f"{a['action']} {self.candidates[a['target']].name}"
            for a in answer["actions"]
            if a["action"] != "no_change"
        ]


BOTH_OFF = ["A-B-C-D", "A-B-C-E"]


class TestOneProperPerStep:  # comparison 2, R27
    def test_the_rules_add_both_without_it(self):
        branch = Branch().run().run(*ANGLES, off=BOTH_OFF)
        assert branch.step() == ["add_proper A-B-C-D", "add_proper A-B-C-E"]

    def test_two_on_one_central_bond_are_refused(self):
        variants.use(["one_proper_per_step"])
        branch = Branch().run().run(*ANGLES, off=BOTH_OFF)
        both = [Action("add_proper", branch.id(b), "-") for b in ("ABCD", "ABCE")]
        verdict = branch.policy.check(both)
        [finding] = verdict.errors
        assert str(finding) == (
            "R27 A-B-C-D, A-B-C-E: 2 propers on the central bond B-C in one step: add one, "
            "and another only in a later step, if its torsion still fails then"
        )
        assert verdict.topology is None
        assert branch.policy.check(both[:1]).ok and branch.policy.check(both[1:]).ok
        assert set(branch.policy.allowed(both[1].target)) >= {"add_proper"}

    def test_the_rules_add_one_then_the_other_if_it_still_fails(self):
        variants.use(["one_proper_per_step"])
        branch = Branch().run().run(*ANGLES, off=BOTH_OFF)
        assert branch.step() == ["add_proper A-B-C-D"]
        assert Branch().run().run(*ANGLES, "ABCD", off=["A-B-C-E"]).step() == [
            "add_proper A-B-C-E"
        ]
        assert Branch().run().run(*ANGLES, "ABCD").step() == []  # fixed by the first

    def test_use_nothing_restores_the_rules(self):
        variants.use(["one_proper_per_step"])
        variants.use([])
        branch = Branch().run().run(*ANGLES, off=BOTH_OFF)
        assert len(branch.step()) == 2


class TestOneProperPerBond:  # comparison 2, R27 (user, 2026-12-21)
    def test_none_beside_one_the_bond_holds(self):
        variants.use(["one_proper_per_bond"])
        branch = Branch().run().run(*ANGLES, "ABCD", off=["A-B-C-E"])
        second = Action("add_proper", branch.id("ABCE"), "-")
        [finding] = branch.policy.check([second]).errors
        assert str(finding) == (
            "R27 A-B-C-E: the central bond B-C holds a proper already (A-B-C-D): "
            "one proper per central bond"
        )
        swap = Action("remove_term", branch.id("ABCD"), "-")
        assert branch.policy.check([swap, second]).ok

    def test_two_at_once_are_refused(self):
        variants.use(["one_proper_per_bond"])
        branch = Branch().run().run(*ANGLES, off=BOTH_OFF)
        both = [Action("add_proper", branch.id(b), "-") for b in ("ABCD", "ABCE")]
        [finding] = branch.policy.check(both).errors
        assert (
            finding.message
            == "2 propers on the central bond B-C: one proper per central bond"
        )
        assert branch.policy.check(both[:1]).ok

    def test_the_rules_add_one_and_never_the_other(self):
        variants.use(["one_proper_per_bond"])
        assert Branch().run().run(*ANGLES, off=BOTH_OFF).step() == [
            "add_proper A-B-C-D"
        ]
        still = Branch().run().run(*ANGLES, "ABCD", off=["A-B-C-E"])
        assert "add_proper" not in still.policy.allowed(still.id("ABCE"))
        assert "add_proper A-B-C-E" not in still.step()
        variants.use(["one_proper_per_step"])
        assert still.step() == ["add_proper A-B-C-E"]


class TestNoStandInNear180:  # R22 (user, 2026-12-23)
    """The 1-3 bond A-C stands in for the angle A-B-C of the torsion A-B-C-D."""

    WIDE, NARROW = {"A-B-C": (130, 14)}, {"A-B-C": (130, 8)}  # mean + 3 sd: 172, 154

    def test_an_angle_near_180_has_to_be_a_term(self):
        branch = Branch().run().run("AC", "BCD", off=["A-B-C-D"], angles=self.WIDE)
        proper = Action("add_proper", branch.id("ABCD"), "-")
        angle = Action("add_angle", branch.id("ABC"), "-")
        assert branch.policy.check([proper]).ok  # R22 as it is
        variants.use(["no_stand_in_near_180"])
        verdict = branch.policy.check([proper])
        [finding] = verdict.errors
        assert str(finding) == (
            f"R22 A-B-C-D, A-B-C: the angle {angle.target} came near 180° in the last run, where a dihedral "
            "through it is unstable; a 1-3 bond doesn't prevent that: the dihedral needs "
            f"{angle.target} itself as a term"
        )
        assert verdict.topology is None
        assert "add_proper" not in branch.policy.allowed(proper.target)
        assert "add_proper A-B-C-D" not in branch.step()
        assert branch.policy.check([angle, proper]).ok

    def test_one_that_stays_away_may_be_replaced(self):
        variants.use(["no_stand_in_near_180"])
        branch = Branch().run().run("AC", "BCD", off=["A-B-C-D"], angles=self.NARROW)
        assert branch.policy.check([Action("add_proper", branch.id("ABCD"), "-")]).ok

    def test_a_dihedral_that_was_there_blocks_nothing(self):
        variants.use(["no_stand_in_near_180"])
        branch = Branch().run().run("AC", "BCD", "ABCD", angles=self.WIDE)
        assert branch.policy.check([Action("add_angle", branch.id("BCE"), "-")]).ok
