"""Phase 4's candidate rule changes (evals/phase4/variants.py), on a made-up branched molecule.

A-B-C branches at C into D and E, so the torsions A-B-C-D and A-B-C-E share the central bond B-C.
"""

import importlib.util
import re
from itertools import combinations
from pathlib import Path
from types import SimpleNamespace

import pytest
from agent_test_data import measured, survey_of

from shaker import compare_bonded
from shaker.agent import Candidates, Policy, Run, Topology, digests
from shaker.agent.build import Action, estimate, set_angle_types
from shaker.agent.criteria import criteria
from shaker.agent.deciders import Question, RulesDecider
from shaker.agent.orchestrator import Orchestrator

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

    def run(self, *terms, off=(), angles=(), pairs=()):
        """
        A run with the bonds, these terms, the torsions in `off` not matching AA, and other CG `angles` and `pairs`, as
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
        cg["distances"] |= {n: [(*values, 1)] for n, values in dict(pairs).items()}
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


class TestPromptVariants:
    @pytest.mark.parametrize("name", variants.PROMPTS)
    def test_the_text_is_changed_and_restored(self, name):
        question = Question.at("D3", Branch().run().run(off=BOTH_OFF).policy)
        before, sha = digests.prompt(question), digests.prompts_sha256()
        variants.use([name])
        system, user = digests.prompt(question)
        assert system == before[0]
        for text, new in variants.PROMPTS[name]:
            assert text in before[1] and new in user
        assert user.endswith(digests.digest(question))
        assert digests.prompts_sha256() != sha
        variants.use([])
        assert digests.prompt(question) == before and digests.prompts_sha256() == sha

    @pytest.mark.parametrize("name", variants.PROMPTS)
    def test_it_is_the_same_for_every_molecule(self, name):
        for _, new in variants.PROMPTS[name]:
            assert not re.search(r"\b[PAD][0-9]{2,}\b", new)  # no candidate ID
            assert not re.search(r"\b[A-Z]{2,}[0-9]+\b(?!\))", new)  # nor a bead name
            for word in ("divide", "skill", "orchestrator", "survey"):
                assert word not in new.lower()
            assert max(len(line) for line in new.splitlines()) <= 105


class TestHeldApart:  # comparison 1, as code in the digest
    """A-C is an exempt close pair around B; the skip-bead angle A-C-D spans A-B-C, the angle across it."""

    FAR, NEAR = {"A-C": (6.5, 0.3)}, {"A-C": (4.4, 0.3)}
    SECTION = "Pairs HELD APART"

    @pytest.fixture(autouse=True)
    def close_pair(self, monkeypatch):
        monkeypatch.setitem(AA["distances"], "A-C", [(4.0, 0.15, 1), (4.9, 0.15, 1)])
        monkeypatch.setitem(AA["angles"], "A-C-D", [(90, 8, 1)])

    def shown(self, branch):
        """The user prompt with the variant, and the step its section gives for the pair, or None."""
        variants.use(["held_apart"])
        user = digests.prompt(Question.at("D3", branch.policy))[1]
        section = [p for p in user.split("\n\n") if p.startswith(self.SECTION)]
        if not section:
            return user, None
        [line] = section[0].splitlines()[1:]
        assert line.startswith(f"- {branch.id('AC')} A-C (AA 4.45 ")
        return user, line.split("Å): ")[1]

    def passes(self, branch, *step):
        return branch.policy.check([Action(a, branch.id(b), "-") for a, b in step]).ok

    def test_the_angle_across_it_comes_first(self):
        branch = Branch().run().run(pairs=self.FAR)
        user, step = self.shown(branch)
        abc, acd = branch.id("ABC"), branch.id("ACD")
        assert step.startswith(f"add_angle {abc} A-B-C, the angle across it")
        assert f"Don't add {acd}" in step
        [row] = [x for x in user.splitlines() if x.startswith(f"| {branch.id('AC')} |")]
        assert "HELD APART, exempt: " in row
        assert self.passes(branch, ("add_angle", "ABC"))

    def test_a_skip_bead_angle_makes_way_for_it(self):
        branch = Branch().run().run("ACD", pairs=self.FAR)
        _, step = self.shown(branch)
        assert f"with remove_term {branch.id('ACD')} in the same step" in step
        assert not self.passes(branch, ("add_angle", "ABC"))
        assert self.passes(branch, ("add_angle", "ABC"), ("remove_term", "ACD"))

    def test_the_bond_once_the_angle_was_tried(self):
        branch = Branch().run().run("ABC", pairs=self.FAR)
        _, step = self.shown(branch)
        assert step.startswith(f"add_1_3_bond {branch.id('AC')}")
        assert self.passes(branch, ("add_1_3_bond", "AC"))

    def test_without_such_a_pair_the_prompt_is_the_package_s(self):
        branch = Branch().run().run(off=BOTH_OFF, pairs=self.NEAR)
        question = Question.at("D3", branch.policy)
        before = digests.prompt(question)
        assert self.shown(branch) == (before[1], None)
        assert digests.prompt(question) == before

    def test_it_is_undone(self):
        question = Question.at("D3", Branch().run().run(pairs=self.FAR).policy)
        before = digests.prompt(question)
        variants.use(["held_apart"])
        assert self.SECTION in digests.prompt(question)[1]
        variants.use([])
        assert digests.prompt(question) == before

    def test_it_says_nothing_of_one_molecule(self):
        assert not re.search(r"\b[PAD][0-9]{2,}\b", variants.HELD_APART)
        assert not re.search(r"\b[A-Z]{2,}[0-9]+\b", variants.HELD_APART)


ACD_OFF = {"A-C-D": (120, 8)}


class TestSwap:  # comparison 1: what blocks a failing term's skip-bead angle makes way for it
    """The skip-bead angle A-C-D fails; it spans A-B-C, which is a term, and the 1-3 bond A-C holds that one's geometry."""

    @pytest.fixture(autouse=True)
    def skip_bead_angle(self, monkeypatch):
        monkeypatch.setitem(AA["distances"], "A-C", [(5.0, 0.2, 1)])
        monkeypatch.setitem(AA["angles"], "A-C-D", [(90, 8, 1)])

    def shown(self, branch, *also):
        """The user prompt with the variant, and the lines of its section, without the text above them."""
        variants.use(["swap", *also])
        user = digests.prompt(Question.at("D3", branch.policy))[1]
        section = [p for p in user.split("\n\n") if p.startswith("Swaps: ")]
        return user, section[0].splitlines()[1:] if section else []

    def test_it_lists_the_whole_step(self):
        branch = Branch().run().run("ABC", "AC", angles=ACD_OFF)
        user, [line] = self.shown(branch)
        abc, acd, ac = map(branch.id, ("ABC", "ACD", "AC"))
        assert line == (
            f"- for {acd} A-C-D: add_angle {acd}, remove_term {abc}. {ac} holds the geometry of {abc}."
        )
        [row] = [x for x in user.splitlines() if x.startswith(f"| {acd} | angle |")]
        assert row.endswith("| add_angle, in a swap (see Swaps) |")
        add, remove = Action("add_angle", acd, "-"), Action("remove_term", abc, "-")
        assert not branch.policy.check([add]).ok
        assert branch.policy.check([add, remove]).ok

    def test_not_without_the_1_3_bond(self):
        branch = Branch().run().run("ABC", angles=ACD_OFF)
        before = digests.prompt(Question.at("D3", branch.policy))[1]
        assert self.shown(branch) == (before, [])

    @pytest.mark.parametrize(("off", "swaps"), [(["A-B-C-D"], 1), ([], 0)])
    def test_a_dihedral_goes_with_an_angle_that_reaches_140(
        self, monkeypatch, off, swaps
    ):
        """It is removed if it fails; if the run reproduces it, the swap would cost it and isn't listed."""
        monkeypatch.setitem(AA["angles"], "A-B-C", [(125, 12, 1)])
        terms = ("ABC", "BCD", "AC", "BD", "ABCD")
        branch = Branch().run().run(*terms, off=off, angles=ACD_OFF)
        _, lines = self.shown(branch)
        assert len(lines) == swaps
        if swaps:
            assert f"remove_term {branch.id('ABCD')}." in lines[0]
            assert "can open towards 180°" in lines[0]

    def test_a_pair_held_apart_comes_first(self, monkeypatch):
        """Here B-D is an exempt close pair around C, held apart; with its 1-3 bond in place the swap is listed."""
        monkeypatch.setitem(AA["distances"], "B-D", [(4.0, 0.15, 1), (4.9, 0.15, 1)])
        apart = {"B-D": (6.5, 0.3)}
        branch = Branch().run().run("ABC", "AC", angles=ACD_OFF, pairs=apart)
        user, lines = self.shown(branch, "held_apart")
        assert not lines and "Pairs HELD APART" in user
        branch.run("ABC", "AC", "BCD", "BD", angles=ACD_OFF, pairs=apart)
        user, lines = self.shown(branch, "held_apart")
        assert len(lines) == 1
        assert user.index("Pairs HELD APART") < user.index("Swaps: ")

    def test_it_is_undone(self):
        branch = Branch().run().run("ABC", "AC", angles=ACD_OFF)
        question = Question.at("D3", branch.policy)
        before = digests.prompt(question)
        assert self.shown(branch)[1]
        variants.use([])
        assert digests.prompt(question) == before

    def test_it_says_nothing_of_one_molecule(self):
        assert not re.search(r"\b[PAD][0-9]{2,}\b", variants.SWAPS)
        assert not re.search(r"\b[A-Z]{2,}[0-9]+\b", variants.SWAPS)


@pytest.fixture
def capped(monkeypatch):
    """A-B-C stiff in AA (sd 2°), so its k is at the cap (R17), and too wide in a CG run with `WIDE`."""
    monkeypatch.setitem(AA["angles"], "A-B-C", [(100, 2, 1)])


WIDE = {"A-B-C": (100, 7)}


class TestBondAcrossCappedAngle:  # the fix order, R38 (user, 2026-12-24)
    NAME = "bond_across_capped_angle"

    def test_the_rules_have_nothing_left_without_it(self, capped):
        branch = Branch().run().run(*ANGLES, angles=WIDE)
        assert branch.policy.topology.find(tuple("ABC")).capped_from is not None
        assert branch.step() == []

    def test_a_failing_capped_angle_gets_the_1_3_bond_across_it(self, capped):
        variants.use([self.NAME])
        branch = Branch().run().run(*ANGLES, angles=WIDE)
        assert branch.step() == ["add_1_3_bond A-C"]

    def test_not_if_the_angle_passes_or_its_k_is_below_the_cap(self, capped):
        variants.use([self.NAME])
        assert Branch().run().run(*ANGLES).step() == []
        other = Branch().run().run(*ANGLES, angles={"B-C-D": (105, 30)})
        assert other.step() == ["scale_k B-C-D"]  # the fix order comes first

    def test_not_twice(self, capped):
        variants.use([self.NAME])
        branch = Branch().run().run(*ANGLES, "AC", angles=WIDE)
        assert "add_1_3_bond A-C" not in branch.step()

    def test_use_nothing_restores_the_fix_order(self, capped):
        variants.use([self.NAME])
        variants.use([])
        assert Branch().run().run(*ANGLES, angles=WIDE).step() == []


class TestAngleHeldByDistances:  # C3 (user, 2026-12-24)
    NAME = "angle_held_by_distances"

    @staticmethod
    def outcome(branch, changes_left=False):
        """The orchestrator's outcome after the branch's last run."""
        there = SimpleNamespace(
            candidates=branch.candidates,
            start=branch.start,
            runs=branch.runs,
            gates=[],
            state={"rerun_sets": []},
            p=SimpleNamespace(info={"profile": "dev"}),
        )
        checks = {c.id: c for c in Orchestrator._outcome(there, changes_left).checks}
        return checks["C3"]

    @staticmethod
    def settled(branch):
        return variants.settled_angles(branch.candidates, branch.start, branch.runs)

    def tried(self, **cg):
        """The 1-3 bond was tried beside the capped angle, and the angle still fails."""
        branch = Branch().run().run(*ANGLES, angles=WIDE)
        return branch.run(*ANGLES, "AC", **{"angles": WIDE, **cg})

    def test_it_fails_without_the_candidate(self, capped):
        check = self.outcome(self.tried())
        assert (check.status, check.terms) == ("fail", ["A-B-C"])

    def test_a_caveat_when_its_distances_pass_and_nothing_is_left(self, capped):
        variants.use([self.NAME])
        check = self.outcome(self.tried())
        assert check.status == "pass_justified" and check.passed
        [caveat] = [c for c in check.caveats if c.startswith("A-B-C ")]
        assert "its three distances pass, and no allowed change is left" in caveat

    def test_not_while_the_1_3_bond_is_allowed(self, capped):
        variants.use([self.NAME])
        branch = Branch().run().run(*ANGLES, angles=WIDE)
        assert "add_1_3_bond" in branch.policy.allowed(branch.id("AC"))
        assert self.settled(branch) == set()
        assert self.outcome(branch).status == "fail"

    def test_not_if_one_of_its_distances_fails(self, capped):
        variants.use([self.NAME])
        branch = self.tried(pairs={"A-C": (6.0, 0.5)})
        assert self.settled(branch) == set()
        assert self.outcome(branch).status == "fail"

    def test_another_failing_term_still_fails(self, capped):
        variants.use([self.NAME])
        check = self.outcome(self.tried(angles={**WIDE, "B-C-D": (140, 8)}))
        assert (check.status, check.terms) == ("fail", ["B-C-D"])
        assert any(c.startswith("A-B-C ") for c in check.caveats)

    def test_only_the_outcome_changes(self, capped):
        variants.use([self.NAME])
        branch = self.tried()
        self.outcome(branch)
        c3 = criteria(branch.candidates, branch.runs)[2]
        assert (c3.status, c3.terms) == ("fail", ["A-B-C"])  # the decider's view

    def test_use_nothing_restores_the_criterion(self, capped):
        variants.use([self.NAME])
        variants.use([])
        assert self.outcome(self.tried()).status == "fail"
