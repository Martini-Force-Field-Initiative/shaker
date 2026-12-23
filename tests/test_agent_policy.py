"""Tests for shaker/agent/policy.py: an accepted and a rejected case per rule.

The molecule is the chain A-B-C-D-E-F with made-up distributions. A test says
which terms each past run had and where its CG distributions differ from AA.
"""

from itertools import combinations

import pytest
from agent_test_data import CHAIN, MOLECULES, Molecule, measured, survey_of

from shaker import compare_bonded
from shaker.agent import (
    Action,
    Candidates,
    Exclusion,
    Policy,
    Run,
    Site,
    Term,
    Topology,
    check_frame,
    policy,
)
from shaker.agent.build import ADDED, estimate, set_angle_types

AA = {
    "distances": {
        **{f"{a}-{b}": [(9.0, 0.5, 1)] for a, b in combinations("ABCDEF", 2)},
        **{pair: [(3.5, 0.3, 1)] for pair in ("A-B", "B-C", "C-D", "D-E", "E-F")},
        "A-C": [(5.0, 0.2, 1)],
        "B-D": [(5.2, 0.2, 1)],
    },
    "angles": {
        "A-B-C": [(100, 8, 1)],
        "B-C-D": [(105, 8, 1)],
        "C-D-E": [(150, 8, 1)],  # reaches 140°
        "D-E-F": [(110, 20, 1)],  # not stiff
        "A-C-D": [(90, 8, 1)],  # skips B
    },
    "dihedrals": {
        "A-B-C-D": [(60, 20, 1)],
        "B-C-D-E": [(0, 1000, 1)],  # flat
        "C-D-E-F": [(60, 50, 1)],  # borderline
    },
}
OFF = {  # CG distributions that don't match AA: ✗ and mean-off
    "A-B": [(4.2, 0.3, 1)],
    "A-C": [(4.0, 0.2, 1)],
    "B-D": [(4.0, 0.2, 1)],
    "A-B-C": [(70, 8, 1)],
    "B-C-D": [(70, 8, 1)],
    "A-B-C-D": [(-60, 20, 1)],
}
KIND = {2: "distances", 3: "angles", 4: "dihedrals"}
BONDS = ("AB", "BC", "CD", "DE", "EF")


def connect(top, *without):
    """Add plain bonds along the chain where nothing joins two neighbours yet."""
    for beads in BONDS:
        if beads not in without and top.find(beads) is None:
            top.add(Term("bond", beads, 1, 0.35, k=5000))
    return top


class Chain:
    """The molecule, its candidates and its runs so far."""

    def __init__(self, survey=CHAIN, **other_aa):
        self.aa = {kind: terms | other_aa.get(kind, {}) for kind, terms in AA.items()}
        self.candidates = Candidates(survey, measured(**self.aa))
        self.start = Topology("MOL", {b: {} for b in survey["neighbours"]})
        self.runs = []

    def topology(self, *terms):
        """The beads' bonds and these terms, e.g. "ABC", "ABCD" or ("improper", "ABCD")."""
        top = Topology("MOL", self.start.beads, units=self.start.units)
        top.sites = list(self.start.sites)
        kinds = {2: "bond", 3: "angle", 4: "proper"}
        for t in (*BONDS, *terms):
            kind, beads = (kinds[len(t)], t) if isinstance(t, str) else t
            top.add(estimate(self.candidates, self.candidates.find(beads), kind))
        set_angle_types(top, self.candidates, 1)
        return top

    def run(self, *terms, off=(), stable=True):
        """Add a run with these terms, in which the terms in `off` don't match AA."""
        cg = {kind: dict(found) for kind, found in self.aa.items()}
        for name in off:
            cg[KIND[len(name.split("-"))]][name] = OFF[name]
        comparison = compare_bonded(measured(**self.aa), measured(**cg))
        top = terms[0] if terms and isinstance(terms[0], Topology) else None
        result = {"ok": stable}
        self.runs.append(Run(top or self.topology(*terms), comparison, result))
        return self

    def check(self, *actions, stage=None):
        """("add_angle", "ABC"), ... for the next iteration, at its own stage or `stage`."""
        todo = [
            Action(a[0], self.candidates.find(a[1]).id, a[2] if len(a) > 2 else "why")
            for a in actions
        ]
        return Policy(self.candidates, self.start, self.runs, stage).check(todo)

    def errors(self, *actions, stage=None):
        """The rules that the step breaks."""
        verdict = self.check(*actions, stage=stage)
        assert (verdict.topology is None) == bool(verdict.errors)
        return {e.rule for e in verdict.errors}


def later(*terms, off=(), runs=3, **other_aa):
    """The molecule after `runs` equal runs, so the next iteration is `runs` + 1."""
    chain = Chain(**other_aa)
    for _ in range(runs):
        chain.run(*terms, off=off)
    return chain


class TestVerdict:
    def test_accepted(self):
        chain = later(runs=2)
        verdict = chain.check(("add_angle", "ABC"))
        assert verdict.ok and verdict.topology.find("ABC")
        assert chain.runs[-1].topology.find("ABC") is None

    def test_nothing_to_do(self):
        chain = later(runs=2)
        assert chain.check().topology == chain.runs[-1].topology

    def test_one_bad_action_rejects_the_whole_step(self):
        verdict = later(runs=2).check(("add_angle", "ABC"), ("add_proper", "BCDE"))
        assert verdict.topology is None
        assert [str(e) for e in verdict.errors] == [
            "R24 B-C-D-E: flat torsion: no clear minima in AA"
        ]

    @pytest.mark.parametrize(
        "action, target, message",
        [
            ("add_tabulated", "A01", "unknown action"),  # R34
            ("add_angle", "A99", "no candidate with this ID"),
            ("add_angle", "P01", "is for angles, not for pairs"),
            ("remove_term", "A01", "no such term"),
            ("shift_ref", "A01", "no such term"),
            ("add_bond", "P01", "already a term"),
        ],
    )
    def test_requests_that_make_no_sense(self, action, target, message):
        chain = later(runs=2)
        verdict = Policy(chain.candidates, chain.start, chain.runs).check(
            [Action(action, target, "why")]
        )
        [error] = verdict.errors
        assert error.rule == "invalid" and message in error.message

    def test_the_same_twice(self):
        chain = later("ABC", "BCD", runs=2)
        assert chain.errors(("add_proper", "ABCD"), ("add_improper", "ABCD")) == {
            "invalid"
        }
        assert chain.errors(("remove_term", "ABC"), ("remove_term", "ABC")) == {
            "invalid"
        }
        assert chain.errors(("remove_term", "ABC"), ("scale_k", "ABC")) == {"invalid"}

    def test_old_problems_are_warnings(self):
        chain = Chain()
        top = chain.topology("ABC")
        top.find("ABC").k = 300.0
        verdict = chain.run(top).run(top).check(("add_angle", "BCD"))
        assert verdict.ok
        assert "R17" in {w.rule for w in verdict.warnings}


def test_no_action_carries_a_number():  # R13, R34
    assert set(Action.__dataclass_fields__) == {"action", "target", "reason"}
    assert {kind for kind, _ in ADDED.values()} == {
        "bond",
        "angle",
        "proper",
        "improper",
    }


class TestStages:
    def test_iteration1(self):  # R05
        chain = Chain()
        assert chain.errors(*(("add_bond", b) for b in BONDS)) == set()
        assert chain.errors(("add_angle", "ABC")) == {"R05"}
        assert chain.errors(("add_proper", "ABCD")) == {"R05"}
        assert "R02" in chain.errors(("add_exclusion", "AC"))

    def test_bonds_join_neighbours(self):  # R19
        assert Chain().errors(("add_bond", "AC")) == {"R19"}

    def test_iteration2_adds_its_set(self):  # R05, S07, S15
        chain = Chain().run(off=["A-B-C", "A-C"])
        assert chain.errors(("add_angle", "ABC")) == set()
        assert chain.errors(("add_angle", "ABC"), ("add_angle", "BCD")) == {"R05"}
        assert chain.errors(("add_angle", "ABC"), ("add_proper", "ABCD")) == {"R05"}

    def test_iteration2_adds_all_of_it(self):  # M13
        chain = Chain().run(off=["A-B-C", "B-C-D"])
        verdict = chain.check(("add_angle", "ABC"))
        assert [(e.rule, e.terms) for e in verdict.errors] == [("S07", ["B-C-D"])]
        assert chain.errors(("add_angle", "ABC"), ("add_angle", "BCD")) == set()

    def test_iteration2_can_correct_a_bond(self):
        chain = Chain().run(off=["A-B"])
        assert chain.errors(("shift_ref", "AB")) == set()

    def test_iteration2_without_a_comparison(self):
        chain = Chain()
        chain.runs.append(Run(chain.topology(), None, {"ok": False}))
        assert chain.errors(("add_angle", "ABC")) == {"R05"}

    def test_one_angle_per_geometry_in_iteration2(self):  # R20, R21
        survey = survey_of("AB", "BC", "BD", "CD", "DE", "EF")
        angles = {
            "A-B-C": [(100, 5, 1)],
            "A-B-D": [(105, 8, 1)],
            "B-D-E": [(90, 30, 1)],
        }
        chain = Chain(survey, angles=angles)
        top = connect(Topology("MOL", chain.start.beads))
        cg = {**chain.aa, "angles": {**chain.aa["angles"], "A-B-C": [(60, 5, 1)]}}
        cg["angles"]["A-B-D"] = [(60, 5, 1)]
        cg["angles"]["B-C-D"] = [(60, 5, 1)]
        comparison = compare_bonded(measured(**chain.aa), measured(**cg))
        chain.runs.append(Run(top, comparison))
        stiffer, other = ("add_angle", "ABC"), ("add_angle", "ABD")
        rest = ("add_angle", "BCD")
        assert chain.errors(stiffer, rest) == set()
        assert chain.errors(stiffer, other, rest) == {"R20"}
        verdict = chain.check(other, rest)
        assert [(w.rule, w.terms) for w in verdict.warnings] == [("R21", ["A-B-C"])]

    def test_skip_bead_terms_from_iteration3(self):  # R20, R28
        assert "R28" in later(runs=1).errors(("add_angle", "ACD"))
        assert later(runs=2).errors(("add_angle", "ACD")) == set()

    def test_multimodal_terms_from_iteration3(self):  # R32, M35
        two_peaks = {"angles": {"A-B-C": [(80, 5, 0.6), (110, 5, 0.4)]}}
        # even across a distorted close pair
        chain = later(runs=1, off=["A-C"], **two_peaks)
        assert chain.errors(("add_angle", "ABC")) == {"R32"}
        assert later(runs=2, **two_peaks).errors(("add_angle", "ABC")) == set()

    def test_multimodal_bonds_too(self):  # R32
        chain = Chain(distances={"A-B": [(3.0, 0.2, 0.5), (4.5, 0.2, 0.5)]})
        assert chain.errors(("add_bond", "AB")) == {"R32"}

    def test_ten_iterations(self):  # S10
        assert later(runs=9).errors(("add_angle", "ABC")) == set()
        assert later(runs=10).errors(("add_angle", "ABC")) == {"S10"}


class TestNextStageEarly:  # M44: nothing left at an iteration's stage
    def test_iteration2_takes_the_rules_of_iteration3(self):  # R05, R28, S07
        chain = Chain().run(off=["A-B-C"])  # A-B-C is the iteration-2 set
        skip, dihedral = ("add_angle", "ACD"), ("add_proper", "ABCD")
        assert chain.errors(skip) == {"R28"}
        assert chain.errors(skip, stage=3) == set()  # and A-B-C needn't go in
        assert chain.errors(("add_angle", "BCD"), stage=3) == set()
        assert (
            chain.errors(("add_angle", "ABC"), ("add_angle", "BCD"), dihedral, stage=3)
            == set()
        )

    def test_iteration2_angles_are_s07_only_at_stage_2(self):
        chain = Chain().run(off=["A-B-C"])
        rules = [
            chain.check(("add_angle", "ABC"), stage=stage).topology.find("ABC").changes
            for stage in (2, 3)
        ]
        assert [(c[-1].iteration, c[-1].rule) for c in rules] == [
            (2, "S07"),
            (2, "S08"),
        ]

    def test_borderline_torsion_at_iteration3(self):  # R24
        angles, borderline = ("BCD", "CDE", "DEF"), ("add_proper", "CDEF")
        chain = later(*angles, runs=2)
        assert chain.errors(borderline) == {"R24"}
        assert chain.errors(borderline, stage=4) == set()
        assert chain.errors((*borderline, ""), stage=4) == {"R24"}

    def test_exclusions_and_s06_follow_the_stage(self):  # R02, S06
        chain = later(runs=1)
        verdict = chain.check(("add_angle", "ABC"), stage=3)
        assert [w.rule for w in verdict.warnings] == ["S06"]
        assert chain.check(("add_angle", "ABC")).warnings == []

    def test_never_an_earlier_stage(self):
        chain = later(runs=2)
        with pytest.raises(ValueError, match="stage 2"):
            Policy(chain.candidates, chain.start, chain.runs, stage=2)

    def test_the_iteration_limit_stays(self):  # S10
        assert later(runs=10).errors(("add_angle", "ABC"), stage=11) == {"S10"}


class TestConstraints:
    def chain(self, *constraints, terms=(), without=()):
        """After two runs, with these constraints and bonds to the other beads."""
        chain = Chain()
        top = Topology("MOL", chain.start.beads)
        for beads in constraints:
            top.add(Term("constraint", beads, 1, 0.35))
        for beads in terms:
            top.add(estimate(chain.candidates, chain.candidates.find(beads), "angle"))
        connect(top, *without)
        return chain.run(top).run(top)

    def stiff(self, *constraints, terms=(), pair="AB"):
        """As `chain`, but `pair` is so sharp in AA that it becomes a constraint."""
        name = "-".join(pair)
        chain = Chain(distances={name: [(3.5, 0.01, 1)]})
        chain.runs = self.chain(*constraints, terms=terms, without=[pair]).runs
        return chain

    def test_four_per_bead(self):  # R11
        assert self.stiff("BC", "BD", "BE").errors(("add_bond", "AB")) == set()
        assert self.stiff("BC", "BD", "BE", "BF").errors(("add_bond", "AB")) == {"R11"}

    def test_the_same_geometry_twice(self):  # R10
        five = ("AC", "AD", "AE", "BC", "BD", "BE", "CD", "CE", "DE")
        assert self.stiff(*five[:-1]).errors(("add_bond", "AB")) == set()
        assert self.stiff(*five).errors(("add_bond", "AB")) == {"R10"}

    def test_no_angle_in_a_constraint_triangle(self):  # R18
        assert self.chain("AB", "BC").errors(("add_angle", "ABC")) == set()
        assert self.chain("AB", "BC", "AC").errors(("add_angle", "ABC")) == {"R18"}
        # whichever of the two comes last
        assert self.stiff("BC", "AC", terms=["ABC"]).errors(("add_bond", "AB")) == {
            "R18"
        }

    def test_a_bond_scaled_into_a_constraint(self):  # R08, R11
        chain = Chain()
        top = Topology("MOL", chain.start.beads)
        for beads in ("BC", "BD", "BE", "BF"):
            top.add(Term("constraint", beads, 1, 0.35))
        top.add(Term("bond", "AB", 1, 0.35, k=20000))
        chain.run(top).run(top)
        record = next(r for r in chain.runs[-1].comparison if r["term"] == "A-B")
        record["sd"] = 2 * record["ref_sd"]
        assert chain.errors(("scale_k", "AB")) == {"R11"}

    def test_not_on_a_virtual_site(self):  # X04
        chain = self.stiff("BC")
        top = chain.runs[-1].topology
        top.add(Site("A", "virtual_sitesn", 3, ["C", "D"], [0.5, 0.5]))
        assert chain.errors(("add_bond", "AB")) == set()  # stays a bond
        top.add(Term("constraint", "AB", 1, 0.35))
        rules = [f.rule for f in policy._constraint_findings(top)]
        assert rules == ["X04"]


class TestClosePairs:
    """R19 and R02: angle first, then a 1-3 bond, an exclusion last."""

    def test_1_3_bond_after_an_angle_that_fails(self):  # R15, R19
        bond = ("add_1_3_bond", "AC")
        assert later(off=["A-C"]).errors(bond) == {"R19"}
        assert later("ABC", off=["A-C"]).errors(bond) == set()
        assert later("ABC").errors(bond) == {"R19"}  # the angle holds it
        # it failed before but holds the pair now
        assert later("ABC", off=["A-C"]).run("ABC").errors(bond) == {"R19"}
        # it held the pair, which is only off since the angle was removed
        assert later("ABC").run(off=["A-C"]).errors(bond) == {"R19"}
        # the angle has to be there in an earlier run
        both = later(off=["A-C"]).errors(("add_angle", "ABC"), bond)
        assert both == {"R19"}

    def test_1_3_bond_if_the_angle_was_capped(self):  # R19
        stiff = {"angles": {"A-B-C": [(100, 2, 1)]}}
        chain = later("ABC", **stiff)
        assert chain.runs[-1].topology.find("ABC").capped_from
        assert chain.errors(("add_1_3_bond", "AC")) == set()

    def test_neighbours_are_no_1_3_pair(self):
        chain = Chain()
        top = Topology("MOL", chain.start.beads)
        chain.run(top).run(top)
        assert chain.errors(("add_1_3_bond", "AB")) == {"R19"}

    def test_exclusion_after_both(self):  # R02
        exclusion = ("add_exclusion", "AC")
        assert later(off=["A-C"]).errors(exclusion) == {"R02"}
        assert later("ABC", off=["A-C"]).errors(exclusion) == {"R02"}
        chain = later("ABC", "AC", off=["A-C"])
        assert chain.errors(exclusion) == {"R02"}  # still bonded
        assert chain.errors(("remove_term", "AC"), exclusion) == set()
        assert chain.errors(("remove_term", "AC"), (*exclusion, " ")) == {"R02"}

    def test_exclusions_from_iteration3(self):  # R02
        step = ("remove_term", "AC"), ("add_exclusion", "AC")
        assert later("ABC", "AC", off=["A-C"], runs=2).errors(*step) == set()
        assert later("ABC", "AC", off=["A-C"], runs=1).errors(*step) == {"R02"}

    def test_no_exclusion_for_a_pair_that_is_right_now(self):  # R02
        chain = later("ABC", "AC", off=["A-C"]).run("ABC")
        assert chain.errors(("add_exclusion", "AC")) == {"R02"}

    def test_not_twice(self):
        chain = later("ABC", "AC", off=["A-C"])
        top = chain.topology("ABC")
        top.add(Exclusion("AC"))
        chain.run(top, off=["A-C"])
        assert chain.errors(("add_exclusion", "AC")) == {"invalid"}


class TestDihedrals:
    def test_not_without_its_angles(self):  # R22
        proper, improper = ("add_proper", "ABCD"), ("add_improper", "ABCD")
        for dihedral in (proper, improper):
            assert later("ABC", "BCD").errors(dihedral) == set()
            assert later("ABC").errors(dihedral) == {"R22"}
            assert later("ABC").errors(dihedral, ("add_angle", "BCD")) == set()

    def test_a_1_3_bond_replaces_an_angle(self):  # R22
        assert later("ABC", "BD").errors(("add_proper", "ABCD")) == set()
        # two neighbouring beads without a bond between them don't
        survey = survey_of("AB", "BC", "CD", "BD", "DE", "EF")
        chain = Chain(survey)
        chain.run("ABC").run("ABC")
        assert chain.errors(("add_proper", "ABCD")) == {"R22"}

    def test_what_a_dihedral_needs_stays(self):  # R22
        chain = later("ABC", "BCD", "ABCD")
        assert chain.errors(("remove_term", "ABC")) == {"R22"}
        assert chain.errors(("remove_term", "ABC"), ("remove_term", "ABCD")) == set()
        assert later("ABC", "BD", "ABCD").errors(("remove_term", "BD")) == {"R22"}

    def test_by_the_peaks(self):  # R24
        angles = ("BCD", "CDE", "DEF")
        assert later(*angles).errors(("add_proper", "BCDE")) == {"R24"}  # flat
        borderline = ("add_proper", "CDEF")
        assert later(*angles, runs=2).errors(borderline) == {"R24"}
        assert later(*angles, runs=3).errors(borderline) == set()
        assert later(*angles, runs=3).errors((*borderline, "")) == {"R24"}

    def test_angles_near_180_are_type_10(self):  # R16, R25, S09
        chain = later("BCD", "CDE")
        verdict = chain.check(("add_improper", "BCDE"))
        assert verdict.ok and verdict.topology.find("CDE").funct == 10
        # a topology that comes from elsewhere
        top = verdict.topology
        top.find("CDE").funct = 1
        assert {f.rule for f in self.findings(chain, top)} == {"R16"}

    def findings(self, chain, top):
        return Policy(chain.candidates, chain.start)._topology(top)

    def test_skip_bead_dihedral(self):  # R31
        more = {
            "angles": {"A-C-E": [(100, 8, 1)], "C-E-F": [(100, 8, 1)]},
            "dihedrals": {"A-C-E-F": [(60, 20, 1)]},
        }
        add = [("add_angle", "ACE"), ("add_angle", "CEF"), ("add_proper", "ACEF")]
        assert later(**more).errors(*add) == set()
        more["angles"]["C-E-F"] = [(145, 8, 1)]
        assert later(**more).errors(*add) == {"R31"}
        del more["angles"]["C-E-F"]
        verdict = later(**more).check(add[2])
        assert "measure its angle C-E-F" in verdict.errors[0].message

    def test_skip_bead_or_chain_angle(self):  # R30
        skip = ("add_angle", "ACD")
        assert later().errors(skip) == set()
        assert later("BCD").errors(skip) == {"R30"}
        assert later("BCD").errors(skip, ("remove_term", "BCD")) == set()

    def test_the_refusal_names_both_sides(self):  # R30
        found = Chain().candidates
        acd, abc, bcd = (found.find(beads).id for beads in ("ACD", "ABC", "BCD"))
        [error] = later("BCD").check(("add_angle", "ACD")).errors
        assert error.terms == ["A-C-D", "B-C-D"]
        assert error.message == (
            f"the skip-bead angle {acd} spans the chain angle {bcd} (the same "
            "geometry): keep the skip-bead angle or the chain angle, not both"
        )
        [error] = (
            later().check(*(("add_angle", b) for b in ("ACD", "ABC", "BCD"))).errors
        )
        assert error.terms == ["A-C-D", "A-B-C", "B-C-D"]
        assert f"spans the chain angles {abc}, {bcd} (" in error.message
        assert error.message.endswith("or the chain angles, not both")


class TestCorrections:
    def test_shift_only_what_is_off(self):  # R35
        shift = ("shift_ref", "ABC")
        assert later("ABC", off=["A-B-C"]).errors(shift) == set()
        chain = later("ABC")
        record = next(r for r in chain.runs[-1].comparison if r["term"] == "A-B-C")
        record["delta"] = 2.0  # within one AA sd
        assert chain.errors(shift) == {"R35"}
        proper = later("ABC", "BCD", "ABCD", off=["A-B-C-D"])
        assert proper.errors(("shift_ref", "ABCD")) == {"R35"}

    def test_shift_at_the_limit(self):  # R35
        chain = later("ABC", off=["A-B-C"])
        chain.runs[-1].topology.find("ABC").ref = 180.0
        verdict = chain.check(("shift_ref", "ABC"))
        assert [e.rule for e in verdict.errors] == ["R35"]
        assert "changes nothing" in verdict.errors[0].message

    def test_a_multimodal_term_has_no_mean_to_match(self):  # R32
        two_peaks = {"angles": {"A-B-C": [(100, 5, 0.6), (130, 5, 0.4)]}}
        chain = later("ABC", off=["A-B-C"], **two_peaks)
        assert chain.errors(("shift_ref", "ABC")) == {"R32"}

    def test_scaling(self):  # R36, R17
        chain = later("ABC", "BCD", "ABCD")
        record = next(r for r in chain.runs[-1].comparison if r["term"] == "A-B-C")
        record["sd"] = 1.2 * record["ref_sd"]
        assert chain.errors(("scale_k", "ABC")) == set()
        assert chain.errors(("scale_k", "ABCD")) == {"R36"}
        chain.runs[-1].topology.find("ABC").k = 250.0
        assert chain.errors(("scale_k", "ABC")) == {"R17"}  # changes nothing
        record["sd"] = record["ref_sd"]
        assert chain.errors(("scale_k", "ABC")) == {"R36"}  # nothing to change

    def test_a_constraint_has_no_k(self):  # R36
        chain = later(distances={"A-B": [(3.5, 0.01, 1)]})
        assert chain.errors(("scale_k", "AB")) == {"R36"}

    def test_after_a_run_without_a_comparison(self):
        chain = later("ABC")
        chain.runs.append(Run(chain.topology("ABC"), None, {"ok": False}))
        assert chain.errors(("shift_ref", "ABC")) == {"R35"}
        assert chain.errors(("scale_k", "ABC")) == {"R36"}

    def test_not_on_an_angle_the_step_estimates_again(self):  # R16
        more = {"angles": {"B-C-D": [(130, 10, 1)]}}
        chain = later("ABC", "BCD", off=["B-C-D"], **more)
        shift, dihedral = ("shift_ref", "BCD"), ("add_proper", "ABCD")
        assert chain.errors(shift) == chain.errors(dihedral) == set()
        assert chain.errors(shift, dihedral) == {"R35"}

    def test_the_refusal_names_the_dihedral_that_switches_it(self):  # R16, R40
        more = {"angles": {"B-C-D": [(130, 10, 1)]}}
        abcd = Chain(**more).candidates.find("ABCD").id
        shift = ("shift_ref", "BCD")
        added = later("ABC", "BCD", off=["B-C-D"], **more)
        [error] = added.check(shift, ("add_proper", "ABCD")).errors
        assert error.message.startswith(
            f"adding {abcd} runs a dihedral through it, so the same step makes it type 10"
        )
        removed = later("ABC", "BCD", "ABCD", off=["B-C-D"], **more)
        assert removed.runs[-1].topology.find("BCD").funct == 10
        remove = ("remove_term", "ABCD")
        assert removed.errors(shift) == removed.errors(remove) == set()
        [error] = removed.check(shift, remove).errors
        assert error.rule == "R35"
        assert error.message == (
            f"removing {abcd} leaves no dihedral through it, so the same step makes it "
            "type 1 and estimates it again from AA; correct it after the next run"
        )

    def test_type_10_as_a_repair(self):  # R16, M34
        ten = ("set_type10", "ABC")
        chain = later("ABC", "BCD", "ABCD")
        assert chain.errors(ten) == {"R16"}  # the run was stable
        chain.runs[-1].result = None  # stability unknown
        assert chain.errors(ten) == {"R16"}
        chain.run("ABC", "BCD", "ABCD", stable=False)
        assert chain.errors(ten) == set()
        assert chain.errors(ten, ("remove_term", "ABCD")) == {"R16"}
        assert chain.errors(("set_type10", "AB")) == {"R16"}

    def test_warning_for_what_the_run_reproduces(self):  # S06
        assert [w.rule for w in later().check(("add_angle", "ABC")).warnings] == ["S06"]
        missed = later(off=["A-B-C"]).check(("add_angle", "ABC"))
        assert missed.warnings == []


class TestOscillation:  # S16, M42, M46
    @staticmethod
    def chain(*values, value="ref", off=None):
        """
        Runs in which A-B-C's reference (or k) had these values (None: no
        term), and in which A-B-C is off: in the runs `off`, by default the last.
        """
        chain = Chain()
        off = {len(values) - 1} if off is None else set(off)
        for n, x in enumerate(values):
            top = chain.topology(*(() if x is None else ("ABC",)))
            if x is not None:
                setattr(top.find("ABC"), value, x)
            chain.run(top, off=["A-B-C"] if n in off else ())
        return chain

    def test_a_reference_changes_direction_once(self):
        shift = ("shift_ref", "ABC")  # up: CG 70° for AA 100°
        assert self.chain(100, 95, 90).errors(shift) == set()  # down, down, up
        assert self.chain(100, 105, 95).errors(shift) == {"S16"}  # up, down, up
        rules = self.chain(100, 105, 95)
        allowed = Policy(rules.candidates, rules.start, rules.runs).allowed
        assert "shift_ref" not in allowed(rules.candidates.find("ABC").id)

    def test_a_k_changes_direction_once(self):
        chain = self.chain(50.0, 60.0, 40.0, value="k")
        record = next(r for r in chain.runs[-1].comparison if r["term"] == "A-B-C")
        record["sd"] = 1.2 * record["ref_sd"]  # up
        assert chain.errors(("scale_k", "ABC")) == {"S16"}
        record["sd"] = 0.8 * record["ref_sd"]  # down
        assert chain.errors(("scale_k", "ABC")) == set()

    def test_moves_count_from_the_last_estimate(self):
        # Removed and added again: its values came from AA again (in a run that the
        # policy didn't check), so only the move since counts.
        assert self.chain(100, 105, None, 95, 90).errors(("shift_ref", "ABC")) == set()

    def test_a_removed_term_isnt_added_again(self):
        assert self.chain(100, None).errors(("add_angle", "ABC")) == {"S16"}
        assert self.chain(None, None).errors(("add_angle", "ABC")) == set()

    def test_two_refinements_without_effect(self):  # M46
        shift = ("shift_ref", "ABC")  # up: CG 70° for AA 100°
        held = self.chain(100, 95, 90, off=range(3))  # its OC the same in every run
        [error] = held.check(shift).errors
        assert error.rule == "S16" and "less than 0.02 each" in error.message
        allowed = Policy(held.candidates, held.start, held.runs).allowed
        assert "shift_ref" not in allowed(held.candidates.find("ABC").id)
        # the first refinement moved its OC: only one without effect
        assert self.chain(100, 95, 90, off=[1, 2]).errors(shift) == set()
        # a run that doesn't change it isn't a refinement
        assert self.chain(100, 100, 95, off=range(3)).errors(shift) == set()
        # without an OC, a refinement's effect is unknown
        held.runs[1].comparison = None
        assert held.errors(shift) == set()


class TestUndone:  # M48: the runs the orchestrator went back past
    @staticmethod
    def undone(chain, *terms, off=(), to=1):
        """An unstable run with these terms (or this topology), undone back to `to`."""
        chain.run(*terms, off=off, stable=False)
        chain.runs[-1].undone = to
        return chain

    def test_the_step_starts_from_the_last_kept_run(self):
        chain = self.undone(Chain().run("ABC"), "ABC", "BCD")
        policy = Policy(chain.candidates, chain.start, chain.runs)
        assert policy.iteration == 3 and policy.kept == chain.runs[:1]
        assert policy.topology is chain.runs[0].topology
        assert policy.comparison is chain.runs[0].comparison
        assert not policy.repairing

    def test_an_undone_addition_isnt_made_again(self):
        chain = self.undone(Chain().run("ABC"), "ABC", "BCD")
        [error] = chain.check(("add_angle", "BCD")).errors
        assert error.rule == "S16" and error.message == (
            "iteration 2 added it, and its run was unstable; the run went back to "
            "iteration 1's itp, and the change isn't made again (M48)"
        )
        assert chain.errors(("add_angle", "DEF")) == set()
        allowed = Policy(chain.candidates, chain.start, chain.runs).allowed
        assert "add_angle" not in allowed(chain.candidates.find("BCD").id)

    def test_an_undone_removal_isnt_made_again(self):
        chain = self.undone(Chain().run("ABC", "BCD"), "ABC")
        assert chain.errors(("remove_term", "BCD")) == {"S16"}
        assert chain.errors(("remove_term", "ABC")) == set()

    def test_an_undone_move_isnt_made_again_not_even_smaller(self):
        chain = Chain().run("ABC")
        lower = chain.topology("ABC")
        lower.find("ABC").k = chain.runs[0].topology.find("ABC").k - 1.0
        self.undone(chain, lower)
        record = next(r for r in chain.runs[0].comparison if r["term"] == "A-B-C")
        record["sd"] = 0.9 * record["ref_sd"]  # down, by less than the undone step
        [error] = chain.check(("scale_k", "ABC")).errors
        assert error.rule == "S16" and "iteration 2 lowered its k" in error.message
        record["sd"] = 1.2 * record["ref_sd"]  # up
        assert chain.errors(("scale_k", "ABC")) == set()

    def test_an_undone_reference_shift_isnt_made_again(self):
        chain = Chain().run("ABC", off=["A-B-C"])  # CG 70° for AA 100°: up
        higher = chain.topology("ABC")
        higher.find("ABC").ref += 10
        self.undone(chain, higher)
        [error] = chain.check(("shift_ref", "ABC")).errors
        assert "iteration 2 raised its reference" in error.message

    def test_an_undone_type10_isnt_made_again(self):  # R16
        # Iteration 2 made A-B-C type 10 and was undone; iteration 3, from
        # iteration 1, is unstable too: the same repair isn't made again.
        chain = Chain().run("ABC", "BCD", "ABCD")
        ten = chain.topology("ABC", "BCD", "ABCD")
        ten.find("ABC").funct = 10
        self.undone(chain, ten)
        chain.run("ABC", "BCD", "ABCD", stable=False)
        assert Policy(chain.candidates, chain.start, chain.runs).repairing
        [error] = chain.check(("set_type10", "ABC")).errors
        assert "iteration 2 made it type 10" in error.message
        assert chain.errors(("set_type10", "BCD")) == set()

    def test_several_changes_come_back_one_at_a_time(self):
        chain = self.undone(Chain().run(), "ABC", "BCD")
        assert chain.errors(("add_angle", "ABC")) == set()
        assert chain.errors(("add_angle", "BCD")) == set()
        [error] = chain.check(("add_angle", "ABC"), ("add_angle", "BCD")).errors
        assert error.rule == "S16" and error.terms == ["A-B-C", "B-C-D"]
        assert error.message.startswith(
            "this step brings back 2 changes of runs that were unstable and undone "
            "(added A-B-C, added B-C-D). They come back one at a time"
        )
        # A-B-C came back alone and its run was stable: B-C-D would rebuild the
        # itp that crashed.
        chain.run("ABC")
        [error] = chain.check(("add_angle", "BCD")).errors
        assert error.rule == "S16" and error.terms == ["B-C-D"]
        assert error.message.startswith(
            "with this step the topology would have every change of iteration 2's itp "
            "again (added A-B-C, added B-C-D), whose run was unstable"
        )

    def test_not_even_some_of_them_together(self):  # M63
        chain = self.undone(Chain().run(), "ABC", "BCD", "DEF")
        two = chain.check(("add_angle", "ABC"), ("add_angle", "DEF")).errors
        assert [e.rule for e in two] == ["S16"]
        # one of them with a change that wasn't undone
        assert chain.errors(("add_angle", "ABC"), ("add_angle", "CDE")) == set()
        # once it ran stable, the next one
        chain.run("ABC", "CDE")
        assert chain.errors(("add_angle", "DEF")) == set()

    def test_a_term_comes_back_with_the_removals_that_make_room(self):  # M63, R30
        chain = self.undone(Chain().run("ABC", "BCD"), "ACD", "DEF")
        swap = [("remove_term", "ABC"), ("remove_term", "BCD"), ("add_angle", "ACD")]
        assert "S16" not in chain.errors(*swap)
        assert "S16" in chain.errors(*swap, ("add_angle", "DEF"))
        assert "S16" in chain.errors(("remove_term", "ABC"), ("remove_term", "BCD"))

    def test_a_type_code_switches_isnt_a_change_of_its_own(self):  # M63, R40
        # C-D-E and D-E-F reach 140°: the proper through them makes them type 10.
        chain = self.undone(Chain().run("CDE", "DEF"), "CDE", "DEF", "CDEF", "ABC")
        policy = Policy(chain.candidates, chain.start, chain.runs)
        [(_, _, _, changes)] = policy._attempts
        done = sorted(change[0] for _, change in changes)
        assert done == ["added", "added", "made", "made"]
        assert chain.errors(("add_proper", "CDEF", "needed"), stage=4) == set()
        both = [("add_proper", "CDEF", "needed"), ("add_angle", "ABC")]
        assert chain.errors(*both, stage=4) == {"S16"}

    def test_a_direction_counts_from_the_itp_gone_back_to(self):
        # k was lowered and undone, then raised well above where it was: a
        # step down that stays above it is allowed, one below it isn't.
        chain = Chain().run("ABC")
        k = chain.runs[0].topology.find("ABC").k
        lower, higher = chain.topology("ABC"), chain.topology("ABC")
        lower.find("ABC").k, higher.find("ABC").k = k - 1.0, 2 * k
        self.undone(chain, lower)
        chain.run(higher)
        record = next(r for r in chain.runs[-1].comparison if r["term"] == "A-B-C")
        record["sd"] = 0.9 * record["ref_sd"]  # 2k · 0.81, above k
        assert chain.errors(("scale_k", "ABC")) == set()
        record["sd"] = 0.5 * record["ref_sd"]  # 2k · 0.25, below k
        assert chain.errors(("scale_k", "ABC")) == {"S16"}

    def test_the_rules_read_only_the_kept_runs(self):  # R19
        # A-C is off in both runs, but the only run in which the angle A-B-C
        # was there to hold it was undone: no evidence for a 1-3 bond.
        chain = self.undone(Chain().run(off=["A-C"]), "ABC", off=["A-C"])
        assert chain.errors(("add_1_3_bond", "AC")) == {"R19"}
        chain.runs[-1].undone = None
        assert chain.errors(("add_1_3_bond", "AC")) == set()


class TestRigidUnits:
    def setup_method(self):
        """B, C, D and E are a unit: B-C-D-E is the hinge's frame, A hangs from it."""
        self.chain = Chain(distances={"B-E": [(6.0, 0.1, 1)]})
        unit = {"beads": list("BCDE"), "frame": list("BCDE"), "sites": []}
        self.chain.start.units = [unit]
        top = Topology("MOL", self.chain.start.beads, units=[unit])
        top.add(Term("bond", "AB", 1, 0.35, k=5000))
        for beads in ("BC", "BD", "CD", "CE", "DE"):
            top.add(Term("constraint", beads, 1, 0.35))
        top.add(Term("improper", "BCDE", 2, 180.0, k=50))
        self.top = connect(top)
        self.chain.run(top, off=["A-B"]).run(top, off=["A-B"])

    def test_no_terms_inside(self):  # X05
        assert self.chain.errors(("add_angle", "ABC")) == set()
        assert "X05" in self.chain.errors(("add_angle", "BCD"))
        self.top.add(Term("bond", "BE", 1, 0.6, k=5000))
        assert [f.rule for f in policy._unit_findings(self.top)] == ["X05"]

    def test_the_free_diagonal_stays_free(self):  # X05
        survey = survey_of("AB", "BC", "CD", "BD", "CE", "DE", "BE", "EF")
        chain = Chain(survey, distances={"B-E": [(5.1, 0.01, 1)]})
        chain.start, chain.runs = self.chain.start, self.chain.runs
        assert chain.errors(("add_bond", "BE")) == {"X05"}

    def test_the_frame_stays(self):  # X05, M32
        assert self.chain.errors(("remove_term", "BC")) == {"X05"}
        assert self.chain.errors(("remove_term", "BCDE")) == {"X05"}
        assert self.chain.errors(("shift_ref", "AB")) == set()

    def test_the_improper_can_be_refined(self):  # X05
        record = next(
            r for r in self.chain.runs[-1].comparison if r["term"] == "B-C-D-E"
        )
        record["sd"] = 0.9 * record["ref_sd"]
        assert self.chain.errors(("scale_k", "BCDE")) == set()

    def test_a_site_bead_is_not_the_frame(self):  # X05
        self.top.units[0]["frame"] = list("BCD")
        assert {f.rule for f in policy._unit_findings(self.top)} == {"X05"}


class TestOnePiece:  # R41
    def test_iteration1_joins_every_bead(self):
        errors = Chain().check(*(("add_bond", b) for b in BONDS if b != "CD")).errors
        assert [(e.rule, e.terms) for e in errors] == [("R41", list("ABC"))]

    def test_one_bond_at_a_time_is_still_offered(self):
        chain = Chain()
        policy = Policy(chain.candidates, chain.start)
        assert policy.allowed(chain.candidates.find("AB").id) == ["add_bond"]

    def test_a_bond_that_holds_a_part_stays(self):
        verdict = later().check(("remove_term", "EF"))
        assert [(e.rule, e.terms) for e in verdict.errors] == [("R41", ["F"])]
        chain = later()
        policy = Policy(chain.candidates, chain.start, chain.runs)
        assert "remove_term" not in policy.allowed(chain.candidates.find("EF").id)

    def test_a_bond_in_a_ring_can_go(self):
        assert later("ABC", "AC").errors(("remove_term", "AB")) == set()

    def test_angles_dont_hold_the_molecule(self):
        assert later("DEF").errors(("remove_term", "EF")) == {"R41"}

    def test_a_site_is_joined_to_its_frame(self):
        chain = later()
        chain.runs[-1].topology.add(
            Site("F", "virtual_sitesn", 3, ["D", "E"], [0.5, 0.5])
        )
        assert chain.errors(("remove_term", "EF")) == set()


def test_fragments_are_joined_through_their_dummies():  # X08
    survey = survey_of(
        "AB",
        "BC",
        "DE",
        "EF",
        beads="ABCDEFXY",
        dummies={"X": list("ABC"), "Y": list("DEF")},
        dummy_links=[{"dummies": ("X", "Y"), "beads": ("C", "D")}],
    )
    chain = Chain(survey)
    for dummy, frame in survey["dummies"].items():
        chain.start.add(Site(dummy, "virtual_sitesn", 3, frame, [0.4, 0.3, 0.3]))
    chain.start.add(Term("bond", "XY", 1, 0.5, k=25000))
    bonds = [("add_bond", b) for b in ("AB", "BC", "DE", "EF")]
    assert chain.errors(*bonds) == set()
    assert chain.errors(*bonds, ("add_bond", "CD")) == {"X08"}


class TestFrames:
    """X02, on the keys of `vsite_frames` that matter."""

    def frame(self, kind, diagonal=None, buildable=True):
        beads = list("ABCD" if kind == "hinge" else "ABC")
        return {
            "kind": kind,
            "frame": beads,
            "diagonal": diagonal,
            "buildable": buildable,
            "problem": None if buildable else "site outside the frame",
        }

    def rules(self, frame, *others):
        return [f.rule for f in check_frame(frame, [frame, *others])]

    def test_hinge_before_triangle(self):
        triangle, hinge = self.frame("triangle"), self.frame("hinge", True)
        assert self.rules(hinge, triangle) == []
        assert self.rules(triangle, hinge) == ["X02"]
        assert self.rules(triangle, self.frame("hinge", True, buildable=False)) == []

    def test_diagonal_before_side(self):
        diagonal, side = self.frame("hinge", True), self.frame("hinge", False)
        assert self.rules(diagonal, side) == []
        assert self.rules(side, diagonal) == ["X02"]
        assert self.rules(side, self.frame("triangle")) == []

    def test_buildable(self):
        assert self.rules(self.frame("hinge", True, buildable=False)) == ["X02"]


@pytest.mark.parametrize("name", MOLECULES)
def test_first_two_iterations_of_a_real_molecule(name):
    """All neighbour pairs, then the whole iteration-2 set. The bonds are those
    that the estimator gave for the run behind the fixtures."""
    m = Molecule(name)
    c = m.candidates
    start = Topology("LIG", {b: {} for b in m.survey["neighbours"]})
    bonds = [Action("add_bond", x.id, "why") for x in c if x.link]
    first = Policy(c, start).check(bonds)
    assert first.ok
    assert len(first.topology.terms) == len(m.topology.terms)
    for old in m.topology.terms:
        new = first.topology.find(old.beads)
        assert new.kind == old.kind
        assert new.ref == pytest.approx(old.ref, abs=6e-4)
        assert new.k == (old.k and pytest.approx(old.k, abs=0.06))
    angles = [Action("add_angle", id) for id in c.iteration2(m.comparison, m.topology)]
    runs = [Run(first.topology, m.comparison)]
    second = Policy(c, start, runs).check(angles)
    assert second.ok and not second.warnings
    assert len(second.topology.terms) == len(bonds) + len(angles)
    rules = {c.rule for t in second.topology.terms for c in t.changes}
    assert rules == {"S03", "S07"}


def test_unfixable():  # S11
    tpp = Molecule("TPP")
    rules = Policy(tpp.candidates, tpp.topology)
    angle = tpp.candidates.find(("PYR2", "PYR3", "THA1"))
    others = ["-".join(b) for b in tpp.candidates.alternatives(angle)]
    assert len(others) > policy.MAX_ALTERNATIVES
    asked = others[: policy.MAX_ALTERNATIVES]
    missing = rules.unfixable(angle.id, {})
    assert [f.terms for f in missing] == [[name] for name in asked]
    reasons = dict.fromkeys(asked, "no better")
    assert rules.unfixable(angle.id, reasons) == []
    assert len(rules.unfixable(angle.id, reasons | {asked[0]: " "})) == 1


def test_unfixable_needs_the_alternatives_measured():  # S11
    chain = Chain()
    missing = Policy(chain.candidates, chain.start).unfixable(
        chain.candidates.find("ABCD").id, {}
    )
    assert "measure this alternative" in {f.message for f in missing}


def test_allowed():
    chain = later("ABC", off=["A-B-C", "A-C"])
    rules = Policy(chain.candidates, chain.start, chain.runs)

    def allowed(beads):
        return rules.allowed(chain.candidates.find(beads).id)

    assert allowed("ABC") == ["shift_ref", "remove_term"]  # its width is right
    assert allowed("AC") == ["add_1_3_bond"]
    assert allowed("BCD") == ["add_angle"]
    assert allowed("BCDE") == []
