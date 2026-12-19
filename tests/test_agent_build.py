"""Tests for shaker/agent/build.py: where the values of the terms come from."""

import inspect
from pathlib import Path

import numpy as np
import pytest
from agent_test_data import CHAIN, measured

from shaker import bonded_estimator, compare_bonded
from shaker.agent import Action, Candidates, Site, Term, Topology, apply_step, build
from shaker.agent.build import estimate, scale_k, set_angle_types, shift_ref
from shaker.estimator import _KB, _estimate_bonded_from_dict

AA = {
    "distances": {
        "A-B": [(3.5, 0.3, 1)],
        "B-C": [(3.1, 0.05, 1)],
        "A-C": [(5, 0.3, 1)],
    },
    "angles": {
        "A-B-C": [(100, 10, 1)],
        "B-C-D": [(120, 12, 1)],  # 5 % at ≥ 140°
        "C-D-E": [(160, 8, 1)],
        "D-E-F": [(90, 2, 1)],
    },
    "dihedrals": {
        "A-B-C-D": [(60, 20, 1)],
        "B-C-D-E": [(178, 10, 1)],
        "C-D-E-F": [(-60, 20, 1)],
    },
}


def molecule(**cg):
    """Candidates and the comparison with a CG run that differs in `cg`."""
    other = {kind: terms | cg.get(kind, {}) for kind, terms in AA.items()}
    aa = measured(**AA)
    return Candidates(CHAIN, aa), compare_bonded(aa, measured(**other))


def topology(candidates, *terms, iteration=1):
    """A topology with estimated terms: ("bond", "AB"), ("proper", "ABCD"), ..."""
    top = Topology("MOL", {b: {} for b in "ABCDEF"})
    for kind, beads in terms:
        top.add(estimate(candidates, candidates.find(beads), kind))
    set_angle_types(top, candidates, iteration)
    return top


def step(candidates, top, comparison, *actions, iteration=3):
    """Apply ("add_angle", "ABC"), ... and return the new topology."""
    todo = [Action(a, candidates.find(beads).id, "why") for a, beads in actions]
    return apply_step(todo, candidates, top, comparison, iteration)


def test_limits_are_the_estimators():
    defaults = inspect.signature(bonded_estimator).parameters
    assert defaults["constraint_threshold"].default == build.CONSTRAINT_K
    assert defaults["angle_cap"].default == build.ANGLE_CAP
    assert defaults["improper_cap"].default == build.IMPROPER_CAP


class TestEstimate:
    @pytest.mark.parametrize(
        "kind, beads, key",
        [
            ("bond", "AB", "dist_tgts"),
            ("angle", "ABC", "ang_tgts"),
            ("proper", "ABCD", "harm_dihed_tgts"),
            ("improper", "BCDE", "imp_dihed_tgts"),
        ],
    )
    def test_same_values_as_the_estimator(self, kind, beads, key):  # R14, R23
        candidates, _ = molecule()
        [expected] = _estimate_bonded_from_dict(
            measured(**AA), **{key: [list(beads)]}, outfile=None, as_terms=True
        )
        assert estimate(candidates, candidates.find(beads), kind) == Term(**expected)

    def test_either_direction_finds_the_data(self):
        candidates, _ = molecule()
        assert estimate(candidates, candidates.find("CBA"), "angle").beads == tuple(
            "ABC"
        )

    def test_a_stiff_bond_is_a_constraint(self):  # R08, R09
        candidates, _ = molecule()
        bond, stiff = candidates.find("AB"), candidates.find("BC")
        assert estimate(candidates, bond, "bond").kind == "bond"
        assert estimate(candidates, stiff, "bond").kind == "constraint"

    def test_but_not_to_a_virtual_site(self):  # X04
        candidates, _ = molecule()
        term = estimate(candidates, candidates.find("BC"), "bond", sites=["C"])
        assert (term.kind, term.k) == ("bond", build.CONSTRAINT_K)

    def test_angle_cap(self):  # R17
        candidates, _ = molecule()
        term = estimate(candidates, candidates.find("DEF"), "angle")
        assert term.k == build.ANGLE_CAP < term.capped_from

    def test_repair_is_type_10_without_the_aa_reason(self):
        candidates, _ = molecule()
        angle, dihedral = candidates.find("ABC"), candidates.find("ABCD")
        assert "reaches_140" not in angle.tags
        assert estimate(candidates, angle, "angle", dihedral).funct == 1
        term = estimate(candidates, angle, "angle", dihedral, repair=True)
        assert term.funct == 10
        assert term.k == pytest.approx(1.1 * term.k_estimated)
        assert term.notes == []


class TestCorrections:
    """R35 and R36, on records with the numbers that matter."""

    def record(self, delta=0.0, sd=1.0, ref_sd=1.0):
        return {"delta": delta, "sd": sd, "ref_sd": ref_sd}

    @pytest.mark.parametrize(
        "term, delta, expected",
        [
            # the comparison is in Å, the topology in nm
            (Term("bond", "AB", 1, 0.35, k=5000), 0.4, 0.31),
            (Term("constraint", "AB", 1, 0.35), -0.1, 0.36),
            (Term("angle", "ABC", 1, 100.0, k=50), 12.0, 88.0),
            (Term("angle", "ABC", 1, 170.0, k=50), -15.0, 180.0),
            (Term("angle", "ABC", 10, 145.0, k=50), -15.0, 150.0),
            (Term("improper", "ABCD", 2, 175.0, k=50), -10.0, -175.0),
        ],
    )
    def test_shift_against_the_offset(self, term, delta, expected):
        new = shift_ref(term, self.record(delta=delta))
        assert new.ref == pytest.approx(expected)
        assert (new.k, new.kind, new.funct) == (term.k, term.kind, term.funct)

    def test_scale_by_the_widths(self):
        new = scale_k(Term("angle", "ABC", 1, 100.0, k=50), self.record(sd=9, ref_sd=6))
        assert new.k == pytest.approx(50 * 1.5**2)
        assert new.ref == 100.0 and new.capped_from is None

    @pytest.mark.parametrize(
        "term",
        [
            Term("angle", "ABC", 1, 100.0, k=200),
            Term("angle", "ABC", 10, 100.0, k=200),
            Term("improper", "ABCD", 2, 0.0, k=200),
        ],
    )
    def test_scaling_stops_at_the_cap(self, term):
        new = scale_k(term, self.record(sd=2))
        assert (new.k, new.capped_from) == (250, 800)
        # and comes back below it
        back = scale_k(new, self.record(sd=0.5))
        assert (back.k, back.capped_from) == (62.5, None)

    def test_a_bond_scaled_above_the_threshold(self):
        bond, record = Term("bond", "AB", 1, 0.35, k=20000), self.record(sd=2)
        new = scale_k(bond, record)
        assert (new.kind, new.k, new.ref) == ("constraint", None, 0.35)
        new = scale_k(bond, record, sites=["B"])
        assert (new.kind, new.k) == ("bond", build.CONSTRAINT_K)

    def test_an_aa_distribution_in_one_bin(self):
        new = scale_k(Term("angle", "ABC", 1, 100.0, k=50), self.record(ref_sd=0.0))
        assert new.k == build.ANGLE_CAP


class TestAngleTypes:
    """R16 and R40: code switches the type when a dihedral comes or goes."""

    def setup_method(self):
        self.candidates, self.comparison = molecule()
        self.top = topology(self.candidates, ("angle", "ABC"), ("angle", "BCD"))

    def test_type_10_with_the_dihedral(self):
        assert self.top.find("BCD").funct == 1
        new = step(self.candidates, self.top, None, ("add_proper", "ABCD"))
        assert new.find("ABC").funct == 1  # doesn't reach 140°
        angle = new.find("BCD")
        assert angle.funct == 10
        assert angle.k == pytest.approx(1.1 * angle.k_estimated)
        assert [c.rule for c in angle.changes] == ["R16"]
        assert self.top.find("BCD").funct == 1  # the old topology is untouched

    def test_with_an_improper_too(self):
        new = step(self.candidates, self.top, None, ("add_improper", "ABCD"))
        assert new.find("BCD").funct == 10

    def test_a_new_angle_and_dihedral_in_one_step(self):
        new = step(
            self.candidates,
            self.top,
            None,
            ("add_proper", "BCDE"),
            ("add_angle", "CDE"),
        )
        angle = new.find("CDE")
        assert (angle.funct, angle.ref) == (10, 150.0)
        assert [c.rule for c in angle.changes] == ["S08", "R16"]

    def test_type_1_again_without_the_dihedral(self):
        ten = step(self.candidates, self.top, None, ("add_proper", "ABCD"))
        new = step(
            self.candidates, ten, None, ("remove_term", "ABCD"), iteration=5
        ).find("BCD")
        old = self.top.find("BCD")
        assert (new.funct, new.ref, new.k) == (1, old.ref, old.k)
        assert [(c.iteration, c.rule) for c in new.changes] == [(3, "R16"), (5, "R40")]

    def test_not_while_another_dihedral_needs_it(self):
        top = step(
            self.candidates,
            self.top,
            None,
            ("add_angle", "CDE"),
            ("add_proper", "ABCD"),
            ("add_improper", "BCDE"),
        )
        new = step(self.candidates, top, None, ("remove_term", "ABCD"))
        assert new.find("BCD") == top.find("BCD")

    def test_a_switch_loses_earlier_corrections_and_says_so(self):
        candidates, comparison = molecule(angles={"B-C-D": [(100, 12, 1)]})
        top = step(candidates, self.top, comparison, ("shift_ref", "BCD"))
        assert top.find("BCD").ref != self.top.find("BCD").ref
        angle = step(candidates, top, None, ("add_proper", "ABCD")).find("BCD")
        assert angle.ref == self.top.find("BCD").ref
        assert "lost" in angle.changes[-1].reason
        assert len(angle.changes) == 2

    def test_a_repair_stays(self):
        top = step(self.candidates, self.top, None, ("add_proper", "ABCD"))
        top = step(self.candidates, top, None, ("set_type10", "ABC"))
        assert top.find("ABC").funct == 10
        new = step(self.candidates, top, self.comparison, ("scale_k", "BCD"))
        assert new.find("ABC") == top.find("ABC")

    def test_without_aa_data(self):
        self.top.add(Term("angle", "DEA", 1, 100.0, k=50))
        with pytest.raises(ValueError, match="D-E-A has no AA data"):
            set_angle_types(self.top, self.candidates, 2)


class TestApplyStep:
    def test_every_change_is_recorded(self):
        candidates, comparison = molecule(
            distances={"A-B": [(4.0, 0.3, 1)]}, angles={"A-B-C": [(100, 15, 1)]}
        )
        top = topology(candidates, ("bond", "AB"), ("angle", "ABC"))
        new = step(candidates, top, comparison, ("shift_ref", "AB"), ("scale_k", "ABC"))
        assert new.find("AB").ref == pytest.approx(0.30, abs=1e-3)
        [shift], [scale] = new.find("AB").changes, new.find("ABC").changes
        assert (shift.iteration, shift.rule) == (3, "R35")
        assert shift.reason == "reference 0.350 -> 0.300; why"
        assert scale.rule == "R36"
        assert scale.reason.startswith(f"k {top.find('ABC').k:.1f} -> ")

    def test_replace_a_term(self):
        candidates, _ = molecule()
        top = topology(
            candidates, ("angle", "ABC"), ("angle", "BCD"), ("proper", "ABCD")
        )
        new = step(
            candidates, top, None, ("add_improper", "ABCD"), ("remove_term", "ABCD")
        )
        assert new.find("ABCD").kind == "improper"

    def test_exclusion(self):
        candidates, _ = molecule()
        new = step(candidates, topology(candidates), None, ("add_exclusion", "AC"))
        assert new.is_excluded("A", "C")
        assert new.exclusions[0].changes[0].comment() == "[iteration 3, R02: why]"

    def test_a_bond_to_a_site_stays_a_bond(self):
        candidates, _ = molecule()
        top = topology(candidates)
        top.add(Site("C", "virtual_sitesn", 3, ["D", "E"], [0.5, 0.5]))
        new = step(candidates, top, None, ("add_bond", "BC"), iteration=1)
        assert new.find("BC").kind == "bond"

    def test_the_result_can_be_written(self):
        candidates, _ = molecule()
        top = topology(candidates, ("bond", "AB"), ("angle", "ABC"), ("angle", "BCD"))
        new = step(candidates, top, None, ("add_proper", "ABCD"))
        new.write("out.itp")
        text = Path("out.itp").read_text(encoding="utf-8")
        assert (
            "[iteration 3, R24: why]" in text and "[iteration 3, R16: type 10" in text
        )


def test_boltzmann_inversion():
    """R07: the mean, and k = kT/σ², of a distribution with a known width."""
    candidates, _ = molecule()
    term = estimate(candidates, candidates.find("ABC"), "angle")
    assert term.ref == pytest.approx(100, abs=0.1)
    assert term.k == pytest.approx(_KB * 300 / np.radians(10) ** 2, rel=0.02)
