"""
Tests for shaker/agent/criteria.py: gates G1–G3, criteria C1–C5 and the
outcome labels. Each has a case with missing data, which must give "unknown",
never a pass.
"""

import copy

import MDAnalysis as md
import numpy as np
import pytest
from agent_test_data import CHAIN, measured, survey_of
from MDAnalysis.coordinates.memory import MemoryReader

from shaker.agent import (
    Candidates,
    Check,
    Run,
    Term,
    Topology,
    check_inputs,
    check_mapping,
    check_units,
    criteria,
    itp_to_use,
    outcome,
)
from shaker.agent.criteria import PRODUCTION_NS
from shaker.plot import _oc_status

CANDIDATES = Candidates(
    CHAIN,
    measured(
        distances={
            pair: [(3.5, 0.3, 1)] for pair in ("A-B", "B-C", "C-D", "D-E", "E-F")
        },
        angles={
            "A-B-C": [(100, 8, 1)],
            "B-C-D": [(110, 8, 1)],
            "D-E-F": [(90, 8, 0.5), (150, 8, 0.5)],  # two peaks
        },
        dihedrals={"A-B-C-D": [(60, 20, 1)]},
    ),
)
BEADS = {bead: {} for bead in "ABCDEF"}


def result(lincs=0, ns=PRODUCTION_NS):
    """`runSim`'s result: three stages, LINCS warnings in the production."""
    flags = [f"{lincs} LINCS warnings"] if lincs else []
    production = {"nsteps": round(ns * 1000 / 0.02), "dt": 0.02, "flags": flags}
    stages = {"min": {"flags": []}, "rel": {"flags": []}, "prod": production}
    return {"ok": not flags, "stages": stages}


def comparison(**worse):
    """`compare_bonded` records, OC 0.90 for every term unless given as A_B=(oc, mean_off)."""
    records = []
    for c in CANDIDATES:
        oc, mean_off = worse.get(c.name.replace("-", "_"), (0.90, False))
        records.append(
            {"term": c.name, "oc": oc, "status": _oc_status(oc), "mean_off": mean_off}
        )
    return records


def topology(version=0):
    """A topology; another `version` is another model."""
    top = Topology("MOL", BEADS)
    top.add(Term("bond", "AB", 1, 0.35 + version / 100, k=5000))
    return top


def run(sasa=101.0, overlap=0.80, version=0, **worse):
    """A clean, full-length run with every term matched unless `worse`."""
    return Run(topology(version), comparison(**worse), result(), sasa, overlap)


def status(checks, id):
    return next(c for c in checks if c.id == id).status


# ------------------------------------------------------------------------ gates


class TestMapping:  # G1, S02
    def test_within_5_percent(self):
        check = check_mapping(103.0)
        assert check.status == "pass" and not check.notes and not check.caveats

    def test_within_10_percent_is_a_note(self):
        check = check_mapping(92.0)
        assert check.status == "pass" and check.notes and not check.caveats

    def test_beyond_10_percent(self):
        assert check_mapping(111.0).status == "fail"

    def test_the_user_can_go_on(self):  # M11
        check = check_mapping(111.0, force_mapping=True)
        assert check.status == "pass" and check.caveats

    def test_missing(self):
        assert check_mapping(None).status == "unknown"


LINKED = survey_of(
    *("AB", "AC", "BC", "DE", "DF", "EF"),
    beads="ABCXDEFY",
    dummies={"X": list("ABC"), "Y": list("DEF")},
)


class TestUnits:  # G2, X01, X07
    def test_dummies_at_the_centre_of_rings(self):
        check = check_units(LINKED, [])
        assert check.status == "pass" and not check.caveats

    @pytest.mark.parametrize(
        "frames, message",
        [
            ({"X": ["A", "B"], "Y": list("DEF")}, "isn't one fragment"),
            ({"X": [], "Y": list("DEF")}, "isn't one fragment"),
            ({"X": list("ABC"), "Y": list("CDE")}, "in the frames of X and Y"),
            ({"X": list("ABCDE"), "Y": list("DEF")}, "at most 4"),
        ],
    )
    def test_dummies_that_dont_fit(self, frames, message):
        check = check_units(LINKED | {"dummies": frames}, [])
        assert check.status == "fail" and message in check.message

    def test_a_dummy_on_a_rigid_unit(self):
        survey = LINKED | {"dummies": {"X": list("ABCD")}}
        unit = {"beads": list("ABCD"), "status": "rigid", "max_sd": 0.05}
        assert check_units(survey, [unit]).status == "pass"
        assert check_units(survey, [unit | {"status": "flexible"}]).status == "fail"

    def test_a_borderline_unit_is_a_caveat(self):  # M27
        unit = {"beads": list("ABC"), "status": "borderline", "max_sd": 0.14}
        check = check_units(LINKED, [unit])
        assert check.status == "pass" and "borderline" in check.caveats[0]

    def test_missing(self):
        assert check_units(LINKED, None).status == "unknown"


ATOMS = {"MOL": {"A": {"atoms": ["C1"]}, "B": {"atoms": ["C2", "C3"]}}}
PAIR = survey_of("AB", beads="AB")


class TestInputs:  # G3
    @pytest.fixture
    def structure(self, tmp_path):
        u = md.Universe.empty(3, 1, atom_resindex=[0, 0, 0], trajectory=True)
        u.add_TopologyAttr("name", ["C1", "C2", "C3"])
        u.add_TopologyAttr("resname", ["MOL"])
        u.add_TopologyAttr("resid", [1])
        u.atoms.positions = np.eye(3)
        u.dimensions = [30, 30, 30, 90, 90, 90]
        u.atoms.write(tmp_path / "AA.gro")
        return tmp_path / "AA.gro"

    def mapped(self, jump=False):
        """Two molecules of A-B, 4 Å apart; with `jump`, the second split by the box."""
        u = md.Universe.empty(4, 2, atom_resindex=[0, 0, 1, 1], trajectory=True)
        u.add_TopologyAttr("name", ["A", "B"] * 2)
        u.add_TopologyAttr("resname", ["MOL"] * 2)
        u.add_TopologyAttr("resid", [1, 2])
        frames = np.zeros((5, 4, 3))
        frames[:, 1, 0] = frames[:, 3, 0] = 4.0
        frames[:, 2:, 1] = 20.0
        if jump:
            frames[3, 3, 0] = 40.0
        u.load_new(frames, format=MemoryReader)
        return u

    def test_complete_and_whole(self, structure):
        check = check_inputs(structure, ATOMS, "MOL", self.mapped(), PAIR)
        assert check.status == "pass"

    def test_an_atom_is_missing(self, structure):
        mapping = {"MOL": {**ATOMS["MOL"], "B": {"atoms": ["C2", "O1"]}}}
        check = check_inputs(structure, mapping, "MOL", self.mapped(), PAIR)
        assert check.status == "fail" and "B: O1" in check.message

    def test_a_molecule_split_by_the_box(self, structure):
        mapped = self.mapped(jump=True)
        check = check_inputs(structure, ATOMS, "MOL", mapped, PAIR)
        assert check.status == "fail" and "A-B up to 40 Å" in check.message

    def test_missing(self, structure):
        assert check_inputs(structure, ATOMS, "MOL", None, PAIR).status == ("unknown")


# --------------------------------------------------------------------- criteria


class TestStability:  # C1
    def test_clean(self):
        assert status(criteria(CANDIDATES, [run()]), "C1") == "pass"

    def test_lincs_warnings(self):
        unstable = run()
        unstable.result = result(lincs=3)
        assert status(criteria(CANDIDATES, [unstable]), "C1") == "fail"

    def test_a_short_run_isnt_evidence(self):  # P15
        smoke = run()
        smoke.result = result(ns=10)
        assert status(criteria(CANDIDATES, [smoke]), "C1") == "unknown"

    def test_a_longer_run_counts(self):
        longer = run()
        longer.result = result(ns=2.5 * PRODUCTION_NS)
        assert status(criteria(CANDIDATES, [longer]), "C1") == "pass"

    def test_missing(self):
        lost = run()
        lost.result = None
        assert status(criteria(CANDIDATES, [lost]), "C1") == "unknown"


class TestSasa:  # C2, M1, M33, M41
    def test_within_5_percent(self):
        assert status(criteria(CANDIDATES, [run(104.0)]), "C2") == "pass"

    def test_beyond_10_percent(self):
        assert status(criteria(CANDIDATES, [run(111.0)]), "C2") == "fail"
        runs = [run(111.0), run(111.1, version=1), run(111.2, version=2)]
        assert status(criteria(CANDIDATES, runs), "C2") == "fail"  # never justified

    def test_within_10_percent_too_early(self):
        assert status(criteria(CANDIDATES, [run(107.0)]), "C2") == "fail"
        failing = [run(107.0, A_B_C=(0.5, False))] * 3  # C3 never held
        assert status(criteria(CANDIDATES, failing), "C2") == "fail"

    def test_justified_after_two_changes_that_didnt_help(self):
        runs = [run(107.0), run(106.8, version=1), run(106.7, version=2)]
        (check,) = [c for c in criteria(CANDIDATES, runs) if c.id == "C2"]
        assert check.status == "pass_justified"
        assert "iterations 2 and 3" in check.caveats[0]

    def test_not_justified_while_changes_help(self):
        runs = [run(107.0), run(106.9, version=1), run(106.0, version=2)]
        assert status(criteria(CANDIDATES, runs), "C2") == "fail"

    def test_a_run_without_a_change_doesnt_count(self):
        runs = [run(107.0), run(106.9, version=1), run(106.8, version=1)]
        assert status(criteria(CANDIDATES, runs), "C2") == "fail"

    def test_justified_when_no_change_is_left(self):  # M41
        for runs in ([run(94.5)], [run(94.5), run(93.0, version=1)]):
            assert status(criteria(CANDIDATES, runs), "C2") == "fail"
            (check,) = [
                c
                for c in criteria(CANDIDATES, runs, changes_left=False)
                if c.id == "C2"
            ]
            assert check.status == "pass_justified"
            assert "no allowed change is left" in check.caveats[0]
        result_ = outcome(
            GATES, CANDIDATES, [run(94.5)], [result()], changes_left=False
        )
        assert result_.label == "accepted_with_caveats"
        # Still never beyond 10 %, nor before C1, C3 and C4 hold.
        for runs in ([run(89.0)], [run(94.5, A_B_C=(0.5, False))]):
            assert (
                status(criteria(CANDIDATES, runs, changes_left=False), "C2") == "fail"
            )

    def test_missing(self):
        assert status(criteria(CANDIDATES, [run(None)]), "C2") == "unknown"
        runs = [run(107.0), run(None, version=1), run(106.8, version=2)]
        assert status(criteria(CANDIDATES, runs), "C2") == "unknown"


def c3(this_run):
    return next(c for c in criteria(CANDIDATES, [this_run]) if c.id == "C3")


class TestTerms:  # C3, R18, R33, X10, M32, M33, M40, M47
    def test_all_matched(self):
        check = c3(run())
        assert check.status == "pass" and not check.caveats

    @pytest.mark.parametrize("worse", [(0.50, False), (0.90, True)])
    def test_a_term_off(self, worse):  # R39, M37: A-B-C has no term in the itp
        check = c3(run(A_B_C=worse))
        assert check.status == "fail" and check.terms == ["A-B-C"]

    def test_close_to_the_limit_is_a_caveat(self):
        check = c3(run(A_B=(0.66, False)))
        assert check.status == "pass" and "A-B OC 0.66" in check.caveats[0]

    def test_multimodal_angles_are_exempt(self):  # R33, angles and distances only
        assert "multimodal" in CANDIDATES.find("DEF").tags
        check = c3(run(D_E_F=(0.40, False)))
        assert check.status == "pass" and "exempt, multimodal" in check.caveats[0]
        check = c3(run(D_E_F=(0.85, True)))  # its mean isn't a target (R32)
        assert check.status == "pass" and not check.caveats

    def test_terms_inside_a_rigid_unit_are_exempt_but_the_improper(self):
        unit = run(B_C=(0.40, True))
        unit.topology.units = [{"beads": list("ABCD"), "frame": list("ABCD")}]
        unit.topology.add(Term("improper", "ABCD", 2, 180.0, k=100))
        check = c3(unit)
        assert (
            check.status == "pass" and "exempt, inside a rigid unit" in check.caveats[0]
        )
        unit.comparison = comparison(B_C=(0.40, True), A_B_C_D=(0.40, False))
        assert c3(unit).terms == ["A-B-C-D"]

    def test_angles_inside_a_constraint_triangle_are_exempt(self):  # R18, M40
        ring = run(A_B=(0.50, True), A_B_C=(0.20, True))
        ring.topology = Topology("MOL", BEADS)
        for pair in ("AB", "BC", "AC"):
            ring.topology.add(Term("constraint", pair, 1, 0.35))
        assert c3(ring).terms == ["A-B"]  # the triangle's pairs still count
        ring.comparison = comparison(A_B_C=(0.20, True))
        check = c3(ring)
        assert (
            check.status == "pass"
            and "exempt, inside a constraint triangle" in check.caveats[0]
        )
        ring.topology.remove("AC")  # a bond can still be refined: not exempt
        ring.topology.add(Term("bond", "AC", 1, 0.35, k=5000))
        assert c3(ring).terms == ["A-B-C"]

    def test_an_alternative_counts_once_it_has_a_term(self):  # S11, M47
        candidates = copy.deepcopy(CANDIDATES)
        candidates.find("ABCD").tags.append("alternative")
        runs = [run(), run(version=1, A_B_C_D=(0.40, False))]
        [check] = [c for c in criteria(candidates, runs) if c.id == "C3"]
        assert check.status == "pass"
        assert "exempt, an alternative to a failing term (S11)" in check.caveats[0]
        result_ = outcome(GATES, candidates, runs, [result()])
        assert result_.label == "accepted_with_caveats"
        runs[-1].topology.add(Term("improper", "ABCD", 2, 60.0, k=100))
        [check] = [c for c in criteria(candidates, runs) if c.id == "C3"]
        assert check.terms == ["A-B-C-D"]

    def test_missing(self):
        lost = run()
        lost.comparison = None
        assert c3(lost).status == "unknown"
        lost.comparison = comparison()[1:]
        assert c3(lost).status == "unknown" and c3(lost).terms == ["A-B"]
        lost.comparison = comparison(A_B=(float("nan"), False))
        assert c3(lost).status == "unknown" and c3(lost).terms == ["A-B"]


class TestDihedrals:  # C3, R33, S05, M49
    # B-C-D is near-linear; A-B-C-D runs through it, and so does the two-peaked
    # B-C-D-E. C-D-E-F has two peaks and ordinary angles.
    candidates = Candidates(
        CHAIN,
        measured(
            angles={
                "A-B-C": [(100, 8, 1)],
                "B-C-D": [(165, 5, 1)],
                "C-D-E": [(110, 8, 1)],
                "D-E-F": [(115, 8, 1)],
            },
            dihedrals={
                "A-B-C-D": [(60, 20, 1)],
                "B-C-D-E": [(-90, 15, 0.5), (90, 15, 0.5)],
                "C-D-E-F": [(-90, 15, 0.5), (90, 15, 0.5)],
            },
        ),
    )

    def c3(self, **worse):
        """C3 of a run with every term matched unless given as A_B=(oc, mean_off)."""
        records = []
        for c in self.candidates:
            oc, mean_off = worse.get(c.name.replace("-", "_"), (0.90, False))
            status = _oc_status(oc)
            records.append(
                {"term": c.name, "oc": oc, "status": status, "mean_off": mean_off}
            )
        this_run = Run(topology(), records, result(), 101.0, 0.80)
        return next(c for c in criteria(self.candidates, [this_run]) if c.id == "C3")

    def test_a_multimodal_dihedral_counts_by_its_oc(self):
        found = self.candidates.find("CDEF")
        assert "multimodal" in found.tags
        assert self.candidates.near_linear_angle(found) is None
        assert self.c3(C_D_E_F=(0.50, False)).terms == ["C-D-E-F"]
        check = self.c3(C_D_E_F=(0.85, True))  # its mean isn't a target
        assert check.status == "pass" and not check.caveats
        check = self.c3(C_D_E_F=(0.66, False))
        assert check.status == "pass" and "within 0.02" in check.caveats[0]

    @pytest.mark.parametrize("name", ["A-B-C-D", "B-C-D-E"])
    def test_a_dihedral_with_a_near_linear_angle_is_exempt(self, name):
        found = self.candidates.find(name.split("-"))
        assert self.candidates.near_linear_angle(found).name == "B-C-D"
        key = name.replace("-", "_")
        check = self.c3(**{key: (0.40, False)})
        assert check.status == "pass" and check.caveats == [
            f"{name} OC 0.40: exempt, its angle B-C-D is near-linear (R33)"
        ]
        check = self.c3(**{key: (0.85, True)})  # by its OC only: no caveat
        assert check.status == "pass" and not check.caveats

    def test_the_near_linear_angle_itself_counts(self):
        assert self.c3(B_C_D=(0.40, False)).terms == ["B-C-D"]


class TestOverlap:  # C4, M3, M33
    @pytest.mark.parametrize(
        "overlap, expected, caveat",
        [(0.80, "pass", False), (0.505, "pass", True), (0.45, "fail", False)],
    )
    def test_floor(self, overlap, expected, caveat):
        (check,) = [
            c for c in criteria(CANDIDATES, [run(overlap=overlap)]) if c.id == "C4"
        ]
        assert check.status == expected and bool(check.caveats) == caveat

    def test_missing(self):
        assert status(criteria(CANDIDATES, [run(overlap=None)]), "C4") == "unknown"


class TestPlateau:  # C5, S12
    def test_no_more_gain(self):
        runs = [run(overlap=0.80), run(overlap=0.805, version=1)]
        assert status(criteria(CANDIDATES, runs), "C5") == "pass"
        runs[-1].overlap = 0.75  # worse is no gain either
        assert status(criteria(CANDIDATES, runs), "C5") == "pass"

    def test_still_improving(self):
        runs = [run(overlap=0.70), run(overlap=0.75, version=1)]
        assert status(criteria(CANDIDATES, runs), "C5") == "fail"

    def test_missing(self):
        assert status(criteria(CANDIDATES, [run()]), "C5") == "unknown"
        runs = [run(overlap=None), run(version=1)]
        assert status(criteria(CANDIDATES, runs), "C5") == "unknown"

    def test_no_change_left(self):  # M38
        improving = [run(overlap=0.70), run(overlap=0.75, version=1)]
        after_a_crash = [run(overlap=None), run(version=1)]
        for runs in (improving, after_a_crash):
            checks = criteria(CANDIDATES, runs, changes_left=False)
            assert status(checks, "C5") == "pass"
        assert outcome(GATES, CANDIDATES, improving, [result()]).label is None
        result_ = outcome(GATES, CANDIDATES, improving, [result()], changes_left=False)
        assert result_.label == "accepted"

    def test_after_going_back(self):  # M48
        # The run that crashed was undone: the new run is compared with the
        # one it was planned from.
        crashed = Run(topology(1), result={"ok": False, "stages": {}}, undone=1)
        runs = [run(overlap=0.80), crashed, run(overlap=0.805, version=2)]
        assert status(criteria(CANDIDATES, runs), "C5") == "pass"
        crashed.undone = None
        assert status(criteria(CANDIDATES, runs), "C5") == "unknown"

    def test_never_over_a_failing_term(self):  # S12
        runs = [run(), run(version=1, A_B_C=(0.5, False))]
        result_ = outcome(GATES, CANDIDATES, runs, [result()], changes_left=False)
        assert status(result_.checks, "C5") == "pass"
        assert result_.label == "not_acceptable" and "C3 fail" in result_.message


# ---------------------------------------------------------------------- outcome

GATES = [check_mapping(101.0), check_units(LINKED, []), Check("G3", "pass")]
DONE = [run(), run(version=1)]


class TestOutcome:
    def test_accepted(self):
        result_ = outcome(GATES, CANDIDATES, DONE, [result()])
        assert result_.label == "accepted" and not result_.caveats
        assert "one rerun only" in result_.notes[0]

    def test_accepted_with_caveats(self):
        runs = [run(), run(overlap=0.805, version=1, A_B=(0.66, False))]
        result_ = outcome(GATES, CANDIDATES, runs, [result()])
        assert result_.label == "accepted_with_caveats" and result_.caveats

    def test_a_caveat_from_a_gate(self):
        forced = [check_mapping(111.0, force_mapping=True), *GATES[1:]]
        assert outcome(forced, CANDIDATES, DONE, [result()]).label == (
            "accepted_with_caveats"
        )

    def test_the_final_itp_is_run_again_first(self):  # M10
        assert outcome(GATES, CANDIDATES, DONE).label is None
        assert "rerun the final itp once" in outcome(GATES, CANDIDATES, DONE).message
        dev = outcome(GATES, CANDIDATES, DONE, [result()] * 2, profile="dev")
        assert dev.label is None and "rerun the final itp 3 times" in dev.message
        assert (
            outcome(GATES, CANDIDATES, DONE, [result()] * 3, profile="dev").label
            == "accepted"
        )

    def test_an_unstable_rerun(self):
        reruns = [result(), result(lincs=2)]
        result_ = outcome(GATES, CANDIDATES, DONE, reruns)
        assert result_.label is None and result_.checks[0].status == "fail"
        many = [run(version=n) for n in range(10)]
        assert outcome(GATES, CANDIDATES, many, reruns).label == "not_acceptable"

    def test_not_acceptable_at_the_limit(self):  # S10
        failing = [run(version=n, A_B_C=(0.5, False)) for n in range(10)]
        assert outcome(GATES, CANDIDATES, failing[:9], [result()]).label is None
        result_ = outcome(GATES, CANDIDATES, failing, [result()])
        assert result_.label == "not_acceptable"
        # Why it stopped comes first, then what still fails; one term, singular.
        assert result_.message.startswith(
            "the limit of 10 iterations is reached (S10); "
        )
        assert "C3 fail: 1 term ✗ or mean-off: A-B-C" in result_.message
        # The limit says it even when no change is left either.
        last = outcome(GATES, CANDIDATES, failing, [result()], changes_left=False)
        assert last.message.startswith("the limit of 10 iterations is reached (S10); ")

    def test_not_acceptable_when_no_change_is_left(self):  # S10, M39
        unstable = Run(topology(1), comparison(), result(lincs=2), 101.0, 0.80)
        for last in (
            unstable,
            run(overlap=0.45, version=1),
            run(version=1, A_B_C=(0.5, False)),
        ):
            runs = [run(), last]
            assert outcome(GATES, CANDIDATES, runs, [result()]).label is None
            result_ = outcome(GATES, CANDIDATES, runs, [result()], changes_left=False)
            assert result_.label == "not_acceptable"
            assert "no allowed change is left" in result_.message
        # Every criterion met: the reruns still come first, and must be stable.
        assert outcome(GATES, CANDIDATES, DONE, changes_left=False).label is None
        rerun = outcome(GATES, CANDIDATES, DONE, [result(lincs=2)], changes_left=False)
        assert rerun.label == "not_acceptable" and "C1 fail" in rerun.message

    def test_missing_data_never_passes(self):
        runs = [run(), run(overlap=None, version=1)]
        assert outcome(GATES, CANDIDATES, runs, [result()]).label is None
        many = [run(version=n) for n in range(9)] + [run(overlap=None, version=9)]
        assert outcome(GATES, CANDIDATES, many, [result()]).label == "not_acceptable"

    def test_needs_mapping(self):  # G1
        gates = [check_mapping(112.0), *GATES[1:]]
        assert outcome(gates, CANDIDATES, []).label == "needs_mapping"

    @pytest.mark.parametrize(
        "gate",
        [
            check_mapping(None),
            check_units(LINKED, None),
            check_units(LINKED | {"dummies": {"X": ["A"]}}, []),
            Check("G3", "fail", "molecules split by the box"),
        ],
    )
    def test_needs_review(self, gate):  # G1 unknown, G2, G3
        assert outcome([gate], CANDIDATES, DONE, [result()]).label == "needs_review"

    def test_no_run_yet(self):
        assert outcome(GATES, CANDIDATES, []).label is None


class TestItpToUse:  # U, M33, M48
    """The last stable itp, unless an earlier stable one is clearly better."""

    def unstable(self):
        return Run(topology(9), comparison(), result(lincs=3), 101.0, 0.80)

    def test_no_stable_run(self):
        assert itp_to_use(CANDIDATES, [self.unstable()]) is None

    def test_the_last_stable_one(self):
        runs = [run(overlap=0.80), run(overlap=0.81, version=1), self.unstable()]
        assert itp_to_use(CANDIDATES, runs) == 2

    def test_within_the_margins(self):  # same failing term, 0.009 more overlap
        runs = [
            run(overlap=0.809, A_B=(0.5, False)),
            run(overlap=0.80, A_B=(0.5, False)),
        ]
        assert itp_to_use(CANDIDATES, runs) == 2

    def test_a_higher_overlap(self):  # same failing term, 0.01 more overlap
        runs = [
            run(overlap=0.81, A_B=(0.5, False)),
            run(overlap=0.80, A_B=(0.5, False)),
        ]
        assert itp_to_use(CANDIDATES, runs) == 1

    def test_a_better_sasa_band(self):
        runs = [run(sasa=103.0), run(sasa=107.0)]
        assert itp_to_use(CANDIDATES, runs) == 1

    def test_a_term_fixed(self):
        runs = [run(B_C=(0.5, False)), run(A_B=(0.5, False), B_C=(0.5, False))]
        assert itp_to_use(CANDIDATES, runs) == 1

    def test_fixed_only_past_the_margin(self):  # OC 0.66 passes, but isn't 0.67
        runs = [
            run(A_B=(0.66, False), B_C=(0.5, False)),
            run(A_B=(0.5, False), B_C=(0.5, False)),
        ]
        assert itp_to_use(CANDIDATES, runs) == 2

    def test_fixed_and_broken(self):  # one term fixed, another broken
        runs = [run(B_C=(0.5, False)), run(A_B=(0.5, False))]
        assert itp_to_use(CANDIDATES, runs) == 2

    def test_mean_off_isnt_fixed(self):  # OC 0.90, but its mean is off
        runs = [run(A_B=(0.9, True)), run(A_B=(0.5, False))]
        assert itp_to_use(CANDIDATES, runs) == 2

    def test_a_worse_sasa_band(self):  # fewer failing terms, but SASA beyond 10 %
        runs = [run(sasa=112.0), run(sasa=104.0, A_B=(0.5, False))]
        assert itp_to_use(CANDIDATES, runs) == 2

    def test_c4_lost(self):
        runs = [run(overlap=0.49), run(overlap=0.60, A_B=(0.5, False))]
        assert itp_to_use(CANDIDATES, runs) == 2

    def test_unstable_and_undone_runs_are_left_out(self):
        undone = run(overlap=0.90)
        undone.undone = 1
        runs = [run(overlap=0.80, A_B=(0.5, False)), undone, self.unstable()]
        assert itp_to_use(CANDIDATES, runs) == 1

    def test_of_several(self):  # fewest failing, then overlap, then the later
        bad = {"A_B": (0.5, False), "B_C": (0.5, False), "C_D": (0.5, False)}
        runs = [
            run(overlap=0.85, C_D=(0.5, False)),
            run(overlap=0.82),
            run(overlap=0.82, version=1),
            run(overlap=0.80, **bad),
        ]
        assert itp_to_use(CANDIDATES, runs) == 3

    def test_missing_data(self):  # an earlier run without SASA can't be better
        runs = [run(sasa=None), run(A_B=(0.5, False))]
        assert itp_to_use(CANDIDATES, runs) == 2
