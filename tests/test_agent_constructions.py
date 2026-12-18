"""
Tests for shaker/agent/constructions.py: what iteration 1 builds in full, on made-up
molecules with a written trajectory. Not in the suite: NAPH, 2T and LTRP built
from their AA data give the same itps as our earlier runs.
"""

import MDAnalysis as md
import numpy as np
import pytest
from agent_test_data import survey_of
from scipy.spatial.transform import Rotation
from scipy.stats import norm

from shaker import measure_bonded_terms, rigid_units
from shaker.agent import Action, Candidates, Policy, start_topology, targets

pytestmark = [  # MDAnalysis on files that it wrote itself
    pytest.mark.filterwarnings(f"ignore:{message}")
    for message in (
        "missing dimension",
        "Empty box",
        "Reload offsets",
        "Unknown masses",
        "Reader has no dt",
    )
]
N = 200
QUANTILES = (np.arange(N) + 0.5) / N


def along(beads, jitter):
    """Coordinates (Å) of every frame from ``{bead: one position or one per frame}``."""
    rng = np.random.default_rng(0)
    xyz = np.array([np.broadcast_to(p, (N, 3)) for p in beads.values()], float)
    return np.swapaxes(xyz, 0, 1) + rng.normal(0, jitter, (N, len(beads), 3))


class Case:
    """A molecule's trajectory, turned and moved at random, and its candidates."""

    def __init__(self, folder, survey, beads, jitter=0.04):
        self.folder, self.survey = folder, survey
        dummies = survey["dummies"]
        self.mapping = {
            "MOL": {
                b: {"type": "U" if b in dummies else "TC5", "atoms": []} for b in beads
            }
        }
        xyz = along(beads, jitter)
        self.universe = md.Universe.empty(
            len(beads), 1, atom_resindex=[0] * len(beads), trajectory=True
        )
        for name, values in (
            ("name", list(beads)),
            ("resname", ["MOL"]),
            ("resid", [1]),
        ):
            self.universe.add_TopologyAttr(name, values)
        self.universe.dimensions = [100, 100, 100, 90, 90, 90]
        turns = Rotation.random(N, random_state=1)
        self.files = [str(folder / f"cg_mapped.{x}") for x in ("gro", "xtc")]
        with md.Writer(self.files[1], len(beads)) as w:
            for turn, frame in zip(turns, xyz):
                self.universe.atoms.positions = turn.apply(frame) + 50
                w.write(self.universe.atoms)
        self.universe.atoms.write(self.files[0])
        self.universe = md.Universe(*self.files)
        aa = measure_bonded_terms(self.universe, "MOL", **targets(survey))
        self.candidates = Candidates(survey, aa)

    def start(self, **options):
        return start_topology(
            self.mapping, "MOL", self.candidates, *self.files, self.folder, **options
        )

    def check(self, start):
        """Iteration 1 with every bond outside the units."""
        bonds = [
            Action("add_bond", self.candidates.find(link["beads"]).id, "neighbours")
            for link in self.survey["links"]
            if not start.is_inside_unit(link["beads"])
        ]
        return Policy(self.candidates, start).check(bonds)


def terms(topology):
    return {("-".join(t.beads), t.kind) for t in topology.terms}


def excluded(topology):
    return {frozenset(e.beads) for e in topology.exclusions}


def pairs(first, second):
    return {frozenset((a, b)) for a in first for b in second if a != b}


# ------------------------------------------------------------------ rigid units

# Two rings sharing the bead C in the middle, as in naphthalene, with F on E.
FUSED = survey_of("AB", "AC", "AD", "BC", "BE", "CD", "CE", "DE", "EF")
FLAT = {
    "A": [-2.1, 1.45, 0],
    "B": [-2.1, -1.45, 0],
    "C": [0, 0, 0],
    "D": [2.1, 1.45, 0],
    "E": [2.1, -1.45, 0],
    "F": [5.0, -2.5, 0],
}
# Five beads on a circle: each lies outside the frames of the others.
PENTAGON = survey_of("AB", "BC", "CD", "DE", "AE", "AC", "AD", beads="ABCDE")
CIRCLE = {
    bead: [3 * np.cos(2 * np.pi * i / 5), 3 * np.sin(2 * np.pi * i / 5), 0]
    for i, bead in enumerate("ABCDE")
}


@pytest.fixture(scope="module")
def fused(tmp_path_factory):
    return Case(tmp_path_factory.mktemp("fused"), FUSED, FLAT)


@pytest.fixture(scope="module")
def hinge(fused):
    return fused.start()


class TestHinge:  # X02
    def test_frame(self, hinge):
        (unit,) = hinge.units
        assert unit["beads"] == list("ABCDE") and unit["frame"] == list("ABDE")
        assert (unit["kind"], unit["diagonal"], unit["status"]) == (
            "hinge",
            True,
            "rigid",
        )
        assert 0 < unit["worst_p95"] < unit["worst_max"] < 0.2

    def test_terms(self, hinge):
        assert terms(hinge) == {
            *((pair, "constraint") for pair in ("A-B", "A-D", "B-D", "B-E", "D-E")),
            ("A-B-D-E", "improper"),
        }
        assert hinge.find("AB").ref == pytest.approx(0.29, abs=2e-3)
        assert hinge.find("BD").ref == pytest.approx(0.5104, abs=2e-3)
        improper = hinge.find("ABDE")
        assert abs(improper.ref) == pytest.approx(180, abs=1) and improper.k == 250
        assert {c.rule for t in hinge.terms for c in t.changes} == {"X02"}

    def test_site_masses_and_exclusions(self, hinge):
        (site,) = hinge.sites
        assert (site.bead, site.section, site.funct) == ("C", "virtual_sitesn", 3)
        assert site.frame == list("ABDE")
        assert site.params == pytest.approx([0.25] * 4, abs=0.01)
        masses = {bead: info.get("mass") for bead, info in hinge.beads.items()}
        assert masses == dict.fromkeys("ABDE", 45.0) | {"C": 0.0, "F": None}
        assert excluded(hinge) == pairs("ABCDE", "ABCDE")  # R03
        assert {c.rule for e in hinge.exclusions for c in e.changes} == {"R03"}

    def test_the_fold_is_measured_in_every_run(self, fused, hinge):
        assert "ABDE" in map("".join, fused.candidates.targets["dihed_tgts"])

    def test_iteration1(self, fused, hinge, tmp_path):
        verdict = fused.check(hinge)
        assert not verdict.errors and not verdict.warnings
        assert verdict.topology.find("EF") is not None
        verdict.topology.write(tmp_path / "MOL.itp")
        assert "[ virtual_sitesn ]" in (tmp_path / "MOL.itp").read_text()

    def test_a_bond_is_still_needed_for_the_rest(self, fused, hinge):  # R41
        errors = Policy(fused.candidates, hinge).check([]).errors
        assert [(e.rule, e.terms) for e in errors] == [("R41", ["F"])]

    def test_another_frame_with_a_reason(self, fused):
        (unit,) = fused.start(frames={tuple("BAED"): "E holds F"}).units
        assert unit["frame"] == list("BAED") and unit["reason"] == "E holds F"

    @pytest.mark.parametrize(
        "frame, reason, message",
        [
            ("BAED", " ", "say why"),
            ("DABE", "why", "X02 .* a diagonal hinge is buildable"),
            ("ABD", "why", "X02 .* a hinge is buildable"),
            ("ABCF", "why", "No rigid unit has these frames"),
        ],
    )
    def test_frames_that_are_refused(self, fused, frame, reason, message):
        with pytest.raises(ValueError, match=message):
            fused.start(frames={tuple(frame): reason})

    def test_flexible_units_get_ordinary_terms(self, tmp_path):
        case = Case(tmp_path, FUSED, FLAT, jitter=0.3)
        start = case.start()
        assert not (start.units or start.terms or start.sites or start.exclusions)

    def test_given_units(self, fused):  # X06
        units = rigid_units(
            fused.universe, "MOL", FUSED, beads=list("ABCDEF"), verbose=False
        )
        (unit,) = fused.start(units=units).units
        assert unit["beads"] == list("ABCDEF") and "F" in unit["frame"]


@pytest.fixture(scope="module")
def pentagon(tmp_path_factory):
    return Case(tmp_path_factory.mktemp("pentagon"), PENTAGON, CIRCLE)


class TestTriangle:  # X03
    def test_only_when_no_hinge_is_buildable(self, pentagon):
        start = pentagon.start()
        (unit,) = start.units
        assert unit["kind"] == "triangle" and len(unit["frame"]) == 3
        assert len(start.terms) == 3 and {t.kind for t in start.terms} == {"constraint"}
        assert {t.changes[0].rule for t in start.terms} == {"X03"}
        assert {s.bead for s in start.sites} == set("ABCDE") - set(unit["frame"])
        assert {(s.section, s.funct) for s in start.sites} == {("virtual_sites3", 1)}
        assert all(s.frame == unit["frame"] for s in start.sites)
        masses = {start.beads[b]["mass"] for b in unit["frame"]}
        assert masses == {60.0}  # its own 36 and a third of two sites
        assert excluded(start) == pairs("ABCDE", "ABCDE")
        assert pentagon.check(start).ok

    def test_sites_come_back_to_their_place(self, pentagon):
        for site in pentagon.start().sites:
            o, p, q = (np.array(CIRCLE[b]) for b in site.frame)
            a, b = site.params
            assert o + a * (p - o) + b * (q - o) == pytest.approx(
                np.array(CIRCLE[site.bead]), abs=0.02
            )


# ----------------------------------------------------------- divide and conquer

# Two triangles turning around the axis through their dummies X and Y.
LINKED = survey_of(
    *("AB", "AC", "BC", "DE", "DF", "EF"),
    beads="ABCXDEFY",
    dummies={"X": list("ABC"), "Y": list("DEF")},
    dummy_links=[{"dummies": ("X", "Y"), "beads": ("C", "D")}],
)
SHARP = 40 + 10 * norm.ppf(QUANTILES)
BORDERLINE = 60 + 50 * norm.ppf(QUANTILES)
UNIFORM = 360 * QUANTILES


def linked(torsion, **other):
    """Fragment D-E-F is turned by `torsion` (degrees, one per frame) around x."""
    second = {"D": [2.6, 0.3, 0], "E": [4.9, 1.2, 0], "F": [4.3, -1.5, 0]}
    turn = Rotation.from_rotvec(np.radians(torsion)[:, None] * [1, 0, 0])
    return {
        "A": [-0.3, -1.5, 0],
        "B": [-0.9, 1.2, 0],
        "C": [1.4, 0.3, 0],
        "X": [0, 0, 0],
        **{bead: turn.apply(position) for bead, position in second.items()},
        "Y": [4.1, 0, 0],
    } | other


def hop(first, second):
    """A bead that is half of the time at each of two places."""
    return np.where(np.arange(N)[:, None] % 2, first, second)


LINK = {("X-Y", "bond"), ("B-C-Y", "angle"), ("E-D-X", "angle")}
TORSION = {("A-X-Y", "angle"), ("X-Y-F", "angle"), ("A-X-Y-F", "proper")}


@pytest.fixture(scope="module")
def fragments(tmp_path_factory):
    return Case(tmp_path_factory.mktemp("fragments"), LINKED, linked(SHARP))


@pytest.fixture(scope="module")
def link(fragments):
    return fragments.start()


class TestDivideAndConquer:  # X08
    def test_dummies(self, link):
        sites = {s.bead: s for s in link.sites}
        assert sites["X"].frame == list("ABC") and sites["Y"].frame == list("DEF")
        for site in sites.values():
            assert (site.section, site.funct) == ("virtual_sitesn", 3)
            assert sum(site.params) == pytest.approx(1, abs=1e-4)
        assert all("mass" not in info for info in link.beads.values())

    def test_terms(self, link):
        assert terms(link) == LINK | TORSION
        assert link.find("XY").ref == pytest.approx(0.41, abs=2e-3)
        assert link.find("BCY").ref == pytest.approx(165, abs=1)
        assert link.find("AXY").ref == pytest.approx(101.3, abs=1)
        assert {c.rule for t in link.terms for c in t.changes} == {"X08"}

    def test_the_stiff_dummy_bond_stays_a_bond(self, link):  # X04
        bond = link.find("XY")
        assert bond.k == 25000 and bond.capped_from > 25000

    def test_exclusions_between_the_fragments(self, link):  # R03
        assert excluded(link) == pairs("ABC", "DEF")

    def test_what_to_watch_without_a_term(self, fragments, link):  # X09
        watched = set(map("".join, fragments.candidates.targets["dihed_tgts"]))
        assert {"ABCY", "FEDX"} <= watched
        assert "link" in fragments.candidates.find("ABCY").tags

    def test_iteration1(self, fragments, link):
        verdict = fragments.check(link)
        assert not verdict.errors and not verdict.warnings
        sides = {("-".join(b), "constraint") for b in ("AB", "AC", "BC", "DE")}
        assert sides <= terms(verdict.topology)

    @pytest.mark.parametrize("torsion", [BORDERLINE, UNIFORM])
    def test_a_torsion_without_sharp_minima_waits(self, tmp_path, torsion):  # R24
        case = Case(tmp_path, LINKED, linked(torsion))
        assert terms(case.start()) == LINK
        assert {"borderline", "flat"} & set(case.candidates.find("AXYF").tags)

    def test_a_torsion_with_two_sharp_minima_goes_in(self, tmp_path):  # R24
        two = np.where(np.arange(N) % 2, SHARP, SHARP + 180)
        case = Case(tmp_path, LINKED, linked(two))
        assert terms(case.start()) == LINK | TORSION
        assert {"multimodal", "sharp"} <= set(case.candidates.find("AXYF").tags)

    def test_a_multimodal_linking_angle_waits(self, tmp_path):  # R32
        b = hop([-0.9, 1.2, 0], [-0.3, 2.4, 0])
        case = Case(tmp_path, LINKED, linked(SHARP, B=b))
        assert terms(case.start()) == LINK - {("B-C-Y", "angle")} | TORSION
        assert "multimodal" in case.candidates.find("BCY").tags

    def test_a_multimodal_angle_holds_back_the_torsion(self, tmp_path):  # R22, R32
        a = hop([-0.3, -1.5, 0], [0.5, -1.5, 0])
        case = Case(tmp_path, LINKED, linked(SHARP, A=a))
        assert terms(case.start()) == LINK
        assert "multimodal" in case.candidates.find("AXY").tags

    @pytest.mark.parametrize(
        "pairs, linking", [(("CD", "AD"), "B-C-Y"), (("AD",), "B-A-Y")]
    )
    def test_the_linking_angle_is_at_a_linking_bead(self, fragments, pairs, linking):
        links = [{"dummies": ("X", "Y"), "beads": tuple(pair)} for pair in pairs]
        survey = LINKED | {"dummy_links": links}
        aa = measure_bonded_terms(fragments.universe, "MOL", **targets(survey))
        start = start_topology(
            fragments.mapping,
            "MOL",
            Candidates(survey, aa),
            *fragments.files,
            fragments.folder,
        )
        other = LINK - {("B-C-Y", "angle")}
        assert terms(start) == other | {(linking, "angle")} | TORSION

    def test_the_torsion_angle_is_type_10_if_it_reaches_140(self, tmp_path):  # R16
        tilt = norm.ppf(QUANTILES[np.random.default_rng(3).permutation(N)])
        angle = np.radians(115 + 13 * tilt)
        a = 1.5 * np.array([np.cos(angle), -np.sin(angle), 0 * angle]).T
        case = Case(tmp_path, LINKED, linked(SHARP, A=a, B=[-1.4, 0.9, 0]))
        start = case.start()
        assert "reaches_140" in case.candidates.find("AXY").tags
        assert start.find("AXY").funct == 10 and start.find("XYF").funct == 1

    def test_a_fused_fragment_is_a_hinge_with_its_dummy(self, tmp_path):
        survey = survey_of(
            *("AB", "AG", "BC", "BG", "CG", "DE", "DF", "EF"),
            beads="ABCGXDEFY",
            dummies={"X": list("ABCG"), "Y": list("DEF")},
            dummy_links=[{"dummies": ("X", "Y"), "beads": ("C", "D")}],
        )
        square = {"A": [-1.5, 0, 0], "B": [0, 1.5, 0], "C": [1.5, 0, 0]}
        beads = {**square, "G": [0, -1.5, 0], "X": [0, 0, 0]}
        moved = {k: v for k, v in linked(SHARP).items() if k in "DEFY"}
        case = Case(tmp_path, survey, beads | moved)
        start = case.start()
        assert start.units[0]["sites"] == []
        assert start.sites[0].bead == "X" and len(start.sites[0].frame) == 4
        assert excluded(start) == pairs("ABCG", "ABCG") | pairs("ABCG", "DEF")
        verdict = case.check(start)
        assert not verdict.errors and not verdict.warnings
