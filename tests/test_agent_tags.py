"""Tests for shaker/agent/tags.py: candidates, their tags and the sets built on them.

`data/distributions` holds the survey and the AA and iteration-1 CG histograms
of three molecules (200 ns runs), the ones behind the Phase 0 fixtures.
"""

import inspect
import json
from pathlib import Path

import numpy as np
import pytest

from shaker import bonded_estimator, compare_bonded
from shaker.agent import Candidates, Exclusion, Term, Topology, reproduced, targets
from shaker.agent import tags as tags_module

HERE = Path(__file__).parent
FIXTURES = HERE.parent / "evals" / "phase0" / "fixtures"
MOLECULES = ("1MNA", "GPC", "TPP")
CATEGORIES = {"distances": "dist_tgts", "angles": "ang_tgts", "dihedrals": "dihed_tgts"}

BINS = {
    "distances": np.arange(0.1, 50, 0.2),
    "angles": np.arange(1.0, 180, 2.0),
    "dihedrals": np.arange(-179.0, 180, 2.0),
}


class Molecule:
    """A frozen molecule: candidates, comparison and its bonds-only topology."""

    def __init__(self, name):
        data = np.load(HERE / "data" / "distributions" / f"{name}.npz")
        self.survey = json.loads(str(data["survey"]))
        self.targets = json.loads(str(data["targets"]))
        aa, cg = (
            {
                category: {
                    "targets": self.targets[key],
                    "bins": data[f"bins_{category}"],
                    "hist": data[f"{run}_{category}"],
                }
                for category, key in CATEGORIES.items()
            }
            for run in ("aa", "cg")
        )
        self.candidates = Candidates(self.survey, aa)
        self.comparison = compare_bonded(aa, cg)
        self.fixture = json.loads((FIXTURES / f"{name}.json").read_text())
        self.topology = Topology("LIG", {b: {} for b in self.survey["neighbours"]})
        for t in self.fixture["iteration1"]["topology"]:
            self.topology.add(Term(t["kind"], t["beads"], 1, t["ref"], k=t.get("k")))

    def names(self, candidates):
        return [c.name for c in candidates]


@pytest.fixture(scope="module", params=MOLECULES)
def molecule(request):
    return Molecule(request.param)


@pytest.fixture(scope="module")
def molecules():
    return {name: Molecule(name) for name in MOLECULES}


def survey_of(*bonds, beads="ABCDEF", dummies=None, dummy_links=()):
    """A survey with these neighbour pairs, with `bead_neighbours`' own paths."""
    from shaker.mapper import _bead_paths, _bead_rings

    near = {b: [x for x in beads if {b, x} in map(set, bonds)] for b in beads}
    return {
        "neighbours": near,
        "links": [{"beads": tuple(b), "kinds": ["direct"]} for b in bonds],
        "rings": _bead_rings(near),
        **_bead_paths(near),
        "dummies": dummies or {},
        "dummy_links": list(dummy_links),
    }


def gauss(category, *peaks):
    """Histogram with peaks (centre, sd, weight), periodic for dihedrals."""
    x = BINS[category]
    total = np.zeros_like(x)
    for centre, sd, weight in peaks:
        d = x - centre
        if category == "dihedrals":
            d = (d + 180) % 360 - 180
        peak = np.exp(-(d**2) / (2 * sd**2))
        total += weight * peak / peak.sum()
    return total / (total.sum() * np.diff(x).mean())


def measured(**by_category):
    """`measure_bonded_terms`-like dict from ``{"A-B": [peaks]}`` per category."""
    return {
        category: {
            "targets": [term.split("-") for term in terms],
            "bins": BINS[category],
            "hist": [gauss(category, *peaks) for peaks in terms.values()],
        }
        for category, terms in by_category.items()
    }


def tags_of(survey, category, term, *peaks):
    return Candidates(survey, measured(**{category: {term: peaks}})).find(
        term.split("-")
    )


CHAIN = survey_of("AB", "BC", "CD", "DE", "EF")


class TestFrozenMolecules:
    """Same tags as the Phase 0 fixtures. Their `hints` are older than Shaker's
    peak detector (evals/phase0/README.md), so peaks are checked against that."""

    def test_same_candidates_numbers_and_tags(self, molecule):
        by_kind = molecule.fixture["candidates"]
        for old in by_kind["pairs"] + by_kind["angles"] + by_kind["dihedrals"]:
            new = molecule.candidates[old["id"]]
            assert new.beads == tuple(old["beads"])
            assert new.aa["mean"] == pytest.approx(old["aa"]["mean"], abs=0.011)
            assert new.aa["sd"] == pytest.approx(old["aa"]["sd"], abs=0.011)
            expected = set(old["aa"]["tags"])
            if old["aa"].get("reaches_140"):
                expected.add("reaches_140")
            if old.get("close_pair"):
                expected.add("close_pair")
            flags = {"multimodal", "near-linear", "planar"}
            assert set(new.tags) - flags == expected, new.name
            for flag in ("near-linear", "planar"):
                assert (flag in new.tags) == (flag in old["aa"]["hints"]), new.name
            assert (new.link is not None) == old.get("neighbours", False)

    def test_flags_are_shakers(self, molecule):
        for c in molecule.candidates:
            assert set(c.aa["flags"]) <= set(c.tags)

    def test_every_target_is_a_candidate(self, molecule):
        expected = targets(molecule.survey)
        for category, key in CATEGORIES.items():
            kind = {"distances": "pair"}.get(category, category[:-1])
            got = [c.beads for c in molecule.candidates if c.kind == kind]
            assert got == [tuple(t) for t in expected[key]]
            assert [list(t) for t in expected[key]] == molecule.targets[key]

    @pytest.mark.parametrize(
        "name, expected",
        [
            (
                "1MNA",
                {
                    "AMD1-CO1-ARO1": ["obvious", "spans P02"],
                    "CO1-ARO1-ARO2": ["spans P06"],
                    "CO1-ARO1-ARO3": ["spans P07"],
                },
            ),
            ("GPC", {"C1-P1-ALC1": ["obvious"]}),
            (
                "TPP",
                {
                    "PYR1-PYR3-PYR2": ["obvious"],
                    "PYR2-PYR3-THA1": ["spans P09"],
                    "PYR3-THA1-THA2": ["spans P15"],
                    "THA1-THA2-C1": ["obvious", "spans P20"],
                    "THA2-C1-P1": ["spans P24"],
                    "C1-P1-P2": ["spans P27"],
                },
            ),
        ],
    )
    def test_iteration2(self, molecules, name, expected):
        m = molecules[name]
        found = m.candidates.iteration2(m.comparison, m.topology)
        assert {m.candidates[i].name: why for i, why in found.items()} == expected

    def test_same_geometry(self, molecules):
        for name, pair, keep in (
            # near-linear one involved: the one further from 180°
            ("1MNA", ("CO1-ARO1-ARO2", "CO1-ARO1-ARO3"), "CO1-ARO1-ARO2"),
            # otherwise the stiffer one
            ("TPP", ("PYR1-PYR3-THA1", "PYR2-PYR3-THA1"), "PYR1-PYR3-THA1"),
        ):
            c = molecules[name].candidates
            x, y = (c.find(p.split("-")) for p in pair)
            assert c.same_dof(x, y) and c.same_dof(y, x)
            assert c.preferred(x, y).name == c.preferred(y, x).name == keep

    def test_open_close_pairs(self, molecules):
        m = molecules["GPC"]
        assert m.names(m.candidates.open_close_pairs(m.topology)) == [
            "NC3-P1",
            "C1-ALC1",
            "P1-ALC2",
        ]


class TestTargets:
    def test_all_pairs_chain_and_skip_bead_terms(self):
        got = targets(survey_of("AB", "BC", "CD", beads="ABCD"))
        assert len(got["dist_tgts"]) == 6
        assert ("A", "B", "C") in got["ang_tgts"]
        assert ("A", "B", "D") in got["ang_tgts"]  # skips C
        assert got["dihed_tgts"] == [("A", "B", "C", "D")]


class TestTags:
    def test_thresholds_are_the_estimators(self):
        defaults = inspect.signature(bonded_estimator).parameters
        assert defaults["res_bend_angle"].default == tags_module.TYPE10_ANGLE
        assert defaults["res_bend_fraction"].default == tags_module.TYPE10_FRACTION

    @pytest.mark.parametrize("weight, expected", [(0.005, False), (0.02, True)])
    def test_reaches_140(self, weight, expected):
        c = tags_of(CHAIN, "angles", "A-B-C", (100, 3, 1 - weight), (150, 1.5, weight))
        assert ("reaches_140" in c.tags) is expected

    @pytest.mark.parametrize("sd, expected", [(23, True), (28, False)])
    def test_stiff_enough_angle(self, sd, expected):
        c = tags_of(CHAIN, "angles", "A-B-C", (90, sd, 1))
        assert ("stiff_enough" in c.tags) is expected

    @pytest.mark.parametrize(
        "peaks, tag, stiff",
        [
            ([(60, 20, 1)], "sharp", True),
            ([(90, 20, 1), (-90, 20, 1)], "sharp", True),  # broad only as a whole
            ([(0, 48, 1)], "borderline", False),
            ([(0, 1000, 1)], "flat", False),
            ([(0, 75, 1)], "flat", False),
        ],
    )
    def test_dihedrals_by_their_widest_peak(self, peaks, tag, stiff):
        c = tags_of(CHAIN, "dihedrals", "A-B-C-D", *peaks)
        assert {"sharp", "borderline", "flat"} & set(c.tags) == {tag}
        assert c.tags.count(tag) == 1
        assert ("stiff_enough" in c.tags) is stiff

    @pytest.mark.parametrize(
        "term, mean, expected",
        [("A-C", 5.0, True), ("A-C", 6.0, False), ("A-B", 3.0, False)],
    )
    def test_close_pair(self, term, mean, expected):
        c = tags_of(CHAIN, "distances", term, (mean, 0.2, 1))
        assert ("close_pair" in c.tags) is expected
        assert (c.link is not None) is (term == "A-B")

    def test_skip_bead(self):
        data = measured(
            angles={"A-B-C": [(90, 5, 1)], "A-B-D": [(90, 5, 1)]},
            dihedrals={"A-B-C-D": [(0, 20, 1)], "A-B-C-E": [(0, 20, 1)]},
        )
        skips = [c.name for c in Candidates(CHAIN, data) if "skip_bead" in c.tags]
        assert skips == ["A-B-D", "A-B-C-E"]

    def test_no_data_is_an_error_not_a_tag(self):
        data = measured(angles={"A-B-C": [(90, 5, 1)]})
        data["angles"]["hist"][0][:] = 0
        with pytest.raises(ValueError, match="No AA data for A-B-C"):
            Candidates(CHAIN, data)


class TestDivideAndConquer:
    """Two triangles A-B-C and D-E-F joined at C-D, with dummies U and V."""

    survey = survey_of(
        *("AB", "BC", "AC", "DE", "EF", "DF"),
        beads="ABCUDEFV",
        dummies={"U": ["A", "B", "C"], "V": ["D", "E", "F"]},
        dummy_links=[{"dummies": ("U", "V"), "beads": ("C", "D"), "kinds": ["direct"]}],
    )

    def test_beads_that_never_interact_are_no_close_pairs(self):
        terms = {"C-D": [(3, 0.1, 1)], "A-U": [(2, 0.1, 1)], "U-V": [(4, 0.1, 1)]}
        for c in Candidates(self.survey, measured(distances=terms)):
            assert "close_pair" not in c.tags, c.name

    def test_terms_through_a_dummy(self):
        data = measured(
            angles={"B-C-V": [(140, 5, 1)], "A-B-C": [(60, 2, 1)]},
            dihedrals={"A-U-V-F": [(180, 11, 1)]},
        )
        candidates = Candidates(self.survey, data)
        assert [c.name for c in candidates if "link" in c.tags] == [
            "B-C-V",
            "A-U-V-F",
        ]
        assert not any("skip_bead" in c.tags for c in candidates)


class TestCandidates:
    def test_lookup(self):
        candidates = Candidates(CHAIN, measured(angles={"A-B-C": [(90, 5, 1)]}))
        assert candidates["A01"] is candidates.find("CBA")
        assert candidates.find("ACB") is None
        with pytest.raises(KeyError, match="A02"):
            candidates["A02"]

    def test_terms_measured_later_continue_the_numbers(self):
        candidates = Candidates(CHAIN, measured(angles={"A-B-C": [(90, 5, 1)]}))
        first = candidates["A01"]
        candidates.add(measured(angles={"C-B-A": [(90, 5, 1)], "B-C-D": [(90, 5, 1)]}))
        assert [(c.id, c.name) for c in candidates] == [
            ("A01", "A-B-C"),
            ("A02", "B-C-D"),
        ]
        assert candidates["A01"] is first


class TestSameGeometry:
    def candidates(self, survey, angles):
        return Candidates(survey, measured(angles={a: [(90, 5, 1)] for a in angles}))

    def spanned(self, survey, skip):
        angles = ["-".join(a) for a in survey["angles"] + survey["skip_angles"]]
        c = self.candidates(survey, angles)
        return {x.name for x in c.spanned(c.find(skip))}

    def test_a_skip_bead_angle_spans_its_chain_angles(self):
        assert self.spanned(CHAIN, "ABD") == {"A-B-C", "B-C-D"}
        assert self.spanned(CHAIN, "ACE") == {"A-B-C", "B-C-D", "C-D-E"}

    def test_a_ring_adds_only_the_angles_on_the_path(self):
        ring = survey_of("AB", "BC", "BD", "CD", beads="ABCD")  # A on triangle BCD
        assert self.spanned(ring, "ACD") == {"A-B-C", "B-C-D"}

    def test_same_dof(self):
        ring = survey_of("AB", "BC", "BD", "CD", beads="ABCD")
        c = self.candidates(ring, ["A-B-C", "A-B-D", "C-B-D", "A-C-D"])
        get = lambda name: c.find(name.split("-"))
        assert c.same_dof(get("A-B-C"), get("A-B-D"))
        assert c.same_dof(get("A-B-C"), get("A-C-D"))  # skip-bead and chain
        assert not c.same_dof(get("A-B-C"), get("A-B-C"))
        branched = survey_of("AB", "BC", "BD", beads="ABCD")  # C and D apart
        c = self.candidates(branched, ["A-B-C", "A-B-D"])
        assert not c.same_dof(c["A01"], c["A02"])

    def test_preferred(self):
        def keep(*peaks):
            angles = dict(zip(("A-B-C", "A-B-D"), ([p] for p in peaks)))
            c = Candidates(CHAIN, measured(angles=angles))
            return c.preferred(*c).name

        assert keep((110, 12, 1), (100, 8, 1)) == "A-B-D"  # the stiffer one
        # unless one is near-linear: then the one further from 180°
        assert keep((110, 12, 1), (160, 8, 1)) == "A-B-C"

    def test_alternatives(self):
        ring = survey_of("AB", "BC", "BD", "CD", "DE", beads="ABCDE")
        c = self.candidates(ring, ["A-B-C", "A-B-D", "B-D-E", "A-C-D"])
        c.add(
            measured(
                distances={"A-D": [(5, 0.1, 1)]},
                dihedrals={"A-B-D-E": [(0, 20, 1)]},
            )
        )
        names = lambda term: ["-".join(b) for b in c.alternatives(c.find(term))]
        # skip-bead angle first, then the chain one, then out of the ring's plane
        assert names("ABC") == ["A-C-D", "A-B-D", "A-B-C-D"]
        assert names("AD") == ["A-C-D", "A-B-D"]
        assert names("ABDE") == ["C-B-D-E", "A-B-D-C"]  # the other ends of B-D

    def test_alternatives_one_step_further_out(self):
        c = Candidates(CHAIN, measured(dihedrals={"B-C-D-E": [(0, 20, 1)]}))
        assert c.alternatives(c["D01"]) == [("A", "C", "D", "E"), ("B", "C", "D", "F")]


class TestWithTopology:
    """A-B-C-D-E-F with A-C distorted, A-B-C broad, B-C-D and C-D-E obvious."""

    def setup_method(self):
        angles = {
            "A-B-C": [(110, 22, 1)],
            "B-C-D": [(100, 8, 1)],
            "C-D-E": [(120, 8, 1)],
            "D-E-F": [(120, 20, 1)],
            "A-B-D": [(100, 8, 1)],  # skip-bead
        }
        pairs = {
            "A-C": [(5.0, 0.2, 1)],
            "B-D": [(5.0, 0.2, 1)],
            "C-E": [(5.2, 0.2, 1)],
            "D-F": [(5.2, 0.2, 1)],
        }
        dihedrals = {"A-B-C-D": [(60, 20, 1)], "B-C-D-E": [(0, 1000, 1)]}
        aa = measured(distances=pairs, angles=angles, dihedrals=dihedrals)
        cg = measured(
            distances=pairs | {"A-C": [(4.0, 0.2, 1)]},
            angles={a: [(70, 25, 1)] for a in angles},
            dihedrals={d: [(-120, 20, 1)] for d in dihedrals},
        )
        self.candidates = Candidates(CHAIN, aa)
        self.comparison = compare_bonded(aa, cg)
        self.top = Topology("MOL", {b: {} for b in "ABCDEF"})

    def iteration2(self):
        found = self.candidates.iteration2(self.comparison, self.top)
        return {self.candidates[i].name: why for i, why in found.items()}

    def later(self):
        return [c.name for c in self.candidates.later(self.comparison, self.top)]

    def test_iteration2(self):
        assert self.iteration2() == {
            "A-B-C": ["spans P01"],
            "B-C-D": ["obvious"],
            "C-D-E": ["obvious"],
        }

    def test_later(self):
        # not the flat torsion
        assert self.later() == [
            *("A-B-C", "B-C-D", "C-D-E", "D-E-F", "A-B-D"),
            "A-B-C-D",
        ]

    def test_reproduced_terms_need_nothing(self):
        for record in self.comparison:
            if record["term"] in ("B-C-D", "A-B-C-D"):
                record.update(status="✓", mean_off=False)
        assert "B-C-D" not in self.iteration2()
        assert not {"B-C-D", "A-B-C-D"} & set(self.later())

    def test_mean_off_is_not_reproduced(self):
        assert reproduced({"status": "✓", "mean_off": False})
        assert not reproduced({"status": "✓", "mean_off": True})
        assert not reproduced({"status": "⚠", "mean_off": False})

    def test_a_missing_comparison_is_an_error(self):
        self.comparison = [r for r in self.comparison if r["term"] != "B-C-D"]
        with pytest.raises(KeyError, match="B-C-D"):
            self.iteration2()

    def test_terms_already_there_are_left_out(self):
        self.top.add(Term("angle", "BCD", 1, 100.0, k=50.0))
        assert "B-C-D" not in self.iteration2()
        assert "B-C-D" not in self.later()

    def test_nothing_in_a_constraint_triangle(self):
        for pair in ("BC", "CD", "BD"):
            self.top.add(Term("constraint", pair, 1, 0.3))
        assert "B-C-D" not in self.iteration2()
        assert "B-C-D" not in self.later()

    def test_nothing_inside_a_rigid_unit(self):
        self.top.units.append({"beads": ["A", "B", "C", "D"], "frame": [], "sites": []})
        assert set(self.iteration2()) == {"C-D-E"}
        assert self.later() == ["C-D-E", "D-E-F"]

    def test_an_excluded_pair_needs_no_angle(self):
        self.top.add(Exclusion("AC"))
        assert "A-B-C" not in self.iteration2()

    def test_open_close_pairs(self):
        names = lambda: [c.name for c in self.candidates.open_close_pairs(self.top)]
        assert names() == ["A-C", "B-D", "C-E", "D-F"]
        self.top.add(Term("angle", "ABC", 1, 110.0, k=20.0))
        self.top.add(Term("bond", "BD", 1, 0.5, k=5000.0))
        self.top.add(Exclusion("CE"))
        assert names() == ["D-F"]


def test_obtuse_triangles():
    ring = survey_of("AB", "BC", "AC", beads="ABC")
    angles = {"A-B-C": [(160, 3, 1)], "B-A-C": [(10, 3, 1)]}
    candidates = Candidates(ring, measured(angles=angles))
    top = Topology("MOL", {b: {} for b in "ABC"})
    top.add(Term("constraint", "AB", 1, 0.3))
    top.add(Term("constraint", "BC", 1, 0.3))
    assert candidates.obtuse_triangles(top) == []
    top.add(Term("constraint", "AC", 1, 0.59))
    assert [c.name for c in candidates.obtuse_triangles(top)] == ["A-B-C"]
