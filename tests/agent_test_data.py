"""Molecules for the tests of shaker/agent: three frozen real ones and made-up chains.

`data/distributions` holds the survey and the AA and iteration-1 CG histograms
of three molecules (200 ns runs), the ones behind the Phase 0 fixtures.
"""

import json
from pathlib import Path

import numpy as np

from shaker import compare_bonded
from shaker.agent import Candidates, Term, Topology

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


CHAIN = survey_of("AB", "BC", "CD", "DE", "EF")
