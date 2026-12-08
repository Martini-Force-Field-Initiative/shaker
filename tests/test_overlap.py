"""Tests for shaker/overlap.py — overlap matrix summary and report."""

from itertools import combinations

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pytest
from conftest import make_universe

from shaker import assess_overlap_matrix, compare_bonded, measure_bonded_terms
from shaker.overlap import _overlap_report, _overlap_summary

_BINS = np.arange(0.1, 10, 0.2)  # bin centres, Å


def _peak(mu):
    h = np.exp(-0.5 * ((_BINS - mu) / 0.3) ** 2)
    return h / h.sum() / 0.2


def _results():
    names = ["A", "B", "C"]
    pairs = list(combinations(names, 2))  # A-B, A-C, B-C
    overlaps = np.array([0.9, 0.5, 0.7])
    matrix = np.eye(3)
    for (a, b), v in zip(pairs, overlaps):
        i, j = names.index(a), names.index(b)
        matrix[i, j] = matrix[j, i] = v
    oc = {"matrix": matrix, "overlaps": overlaps, "pairs": pairs, "bead_names": names}
    # AA at 3, 4, 5 Å; CG A-C further apart, B-C closer.
    aa = {"bins": _BINS, "hist": np.array([_peak(3.0), _peak(4.0), _peak(5.0)])}
    cg = {"bins": _BINS, "hist": np.array([_peak(3.0), _peak(5.0), _peak(4.8)])}
    oc["summary"] = _overlap_summary(oc, aa, cg)
    return oc


def test_summary_as_data():
    s = _results()["summary"]

    assert s["mean_oc"] == pytest.approx(0.7)
    assert s["counts"] == {"✓": 1, "⚠": 1, "✗": 1}
    assert [(b["bead"], b["status"]) for b in s["beads"]] == [
        ("C", "✗"),  # (0.5 + 0.7) / 2
        ("A", "⚠"),  # (0.9 + 0.5) / 2
        ("B", "✓"),  # (0.9 + 0.7) / 2
    ]
    ac, bc, ab = s["pairs"]  # worst first
    assert (ac["pair"], ac["status"], ab["pair"]) == (("A", "C"), "✗", ("A", "B"))
    assert ac["ref_mean"] == pytest.approx(4.0, abs=0.01)
    assert ac["mean"] == pytest.approx(5.0, abs=0.01)
    assert ac["delta"] == pytest.approx(1.0, abs=0.01) and ac["mean_off"]
    assert bc["delta"] == pytest.approx(-0.2, abs=0.01) and not bc["mean_off"]


def test_report_by_default_matrix_on_request():
    summary = _overlap_report(_results())
    assert "3 beads, 3 pairs" in summary
    assert "pairs: 1 ✓  1 ⚠  1 ✗" in summary
    assert summary.splitlines()[-2].split() == [
        "A-C",
        "0.50",
        "✗",
        "(+1.00",
        "Å)",
        "B-C",
        "0.70",
        "⚠",
        "(-0.20",
        "Å)",
    ]
    assert summary.splitlines()[1].startswith("mean OC")  # no matrix by default

    full = _overlap_report(_results(), print_matrix=True)
    assert full.splitlines()[2].split() == ["A", "-", ".90", ".50", "0.70"]


def test_assess_data_only_matches_compare_bonded(tmp_path):
    names = ["A", "B", "C"]
    u_aa = make_universe([[0, 0, 0], [3, 0, 0], [0, 4, 0]], names)
    u_cg = make_universe([[0, 0, 0], [3, 0, 0], [0, 6, 0]], names)

    oc, fig, _ = assess_overlap_matrix(
        u_aa, u_cg, "MOL", outfile=None, show=False, verbose=False
    )

    assert not plt.fignum_exists(fig.number)  # closed, not shown
    assert not list(tmp_path.iterdir())  # nothing saved (cwd is tmp_path)
    by_pair = {s["pair"]: s for s in oc["summary"]["pairs"]}
    assert by_pair[("A", "B")]["status"] == "✓"
    assert by_pair[("A", "C")]["delta"] > 0  # CG pair too far apart

    measured = [
        measure_bonded_terms(u, "MOL", [["A", "C"]], [], []) for u in (u_aa, u_cg)
    ]
    (term,) = compare_bonded(*measured)
    ac = by_pair[("A", "C")]
    assert (ac["ref_mean"], ac["mean"], ac["oc"]) == pytest.approx(
        (term["ref_mean"], term["mean"], term["oc"])
    )
