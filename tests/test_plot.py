"""Tests for figure saving/display control (shaker/plot.py, shaker/options.py)."""

import re

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pytest

from shaker import (
    compare_bonded,
    plot_bonded_distributions,
    plot_sasa_dir,
    sasa_summary,
    set_options,
)
from shaker.options import _OPTIONS
from shaker.plot import _distance_xlim, _finish_figure, describe_distribution


class TestFinishFigure:
    def test_svg_by_default_other_formats_by_extension(self, tmp_path):
        fig = plt.figure()
        _finish_figure(fig, tmp_path / "stem", True, show=False)
        _finish_figure(fig, tmp_path / "sub" / "fit.png", True, False, tag="A-B")

        saved = sorted(str(p.relative_to(tmp_path)) for p in tmp_path.rglob("*.*"))
        assert saved == ["stem.svg", "sub/fit_A-B.png"]

    def test_show_false_closes_and_none_follows_set_options(self):
        fig = plt.figure()
        assert _finish_figure(fig, None, True, show=None) is True
        assert plt.fignum_exists(fig.number)

        set_options(show=False)
        assert _finish_figure(fig, None, True, show=None) is False
        assert not plt.fignum_exists(fig.number)

    def test_closed_even_if_saving_fails(self, tmp_path):
        (tmp_path / "file").write_text("")
        fig = plt.figure()
        with pytest.raises(OSError):
            _finish_figure(fig, tmp_path / "file" / "fig", True, show=False)
        assert not plt.fignum_exists(fig.number)


class TestSetOptions:
    def test_plain_call_lasts_and_shows_nothing_in_a_notebook(self):
        formatters = pytest.importorskip("IPython.core.formatters")

        returned = set_options(verbose=False)
        assert _OPTIONS["verbose"] is False
        # Ending a cell with set_options(...) gives Jupyter no output to show.
        assert formatters.DisplayFormatter().format(returned) == ({}, {})

    def test_with_block_restores_even_after_error(self):
        before = dict(_OPTIONS)
        with set_options(show=False, progress=False):
            assert (_OPTIONS["show"], _OPTIONS["progress"]) == (False, False)
            assert _OPTIONS["verbose"] == before["verbose"]  # None keeps it
        assert before == _OPTIONS

        with pytest.raises(RuntimeError), set_options(verbose=False):
            raise RuntimeError
        assert before == _OPTIONS

    def test_nested_blocks_restore_their_own_start(self):
        with set_options(show=False):
            with set_options(show=True, verbose=False):
                assert _OPTIONS["show"] and not _OPTIONS["verbose"]
            assert _OPTIONS["show"] is False and _OPTIONS["verbose"] is True
        assert _OPTIONS["show"] is True


def test_plot_bonded_distributions_quiet(tmp_path):
    bins = np.linspace(0, 10, 50)
    hist = np.exp(-((bins - 5) ** 2))[None, :]
    bonded = {
        "distances": {"targets": [("A", "B")], "bins": bins, "hist": hist},
        "angles": {"targets": [], "bins": bins, "hist": np.empty((0, 50))},
        "dihedrals": {"targets": [], "bins": bins, "hist": np.empty((0, 50))},
    }

    fig = plot_bonded_distributions(
        bonded, bonded, outfile=tmp_path / "bonds", show=False
    )

    assert (tmp_path / "bonds.svg").exists()  # svg by default
    assert not plt.fignum_exists(fig.number)


def test_plot_sasa_dir_reports_difference_from_aa(tmp_path, capsys):
    for name, value in (("AA", 5.0), ("CG", 5.4)):
        (tmp_path / name).mkdir()
        (tmp_path / name / "SASA.xvg").write_text(f"@ header\n0 {value}\n1 {value}\n")

    plot_sasa_dir(tmp_path, outfile=None, show=False)

    assert (
        "CG            5.40 ± 0.00   +0.40 nm²  (+8.0%)  ⚠" in capsys.readouterr().out
    )


def _sasa_dirs(root, **values):
    for name, value in values.items():
        (root / name).mkdir()
        (root / name / "SASA.xvg").write_text(f"@ header\n0 {value}\n1 {value}\n")


class TestSasaSummary:
    def test_records_and_marks_vs_reference(self, tmp_path):
        _sasa_dirs(tmp_path, AA=5.0, CG_a=5.2, CG_b=4.6, CG_c=5.6)

        summary = sasa_summary(tmp_path, verbose=False)

        assert [s["name"] for s in summary] == ["AA", "CG_a", "CG_b", "CG_c"]
        assert summary[0] == {
            "name": "AA",
            "mean": 5.0,
            "sd": 0.0,
            "delta": None,
            "pct": None,
            "status": None,
        }
        assert [s["status"] for s in summary[1:]] == ["✓", "⚠", "✗"]
        assert summary[1]["delta"] == pytest.approx(0.2)
        assert summary[2]["pct"] == pytest.approx(92.0)
        assert not plt.get_fignums()  # no figure

    def test_without_reference_and_other_reference(self, tmp_path):
        _sasa_dirs(tmp_path, CG_a=5.0, CG_b=5.6)

        assert {s["status"] for s in sasa_summary(tmp_path, verbose=False)} == {None}
        other = sasa_summary(tmp_path, reference="CG_a", verbose=False)
        assert other[1]["status"] == "✗" and other[1]["pct"] == pytest.approx(112.0)

    def test_report_is_plot_sasa_dirs(self, tmp_path, capsys):
        _sasa_dirs(tmp_path, AA=5.0, CG=5.4)

        sasa_summary(tmp_path, verbose=True)
        summary_out = capsys.readouterr().out
        plot_sasa_dir(tmp_path, outfile=None, show=False, verbose=True)
        assert summary_out == capsys.readouterr().out
        assert "+0.40 nm²  (+8.0%)  ⚠" in summary_out

    def test_missing_files_raise(self, tmp_path):
        with pytest.raises(ValueError, match="No 'SASA.xvg' files"):
            sasa_summary(tmp_path, verbose=False)


def test_bonded_report_wraps_dihedrals_and_filters(capsys):
    x = np.arange(-180, 180, 2.0)

    def peak(mu):
        h = np.exp(-0.5 * (((x - mu + 180) % 360 - 180) / 15) ** 2)
        return h / h.sum() / 2

    def bonded(*mus):
        empty = {"targets": [], "bins": x, "hist": np.empty((0, x.size))}
        dihedrals = [["A", "B", "C", str(i)] for i in range(len(mus))]
        hists = np.array([peak(mu) for mu in mus])
        return {
            "distances": empty,
            "angles": empty,
            "dihedrals": {"targets": dihedrals, "bins": x, "hist": hists},
        }

    # Term 0: -179° vs 179° (2° apart across ±180); term 1: 60° shift.
    ref, cg = bonded(-179, 0), bonded(179, 60)
    plot_bonded_distributions(ref, cg, outfile=None, show=False)
    out = capsys.readouterr().out
    assert re.search(r"A-B-C-0 .* -2\.0  OC 0\.\d\d   W 2\.0  ✓", out)
    assert "2 terms: 1 ✓  0 ⚠  1 ✗, 1 mean-off" in out

    plot_bonded_distributions(ref, cg, outfile=None, show=False, only_flagged=True)
    out = capsys.readouterr().out
    assert "A-B-C-0" not in out and "A-B-C-1" in out


def test_bonded_report_lists_reference_peak_positions(capsys):
    x = np.arange(-179, 180, 2.0)

    def bonded(h):
        empty = {"targets": [], "bins": x, "hist": np.empty((0, x.size))}
        dih = {"targets": [["A", "B", "C", "D"]], "bins": x, "hist": h[None] / h.sum()}
        return {"distances": empty, "angles": empty, "dihedrals": dih}

    def peak(mu):
        return np.exp(-0.5 * (((x - mu + 180) % 360 - 180) / 15) ** 2)

    ref, cg = bonded(peak(-121) + peak(121)), bonded(peak(0))
    plot_bonded_distributions(ref, cg, outfile=None, show=False)
    out = capsys.readouterr().out
    # the mean of a two-peaked torsion means nothing: never mean-off (M49)
    assert re.search(r"A-B-C-D .*✗  multimodal \(-121, \+121\)", out)
    assert "mean-off  multimodal" not in out
    assert "multimodal (peak positions) = two or more clear peaks" in out


_DIHEDRAL_BINS = np.arange(-179, 180, 2.0)


def _dihedral_dict(*mus, x=_DIHEDRAL_BINS):
    """Dihedral-only bonded dict: one sd-15° peak per term at each of `mus`."""

    def peak(mu):
        h = np.exp(-0.5 * (((x - mu + 180) % 360 - 180) / 15) ** 2)
        return h / h.sum() / 2

    empty = {"targets": [], "bins": x, "hist": np.empty((0, x.size))}
    targets = [["A", "B", "C", str(i)] for i in range(len(mus))]
    hists = np.array([peak(mu) for mu in mus])
    dih = {"targets": targets, "bins": x, "hist": hists}
    return {"distances": empty, "angles": empty, "dihedrals": dih}


class TestCompareBonded:
    # Statuses vs ref -- CG: ✓ ⚠ ✗ ✓; Prev. CG: ✗ ✓ ⚠ ✓.
    ref = _dihedral_dict(-60, 60, 180, 0)
    cg = _dihedral_dict(-60, 70, -120, 0)
    prev = _dihedral_dict(0, 60, -170, 0)

    def test_records(self):
        rows = compare_bonded(self.ref, self.cg)

        assert [t["status"] for t in rows] == ["✓", "⚠", "✗", "✓"]
        assert rows[1]["type"] == "dihedral" and rows[1]["term"] == "A-B-C-1"
        assert rows[1]["delta"] == pytest.approx(10, abs=0.1)
        assert [t["mean_off"] for t in rows] == [False, False, True, False]
        assert "change" not in rows[0]

    @pytest.mark.parametrize(
        ("shift", "off"),
        [
            (0.01, False),  # below the bins' resolution (0.2 / √12 = 0.06 Å)
            (0.1, True),
        ],
    )
    def test_mean_off_ignores_shifts_below_the_bin_resolution(self, shift, off):
        bins = np.arange(0.1, 10, 0.2)

        def spike(at):  # all in one bin, except what moves the mean by `at`
            h = np.zeros(bins.size)
            h[20], h[21] = 1 - at / 0.2, at / 0.2
            return {"targets": [["A", "B"]], "bins": bins, "hist": h[None] / 0.2}

        (row,) = compare_bonded(
            {"distances": spike(0)},
            {"distances": spike(shift)},
            categories=["distances"],
        )
        assert row["ref_sd"] == pytest.approx(0, abs=1e-6)
        assert row["delta"] == pytest.approx(shift)
        assert row["mean_off"] is off

    def test_flat_dihedral_is_never_mean_off(self):
        def ripple(mu):  # nearly uniform, slightly higher around mu
            h = 1 + 0.2 * np.cos(np.radians(_DIHEDRAL_BINS - mu))
            d = _dihedral_dict(mu)
            d["dihedrals"]["hist"] = h[None] / h.sum() / 2
            return d

        (row,) = compare_bonded(ripple(0), ripple(180))
        assert row["hints"] == ["flat"]
        assert abs(row["delta"]) > row["ref_sd"]
        assert row["mean_off"] is False

    def test_multimodal_dihedral_is_never_mean_off(self):  # M49
        # peaks at ±120°: their circular mean (180°) is 180° from the CG run's
        two = _dihedral_dict(-120)
        two["dihedrals"]["hist"] += _dihedral_dict(120)["dihedrals"]["hist"]
        (row,) = compare_bonded(two, _dihedral_dict(0))
        assert row["hints"] == ["multimodal"] and row["status"] == "✗"
        assert row["mean_off"] is False

    def test_multimodal_angle_can_be_mean_off(self):  # R33: only dihedrals
        bins = np.arange(1, 180, 2.0)

        def angles(*mus):
            h = sum(np.exp(-0.5 * ((bins - mu) / 5) ** 2) for mu in mus)
            return {
                "targets": [["A", "B", "C"]],
                "bins": bins,
                "hist": h[None] / h.sum(),
            }

        (row,) = compare_bonded(
            {"angles": angles(80, 120)}, {"angles": angles(150)}, categories=["angles"]
        )
        assert row["hints"] == ["multimodal"] and row["mean_off"] is True

    def test_prev_says_better_or_worse(self):
        rows = compare_bonded(self.ref, self.cg, self.prev)
        prev_rows = compare_bonded(self.ref, self.prev)

        assert [t["prev_status"] for t in rows] == ["✗", "✓", "⚠", "✓"]
        assert [t["change"] for t in rows] == ["better", "worse", "worse", "same"]
        assert [t["prev_oc"] for t in rows] == [t["oc"] for t in prev_rows]

    def test_report_lists_the_same_changes(self, capsys):
        labels = ["AA", "CG", "Prev. CG"]
        plot_bonded_distributions(
            self.ref, self.cg, self.prev, labels=labels, outfile=None, show=False
        )
        out = capsys.readouterr().out

        assert re.search(r"CG worse:  A-B-C-1 ✓→⚠ \(OC .*\), A-B-C-2 ⚠→✗", out)
        assert re.search(
            r"CG better: A-B-C-0 ✗→✓ \(OC [\d.]+→[\d.]+\)$", out, re.MULTILINE
        )

    def test_mismatched_dicts_raise(self):
        other_bins = _dihedral_dict(0, 0, 0, 0, x=_DIHEDRAL_BINS + 1)
        fewer_terms = _dihedral_dict(0, 0, 0)

        with pytest.raises(ValueError, match="'dihedrals' bins between ref and other"):
            compare_bonded(self.ref, other_bins)
        with pytest.raises(
            ValueError, match="'dihedrals' targets between ref and prev"
        ):
            compare_bonded(self.ref, self.cg, fewer_terms)


def test_distance_xlim_keeps_4A_window_around_peaks():
    x = np.arange(0.05, 15, 0.1)

    def g(mu, sd):
        return np.exp(-0.5 * ((x - mu) / sd) ** 2)

    assert _distance_xlim(x, [g(2.2, 0.1), g(2.3, 0.1)]) == (1.5, 5.5)
    lo, hi = _distance_xlim(x, [g(13.9, 1.0), g(12.7, 1.8)])
    assert hi - lo == pytest.approx(4.0) and lo < 12.7 and hi > 13.9


def test_set_options_verbose_silences_reports_unless_asked(tmp_path, capsys):
    (tmp_path / "AA").mkdir()
    (tmp_path / "AA" / "SASA.xvg").write_text("0 5.0\n1 5.1\n")

    set_options(verbose=False)
    plot_sasa_dir(tmp_path, outfile=None, show=False)
    assert capsys.readouterr().out == ""

    plot_sasa_dir(tmp_path, outfile=None, show=False, verbose=True)
    assert "SASA (nm²)" in capsys.readouterr().out


class TestDescribeDistribution:
    ang, dih = np.arange(1, 180, 2.0), np.arange(-179, 180, 2.0)

    @staticmethod
    def gauss(x, *peaks, periodic=False):
        """Sum of Gaussians; each peak is (mean, sd, weight)."""
        out = np.zeros_like(x)
        for mu, sd, wt in peaks:
            d = (x - mu + 180) % 360 - 180 if periodic else x - mu
            g = np.exp(-0.5 * (d / sd) ** 2)
            out += wt * g / g.sum()
        return out

    def test_single_angle_peak(self):
        d = describe_distribution(self.ang, self.gauss(self.ang, (110, 8, 1)), "angle")
        assert d["flags"] == []
        (p,) = d["peaks"]
        assert p["position"] == pytest.approx(110, abs=1)
        assert (p["weight"], p["sd"]) == pytest.approx((1, 8), abs=0.2)
        assert d["mean"] == pytest.approx(110, abs=0.1)
        assert d["p01"] < 92 and d["p99"] > 128

    def test_minor_angle_peak_counts_from_10_percent(self):
        # A narrow main peak with a separate 15 % population is multimodal ...
        h = self.gauss(self.ang, (85, 6, 0.85), (120, 5, 0.15))
        d = describe_distribution(self.ang, h, "angle")
        assert d["flags"] == ["multimodal"]
        assert [p["position"] for p in d["peaks"]] == pytest.approx([85, 120], abs=1)
        assert [p["weight"] for p in d["peaks"]] == pytest.approx(
            [0.85, 0.15], abs=0.01
        )
        # ... but a 5 % one is dropped and its weight goes to the main peak.
        h = self.gauss(self.ang, (85, 6, 0.95), (120, 5, 0.05))
        d = describe_distribution(self.ang, h, "angle")
        assert d["flags"] == [] and d["peaks"][0]["weight"] == pytest.approx(1)

    def test_near_linear_angle_and_noise(self):
        h = self.gauss(self.ang, (160, 6, 1))
        assert describe_distribution(self.ang, h, "angle")["flags"] == ["near-linear"]
        rng = np.random.default_rng(0)
        h, _ = np.histogram(rng.normal(110, 8, 5000), bins=np.arange(0, 181, 2.0))
        assert describe_distribution(self.ang, h, "angle")["flags"] == []

    def test_dihedral_peak_across_180_counts_once_and_is_planar(self):
        h = self.gauss(self.dih, (178, 8, 1), periodic=True)
        d = describe_distribution(self.dih, h, "dihedral")
        assert d["flags"] == ["planar"] and len(d["peaks"]) == 1
        assert d["p01"] is None

    def test_two_dihedral_peaks(self):
        h = self.gauss(self.dih, (-120, 20, 0.5), (120, 20, 0.5), periodic=True)
        d = describe_distribution(self.dih, h, "dihedral")
        assert d["flags"] == ["multimodal"]
        assert [p["position"] for p in d["peaks"]] == pytest.approx([-120, 120], abs=1)
        for p in d["peaks"]:
            assert (p["weight"], p["sd"]) == pytest.approx((0.5, 20), abs=1)

    @pytest.mark.parametrize(
        "hist",
        [
            np.ones_like(dih),  # uniform: no peak
            gauss(dih, (0, 90, 1), periodic=True),  # one broad peak, sd > 60°
            1 + 0.3 * np.cos(np.radians(2 * dih)),  # two bumps, max/min < 2
        ],
    )
    def test_flat_dihedrals(self, hist):
        assert describe_distribution(self.dih, hist, "dihedral")["flags"] == ["flat"]

    def test_bimodal_distance(self):
        x = np.arange(0.005, 6, 0.01)
        h = self.gauss(x, (2.6, 0.05, 0.7), (3.2, 0.08, 0.3))
        d = describe_distribution(x, h, "distance")
        assert d["flags"] == ["multimodal"]
        assert [p["position"] for p in d["peaks"]] == pytest.approx(
            [2.6, 3.2], abs=0.01
        )

    def test_empty_histogram_and_bad_kind(self):
        d = describe_distribution(self.ang, np.zeros_like(self.ang), "angle")
        assert np.isnan(d["mean"]) and d["peaks"] == [] and d["flags"] == []
        with pytest.raises(ValueError, match="kind"):
            describe_distribution(self.ang, np.ones_like(self.ang), "angles")
