"""Bead overlap matrix analysis."""

import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import gridspec, ticker
from MDAnalysis.analysis.distances import self_distance_array

from .helper import _BINS_DIST, _check_bins, _density_histograms
from .options import _progress, _resolve
from .plot import (
    _OC_GOOD,
    _OC_WARN,
    _finish_figure,
    _hist_stats,
    _mean_off,
    _oc_status,
    _overlap_coefficient,
    _table,
)


def _make_overlap_cmap():
    rdylgn = plt.get_cmap("RdYlGn")
    cmap = mcolors.LinearSegmentedColormap.from_list(
        "overlap",
        [
            (0.00, rdylgn(0.00)),
            (0.60, rdylgn(0.45)),
            (0.80, rdylgn(0.65)),
            (1.00, rdylgn(1.00)),
        ],
        N=512,
    )
    return cmap.with_extremes(bad="black")


def _measure_intra_bead_distances(
    u,
    resname,
    bead_names=None,
    start=0,
    stop=None,
    stride=1,
    bins_dist=None,
    save_npy=False,
    outname="",
):
    """
    Measure all pairwise intra-residue bead distance distributions.

    For each unique bead pair (i < j), collects distances across all residues
    and frames, then histograms them as normalised probability densities.
    PBC-correct via self_distance_array.

    If bead_names is None, all beads in the first residue of resname are used.
    Returns dict with keys: bins, hist (n_pairs × n_bins), pairs, bead_names.
    """
    bins_dist = _check_bins(_BINS_DIST if bins_dist is None else bins_dist, "bins_dist")

    if save_npy and not outname:
        raise ValueError("outname must be provided when save_npy=True")

    if bead_names is None:
        ag = u.select_atoms(f"resname {resname}")
        if len(ag) == 0:
            raise ValueError(f"No atoms found for resname '{resname}'")
        first_resid = ag.resids[0]
        bead_names = list(
            u.select_atoms(f"resname {resname} and resid {first_resid}").names
        )

    bins_x = (bins_dist[1:] + bins_dist[:-1]) / 2
    pairs = [
        (bead_names[i], bead_names[j])
        for i in range(len(bead_names))
        for j in range(i + 1, len(bead_names))
    ]
    raw_out = [[] for _ in pairs]
    resids = np.unique(u.select_atoms(f"resname {resname}").resids)

    sel = "resname {} and resid {} and name {}"
    bead_selections = {
        (resid, bead): u.select_atoms(sel.format(resname, resid, bead))
        for resid in resids
        for bead in bead_names
    }

    for ts in _progress(
        u.trajectory[start:stop:stride], desc="Measuring intra-bead distances"
    ):
        for resid in resids:
            positions = np.array(
                [bead_selections[(resid, bead)].positions[0] for bead in bead_names]
            )
            dists = self_distance_array(positions, box=ts.dimensions)
            for k, d in enumerate(dists):
                raw_out[k].append(d)

    names = [f"{a}-{b}" for a, b in pairs]
    hists = _density_histograms(raw_out, bins_dist, names, "bins_dist")

    results = {"bins": bins_x, "hist": hists, "pairs": pairs, "bead_names": bead_names}

    if save_npy:
        np.save(f"{outname}_intra_bead_distances_raw.npy", raw_out)
        np.save(f"{outname}_intra_bead_distances_hists.npy", results)

    return results


def _compute_overlap_matrix(results_aa, results_cg):
    """
    Compute a symmetric N×N overlap coefficient matrix from AA and CG
    intra-bead distance distributions.

    The overlap coefficient (OC) is ∫ min(p_AA, p_CG) dx, computed in the
    same way as for the bonded plots.

    Valid only when histograms are density=True. Diagonal set to 1.
    Returns dict with keys: matrix, overlaps, pairs, bead_names.
    """
    if results_aa["pairs"] != results_cg["pairs"]:
        raise ValueError(
            "AA and CG results must have the same pairs — "
            "were they computed with the same resname/bead_names?"
        )

    bead_names = results_aa["bead_names"]
    pairs = results_aa["pairs"]
    n = len(bead_names)
    bead_idx = {b: i for i, b in enumerate(bead_names)}
    overlaps = np.array(
        [
            _overlap_coefficient(results_aa["bins"], h_aa, h_cg)
            for h_aa, h_cg in zip(results_aa["hist"], results_cg["hist"])
        ]
    )

    matrix = np.eye(n)
    for k, (bi, bj) in enumerate(pairs):
        i, j = bead_idx[bi], bead_idx[bj]
        matrix[i, j] = overlaps[k]
        matrix[j, i] = overlaps[k]

    return {
        "matrix": matrix,
        "overlaps": overlaps,
        "pairs": pairs,
        "bead_names": bead_names,
    }


def _plot_overlap_matrix(
    overlap_results,
    vmin=0,
    vmax=1,
    title="Intra-bead Distance Overlap",
    cell_fontsize=11,
):
    """
    Plot the overlap coefficient matrix as an annotated heatmap with a
    per-bead mean column. Diagonal cells are black (self excluded from means).
    Returns fig, (ax_matrix, ax_mean, ax_cbar).
    """
    matrix = overlap_results["matrix"]
    bead_names = overlap_results["bead_names"]
    n = len(bead_names)

    mask_diag = np.eye(n, dtype=bool)
    matrix_no_diag = np.where(mask_diag, np.nan, matrix)
    row_means = np.nanmean(matrix_no_diag, axis=1)
    cmap = _make_overlap_cmap()

    fig = plt.figure(constrained_layout=True, figsize=(n * 1.2 + 3.5, n * 1.2 + 1))
    gs = gridspec.GridSpec(
        1, 4, figure=fig, width_ratios=[n, 1, 0.15, 0.5], wspace=0.02
    )
    ax_matrix = fig.add_subplot(gs[0])
    ax_mean = fig.add_subplot(gs[1])
    ax_cbar = fig.add_subplot(gs[3])

    im = ax_matrix.imshow(
        matrix_no_diag, cmap=cmap, vmin=vmin, vmax=vmax, aspect="equal"
    )

    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            val = matrix[i, j]
            ax_matrix.text(
                j,
                i,
                f"{val:.2f}",
                ha="center",
                va="center",
                fontsize=cell_fontsize,
                color="#2b2b2b" if 0.25 < val < 0.92 else "white",
            )

    ax_matrix.set_xticks(range(n))
    ax_matrix.set_yticks(range(n))
    ax_matrix.set_xticklabels(
        bead_names, rotation=45, ha="right", fontsize=12, fontweight="bold"
    )
    ax_matrix.set_yticklabels(bead_names, fontsize=12, fontweight="bold")
    ax_matrix.set_title(title, fontsize=11, pad=10, fontweight="bold")
    ax_matrix.tick_params(length=0)
    for spine in ax_matrix.spines.values():
        spine.set_visible(False)

    ax_mean.imshow(
        row_means.reshape(n, 1), cmap=cmap, vmin=vmin, vmax=vmax, aspect="equal"
    )

    for i in range(n):
        val = row_means[i]
        ax_mean.text(
            0,
            i,
            f"{val:.2f}",
            ha="center",
            va="center",
            fontsize=cell_fontsize,
            color="#2b2b2b" if 0.25 < val < 0.92 else "white",
        )

    ax_mean.set_xticks([0])
    ax_mean.set_xticklabels(["mean"], fontsize=10, fontweight="bold")
    ax_mean.set_yticks([])
    ax_mean.tick_params(length=0)
    for spine in ax_mean.spines.values():
        spine.set_visible(False)

    cbar = fig.colorbar(im, cax=ax_cbar)
    cbar.set_label("Overlap coefficient", fontsize=10, fontweight="bold")
    cbar.locator = ticker.MultipleLocator(0.2)
    cbar.formatter = ticker.FormatStrFormatter("%.1f")
    cbar.update_ticks()
    cbar.outline.set_visible(False)

    return fig, (ax_matrix, ax_mean, ax_cbar)


def assess_overlap_matrix(
    u_aa,
    u_cg,
    resname,
    bead_names=None,
    start=0,
    stop=None,
    stride=1,
    bins_dist=None,
    vmin=0,
    vmax=1,
    cell_fontsize=11,
    title="Intra-bead Distance Overlap",
    save_npy=None,
    outfile="overlap_matrix",
    transparent=True,
    show=None,
    verbose=None,
    print_matrix=False,
):
    """
    Assess CG parameterisation quality by comparing intra-bead distance
    distributions between AA and CG trajectories.

    For a given residue, measures the pairwise distance distribution for every
    bead pair in both trajectories, computes the overlap coefficient for each
    pair, and visualises the result as an annotated N×N heatmap. A per-bead
    mean overlap column is appended to the right of the matrix, providing an
    at-a-glance summary of which beads are well or poorly reproduced by the
    CG model.

    Parameters
    ----------
    u_aa : MDAnalysis.Universe
        AA reference trajectory.
    u_cg : MDAnalysis.Universe
        CG trajectory to evaluate.
    resname : str
        Residue name to analyse. Bead names are inferred from the topology
        unless explicitly provided via bead_names.
    bead_names : list of str or None, optional
        Bead names to include in the analysis. If None, all beads in the
        residue are used. Provide a subset to focus on specific beads,
        e.g. ['BB', 'SC1', 'SC2'].
    start : int, optional
        First frame to analyse (default: 0).
    stop : int or None, optional
        Last frame to analyse (default: None, i.e. end of trajectory).
    stride : int, optional
        Frame stride (default: 1).
    bins_dist : array-like or None, optional
        Bin edges for distance histograms (default: 0–50 Å in 0.2 Å steps).
        A warning names any bead pair with distances outside them.
    vmin : float, optional
        Lower bound for colormap normalisation (default: 0).
    vmax : float, optional
        Upper bound for colormap normalisation (default: 1).
    cell_fontsize : int, optional
        Font size for overlap values inside each cell (default: 11).
    title : str, optional
        Title for the overlap matrix plot.
    save_npy : str or None, optional
        If given, a filename prefix: raw distances and histograms are saved
        as ``{save_npy}_aa/cg_intra_bead_distances_raw/hists.npy``. Default
        None (not saved).
    outfile : str or Path or None, optional
        Name or path of where to save the figure as an SVG: (`<outfile>.svg`) unless it ends in
        another image extension, e.g. "overlap.png". Overwritten if it
        exists; None saves nothing. Default "overlap_matrix".
    transparent : bool, optional
        Save with a transparent background. Default True.
    show : bool or None, optional
        Whether to display the figure in the notebook. None (default) uses
        the SHAKER-wide setting (see `set_options`), which is True unless
        changed. The figure is saved either way.
    verbose : bool or None, optional
        Whether to print a short summary: mean OC over all pairs,
        pair counts per ✓ (OC ≥ 0.80) / ⚠ (≥ 0.65) / ✗, each bead's mean OC
        (worst first) and up to 5 worst pairs that are not ✓, each with
        its CG − AA mean distance (> 0: the CG beads sit too far apart). Printed
        regardless of `show`. None (default) uses the SHAKER-wide setting
        (see `set_options`), which is True unless changed.
    print_matrix : bool, optional
        With `verbose`, also print the full N×N matrix (with a per-bead mean
        column) above the summary. Its size grows with N², so it is off by
        default. Default False.

    Returns
    -------
    overlap_results : dict
        - matrix: the N×N OC matrix (1 on the diagonal); overlaps: each
          pair's OC, in the order of pairs; pairs: ``(a, b)`` bead pairs;
          bead_names.
        - summary: what the printed summary shows, as data:

          - mean_oc: mean OC over all pairs.
          - counts: number of pairs per mark, ``{"✓": n, "⚠": n, "✗": n}``.
          - beads: one dict per bead, worst first: bead, oc (its mean OC
            with the other beads), status.
          - pairs: one dict per pair, worst first: pair, oc, status,
            ref_mean, ref_sd (AA distance, Å), mean, sd (CG), delta
            (mean - ref_mean: > 0 means the CG beads sit further apart),
            mean_off. Means are taken from the histograms and mean_off
            is judged as in `compare_bonded`.
    fig : matplotlib.figure.Figure
    axes : tuple of (ax_matrix, ax_mean, ax_cbar)

        For the data alone, pass ``outfile=None, show=False`` (nothing is
        saved or displayed) and read ``overlap_results["summary"]``.

    Examples
    --------
    >>> oc, fig, axes = assess_overlap_matrix(u_aa, u_cg, resname='MOL',
    ...                                       outfile='MOL_overlap.png')

    >>> oc, fig, axes = assess_overlap_matrix(u_aa, u_cg, resname='MOL',
    ...                                       bead_names=['BB', 'SC1', 'SC2'])

    Notes
    -----
    The overlap coefficient for each bead pair is defined as the intersection
    of the AA and CG probability density functions:

        OC = ∫ min(p_AA(x), p_CG(x)) dx  ≈  sum(min(P, Q)) * bin_width

    where P and Q are the normalised probability densities (density=True) of
    the AA and CG distance distributions respectively. Values range from 0
    (no overlap) to 1 (identical distributions). The diagonal (self-pairs)
    is excluded from the mean overlap calculation.
    """

    if bins_dist is None:
        bins_dist = _BINS_DIST

    results_aa = _measure_intra_bead_distances(
        u_aa,
        resname,
        bead_names=bead_names,
        start=start,
        stop=stop,
        stride=stride,
        bins_dist=bins_dist,
        save_npy=save_npy is not None,
        outname=f"{save_npy}_aa",
    )
    results_cg = _measure_intra_bead_distances(
        u_cg,
        resname,
        bead_names=bead_names,
        start=start,
        stop=stop,
        stride=stride,
        bins_dist=bins_dist,
        save_npy=save_npy is not None,
        outname=f"{save_npy}_cg",
    )
    oc = _compute_overlap_matrix(results_aa, results_cg)
    oc["summary"] = _overlap_summary(oc, results_aa, results_cg)

    fig, axes = _plot_overlap_matrix(
        oc, vmin=vmin, vmax=vmax, title=title, cell_fontsize=cell_fontsize
    )
    _finish_figure(fig, outfile, transparent, show)
    if _resolve(verbose, "verbose"):
        print(_overlap_report(oc, print_matrix))
    return oc, fig, axes


def _bead_means(overlap_results):
    """Mean OC of each bead with all the others (self-pair excluded)."""
    matrix = np.array(overlap_results["matrix"], dtype=float)
    np.fill_diagonal(matrix, np.nan)
    return np.nanmean(matrix, axis=1)


def _overlap_summary(overlap_results, results_aa, results_cg):
    """`assess_overlap_matrix`'s summary: mean OC, counts, beads and pairs."""
    names = overlap_results["bead_names"]
    pairs, overlaps = overlap_results["pairs"], overlap_results["overlaps"]
    bead_means = _bead_means(overlap_results)
    bins = results_aa["bins"]
    pair_stats = []
    for k in np.argsort(overlaps):  # worst first
        ref_mean, ref_sd = _hist_stats(bins, results_aa["hist"][k])
        mean, sd = _hist_stats(bins, results_cg["hist"][k])
        pair_stats.append(
            {
                "pair": tuple(pairs[k]),
                "oc": float(overlaps[k]),
                "status": _oc_status(overlaps[k]),
                "ref_mean": float(ref_mean),
                "ref_sd": float(ref_sd),
                "mean": float(mean),
                "sd": float(sd),
                "delta": float(mean - ref_mean),
                "mean_off": _mean_off(mean - ref_mean, ref_sd, bins),
            }
        )
    return {
        "mean_oc": float(np.nanmean(overlaps)),
        "counts": {m: sum(_oc_status(v) == m for v in overlaps) for m in "✓⚠✗"},
        "beads": [
            {
                "bead": names[i],
                "oc": float(bead_means[i]),
                "status": _oc_status(bead_means[i]),
            }
            for i in np.argsort(bead_means)
        ],
        "pairs": pair_stats,
    }


def _overlap_report(overlap_results, print_matrix=False, n_worst=5):
    """
    Text summary for `assess_overlap_matrix`; see its `verbose` and
    `print_matrix`. Self-pairs are excluded from every mean.
    """
    names = overlap_results["bead_names"]
    summary = overlap_results["summary"]
    matrix = np.where(np.eye(len(names), dtype=bool), np.nan, overlap_results["matrix"])
    bead_means = _bead_means(overlap_results)

    title = "Overlap matrix: CG vs AA intra-bead distances"
    lines = [f"{title}   {len(names)} beads, {len(summary['pairs'])} pairs"]
    if print_matrix:
        # OC as ".81" to keep columns narrow; "-" on the diagonal.
        def cell(v):
            return "-" if np.isnan(v) else f"{v:.2f}".lstrip("0")

        rows = [("", *names, "mean")]
        rows += [
            (a, *(cell(v) for v in matrix[i]), f"{bead_means[i]:.2f}")
            for i, a in enumerate(names)
        ]
        lines += _table(rows, align="<" + ">" * (len(names) + 1))

    count = summary["counts"]
    lines.append(
        f"mean OC {summary['mean_oc']:.2f}   "
        f"pairs: {count['✓']} ✓  {count['⚠']} ⚠  {count['✗']} ✗"
    )

    # Per-bead means, worst first, laid out column by column in 4 columns.
    width = max(map(len, names))
    beads = [
        f"{b['bead']:<{width}}  {b['oc']:.2f} {b['status']}" for b in summary["beads"]
    ]
    n_rows = -(-len(beads) // 4)
    lines.append("per bead (mean OC, worst first):")
    lines += ["  " + "     ".join(beads[r::n_rows]) for r in range(n_rows)]

    # Up to `n_worst` lowest pairs, leaving out those that are ✓ anyway.
    worst = [s for s in summary["pairs"] if s["status"] != "✓"]
    listed = "   ".join(
        f"{'-'.join(s['pair'])} {s['oc']:.2f} {s['status']} ({s['delta']:+.2f} Å)"
        for s in worst[:n_worst]
    )
    lines += ["worst pairs:", f"  {listed or 'none (all ✓)'}"]
    lines.append(
        f"(OC ✓ ≥ {_OC_GOOD:.2f}, ⚠ ≥ {_OC_WARN:.2f}; self-pairs excluded; "
        "Å = CG − AA mean distance, > 0: too far apart)"
    )
    return "\n".join(lines)
