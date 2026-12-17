"""Estimate GROMACS bonded parameters from distributions."""

import warnings

import numpy as np

from .dihedral_fitting import fit_dihedral_workflow
from .measurer import measure_bonded_terms

_KB = 0.008314462618  # kJ mol⁻¹ K⁻¹

_SECTION_HEADERS = {
    "bonds": (
        ";  i    j  funct   length      force.c. ; beads",
        ";  i      j    funct   length      force.c.",
    ),
    "constraints": (
        ";  i    j  funct   length                ; beads",
        ";  i      j    funct   length",
    ),
    "angles": (
        ";  i    j    k  funct   angle       force.c. ; beads",
        ";  i      j      k    funct   angle       force.c.",
    ),
    "proper_dihedrals": (
        ";  i    j    k    l  funct     phase         k     mult ; beads",
        ";  i      j      k      l    funct     phase         k     mult",
    ),
    "improper_dihedrals": (
        ";  i    j    k    l  funct     angle         k           ; beads",
        ";  i      j      k      l    funct     angle         k",
    ),
}


def bonded_estimator(
    universe,
    resname,
    dist_tgts=None,
    ang_tgts=None,
    harm_dihed_tgts=None,
    imp_dihed_tgts=None,
    outfile="dihedral_fit",
    transparent=True,
    show=False,
    T=300,
    constraint_threshold=25000,
    angle_cap=250.0,
    improper_cap=250.0,
    res_bend_angle=140.0,
    res_bend_fraction=0.01,
    start=0,
    stop=None,
    stride=1,
    use_indices=False,
    as_terms=False,
    virtual_sites=None,
):
    """
    Measure bonded distributions from a mapped reference trajectory and estimate
    initial GROMACS bonded parameters.

    This is a convenience wrapper around `measure_bonded_terms` and
    `_estimate_bonded_from_dict`. It measures the requested bonded targets,
    estimates parameters from the resulting distributions, and returns
    GROMACS-formatted topology text.

    Parameters
    ----------
    universe : MDAnalysis.Universe
        Universe containing the mapped reference structure and trajectory.
    resname : str
        Residue name of the mapped molecule to analyze.
    dist_tgts : sequence of sequence of str, optional
        Bond targets to estimate. Each entry is a pair of bead names.
    ang_tgts : sequence of sequence of str, optional
        Angle targets to estimate. Each entry is a triplet of bead names.
    harm_dihed_tgts : sequence of sequence of str, optional
        Proper dihedral targets to fit. Each entry is a quartet of bead names.
        Fitted using the full dihedral workflow (inverted Boltzmann -> smooth -> fit)
        and written as type 9 (multiple terms per quartet).
    imp_dihed_tgts : sequence of sequence of str, optional
        Improper dihedral targets to estimate. Each entry is a quartet of bead names.
        Parameters estimated from the angle distribution via the equipartition
        theorem and written as type 2 (harmonic improper).
    outfile : str or Path or None, optional
        Filename prefix: each proper dihedral's fit (raw potential, smoothed
        potential and fit) is saved as `<outfile>_<B1-B2-B3-B4>.svg`, or in
        another format if `outfile` ends in its extension (e.g. "fit.png").
        Overwritten if it exists; None saves nothing. Default "dihedral_fit".
    transparent : bool, optional
        Save with a transparent background. Default True.
    show : bool or None, optional
        Display each proper dihedral's fit and print its fitted terms.
        Default False: the fits are opt-in diagnostics. None uses the
        SHAKER-wide setting (see `set_options`).
    T : float, optional
        Temperature in Kelvin. Default is 300.
    constraint_threshold : float, optional
        Bond force constant threshold above which a bond is written as a
        constraint instead of a harmonic bond. Default is 25000.
    angle_cap : float, optional
        Maximum allowed force constant for angles in kJ mol⁻¹ rad⁻². If the
        estimated force constant exceeds this value, it is capped and the
        original value is written as a comment. Default is 250.
    improper_cap : float, optional
        Maximum allowed force constant for improper dihedrals in kJ mol⁻¹ rad⁻².
        If the estimated force constant exceeds this value, it is capped and the
        original value is written as a comment. Default is 250.
    res_bend_angle : float, optional
        Angle threshold in degrees. A restricted bending potential (type 10)
        is used if at least `res_bend_fraction` of the angle's distribution
        lies at or above this angle, but only if the angle (i,j,k) is a
        sub-sequence of a proper or improper dihedral target (matching i-j-k
        or j-k-l). Default is 140.
    res_bend_fraction : float, optional
        Fraction of the angle's distribution at or above `res_bend_angle`
        needed for type 10. Default is 0.01 (1 % of the frames), so a few
        stray frames don't switch the type. This test is broader than the
        bonded report's ``near-linear`` hint (mean > 150° or 99th percentile
        > 170°, see `describe_distribution`), so an angle can get type 10
        without that hint.
    start : int, optional
        First frame to analyze. Default is 0.
    stop : int or None, optional
        Last frame to analyze. Default is None.
    stride : int, optional
        Frame stride used during measurement. Default is 1.
    use_indices : bool, optional
        If True, write bead indices instead of bead names in the output.
        Bead names are kept as comments. Default is False.
    as_terms : bool, optional
        If True, return one record per term instead of text. Default False.
    virtual_sites : sequence of str, optional
        Beads built as virtual sites. A bond to one is never a constraint
        (GROMACS can't constrain a virtual site): when its k is above
        `constraint_threshold` it stays a bond, with k capped at the
        threshold and a comment saying so.

    Returns
    -------
    str or list of dict
        GROMACS-formatted topology text containing `[ bonds ]`,
        `[ constraints ]`, `[ angles ]`, and `[ dihedrals ]` sections,
        depending on which targets were provided.

        With `as_terms=True`, a list of dicts in the same order as the text,
        one per term, with keys:

        - ``kind``: "bond", "constraint", "angle", "proper" or "improper";
        - ``beads``: bead names;
        - ``funct``: GROMACS function type (1, 10, 9 or 2);
        - ``ref``: reference value written (nm for bonds/constraints, degrees
          otherwise); ``ref_estimated``: the value before any adjustment
          (angles near 180° in a dihedral are written at 150°);
        - ``k``: force constant written: kJ mol⁻¹ nm⁻² for bonds, kJ mol⁻¹ rad⁻²
          for harmonic angles (type 1) and impropers (type 2), kJ mol⁻¹ for
          restricted-bending angles (type 10, which get the harmonic estimate
          increased by 10 % or 32 %); None for constraints;
        - ``k_estimated``: the Boltzmann-inversion estimate (harmonic units)
          before capping or the type-10 increase;
        - ``capped_from``: ``k_estimated`` if a cap was applied (angles,
          impropers, bonds to a virtual site), else None;
        - ``notes``: the explanatory comments written in the text;
        - ``fourier`` (proper dihedrals only): list of {"phase", "k", "mult"};
          ``ref``, ``k`` and ``k_estimated`` are None.
    """

    dist_tgts = [] if dist_tgts is None else dist_tgts
    ang_tgts = [] if ang_tgts is None else ang_tgts
    harm_dihed_tgts = [] if harm_dihed_tgts is None else harm_dihed_tgts
    imp_dihed_tgts = [] if imp_dihed_tgts is None else imp_dihed_tgts

    bead_index = None
    if use_indices:
        residues = universe.select_atoms(f"resname {resname}").residues
        if len(residues) == 0:
            raise ValueError(f"No residues found with resname '{resname}'")
        bead_index = {atom.name: i + 1 for i, atom in enumerate(residues[0].atoms)}

    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", message=r"Reload offsets from trajectory", category=UserWarning
        )
        bonded_dist = measure_bonded_terms(
            universe,
            resname,
            dist_tgts,
            ang_tgts,
            harm_dihed_tgts + imp_dihed_tgts,
            start=start,
            stop=stop,
            stride=stride,
        )

    return _estimate_bonded_from_dict(
        bonded_dist,
        dist_tgts=dist_tgts,
        ang_tgts=ang_tgts,
        harm_dihed_tgts=harm_dihed_tgts,
        imp_dihed_tgts=imp_dihed_tgts,
        outfile=outfile,
        transparent=transparent,
        show=show,
        T=T,
        constraint_threshold=constraint_threshold,
        angle_cap=angle_cap,
        improper_cap=improper_cap,
        res_bend_angle=res_bend_angle,
        res_bend_fraction=res_bend_fraction,
        bead_index=bead_index,
        use_indices=use_indices,
        as_terms=as_terms,
        virtual_sites=virtual_sites,
    )


def _estimate_bonded_from_dict(
    AA_bonded,
    dist_tgts=None,
    ang_tgts=None,
    harm_dihed_tgts=None,
    imp_dihed_tgts=None,
    outfile="dihedral_fit",
    transparent=True,
    show=False,
    T=300,
    dist_units="A",
    ang_units="deg",
    constraint_threshold=25000,
    angle_cap=250.0,
    improper_cap=250.0,
    res_bend_angle=140.0,
    res_bend_fraction=0.01,
    bead_index=None,
    use_indices=False,
    as_terms=False,
    virtual_sites=None,
):
    """
    Estimate initial bonded parameters from measured distributions and return
    GROMACS topology-formatted text (or the term records, with `as_terms`).

    Parameters
    ----------
    AA_bonded : dict
        Output dictionary from `measure_bonded_terms`.
    dist_tgts : sequence of sequence of str, optional
        Bond targets to estimate. Each entry is a pair of bead names.
    ang_tgts : sequence of sequence of str, optional
        Angle targets to estimate. Each entry is a triplet of bead names.
    harm_dihed_tgts : sequence of sequence of str, optional
        Proper dihedral targets to fit. Each entry is a quartet of bead names.
        Fitted using the full dihedral workflow (inverted Boltzmann -> smooth -> fit)
        and written as type 9 (multiple terms per quartet).
    imp_dihed_tgts : sequence of sequence of str, optional
        Improper dihedral targets to estimate. Each entry is a quartet of bead names.
        Parameters estimated from the angle distribution via the equipartition
        theorem and written as type 2 (harmonic improper).
    outfile : str or Path or None, optional
        Filename prefix: each proper dihedral's fit (raw potential, smoothed
        potential and fit) is saved as `<outfile>_<B1-B2-B3-B4>.svg`, or in
        another format if `outfile` ends in its extension (e.g. "fit.png").
        Overwritten if it exists; None saves nothing. Default "dihedral_fit".
    transparent : bool, optional
        Save with a transparent background. Default True.
    show : bool or None, optional
        Display each proper dihedral's fit and print its fitted terms.
        Default False: the fits are opt-in diagnostics. None uses the
        SHAKER-wide setting (see `set_options`).
    T : float, optional
        Temperature in Kelvin. Default is 300.
    dist_units : {"nm", "A"}, optional
        Units of the distance bins. Default is "A".
    ang_units : {"deg", "rad"}, optional
        Units of the angle bins. Default is "deg".
    constraint_threshold : float, optional
        Bond force constant threshold above which a bond is written as a
        constraint instead of a harmonic bond.
    angle_cap : float, optional
        Maximum allowed force constant for angles in kJ mol⁻¹ rad⁻². If the
        estimated force constant exceeds this value, it is capped and the
        original value is written as a comment. Default is 250.
    improper_cap : float, optional
        Maximum allowed force constant for improper dihedrals in kJ mol⁻¹ rad⁻².
        If the estimated force constant exceeds this value, it is capped and the
        original value is written as a comment. Default is 250.
    res_bend_angle : float, optional
        Angle threshold in degrees. A restricted bending potential (type 10)
        is used if at least `res_bend_fraction` of the distribution lies at or
        above it, but only if the angle (i,j,k) is a sub-sequence of a proper
        or improper dihedral target (matching i-j-k or j-k-l). Default is 140.
    res_bend_fraction : float, optional
        See `res_bend_angle`. Default is 0.01.
    bead_index : dict, optional
        Mapping from bead name to bead index. Required only if `use_indices=True`.
    use_indices : bool, optional
        If True, write bead indices instead of bead names in the output.
        Bead names are kept as comments.
    as_terms : bool, optional
        If True, return the term records instead of text (see
        `bonded_estimator`). Default False.
    virtual_sites : sequence of str, optional
        Beads built as virtual sites (see `bonded_estimator`).

    Returns
    -------
    str or list of dict
        GROMACS-formatted topology text containing `[ bonds ]`,
        `[ constraints ]`, `[ angles ]`, and `[ dihedrals ]` sections,
        depending on which targets were provided; with `as_terms`, the
        term records.
    """

    dist_tgts = [list(t) for t in (dist_tgts or [])]
    ang_tgts = [list(t) for t in (ang_tgts or [])]
    harm_dihed_tgts = [list(t) for t in (harm_dihed_tgts or [])]
    imp_dihed_tgts = [list(t) for t in (imp_dihed_tgts or [])]

    if use_indices and bead_index is None and not as_terms:
        raise ValueError("bead_index must be provided when use_indices=True")

    def _get_hist(term_type, tgt):
        targets = [list(t) for t in AA_bonded[term_type]["targets"]]
        if tgt not in targets:
            raise ValueError(
                f"Target {tgt} not found in AA_bonded['{term_type}']['targets']"
            )
        idx = targets.index(tgt)
        return AA_bonded[term_type]["bins"], AA_bonded[term_type]["hist"][idx]

    all_dihed_tgts = harm_dihed_tgts + imp_dihed_tgts

    def _angle_in_dihedral(angle_tgt):
        """Return True if angle (i,j,k) appears as a central triplet in any
        dihedral, in either orientation. Checks both i-j-k and k-j-i against
        the first three and last three beads of each dihedral (and its reverse)."""
        a, b, c = angle_tgt
        angle = [a, b, c]
        for d in all_dihed_tgts:
            for seq in (d, d[::-1]):
                if angle == seq[:3] or angle == seq[1:]:
                    return True
        return False

    vsites = set(virtual_sites or ())
    terms = []
    for tgt in dist_tgts:
        bins, hist = _get_hist("distances", tgt)
        r0, k = _estimate_bond_params_from_hist(bins, hist, T=T, units=dist_units)
        if k > constraint_threshold and vsites & set(tgt):
            terms.append(
                _term(
                    "bond",
                    tgt,
                    1,
                    r0,
                    constraint_threshold,
                    k,
                    capped_from=k,
                    notes=[f"kept as a bond (virtual site), capped from k={k:.1f}"],
                )
            )
        elif k > constraint_threshold:
            terms.append(
                _term(
                    "constraint",
                    tgt,
                    1,
                    r0,
                    None,
                    k,
                    notes=[f"turned into constraint because k={k:.1f}"],
                )
            )
        else:
            terms.append(_term("bond", tgt, 1, r0, k, k))

    for tgt in ang_tgts:
        bins, hist = _get_hist("angles", tgt)
        theta0, ktheta = _estimate_angle_params_from_hist(
            bins, hist, T=T, units=ang_units
        )
        angle_bins_deg = np.rad2deg(bins) if ang_units == "rad" else bins
        w = np.nan_to_num(np.asarray(hist, float))
        high_fraction = w[angle_bins_deg >= res_bend_angle].sum() / w.sum()
        use_res_bend = high_fraction >= res_bend_fraction and _angle_in_dihedral(tgt)

        # defaults for non-res-bend angles
        factor = 1.0
        notes = []
        ref = theta0
        if use_res_bend:
            factor = 1.1
            extra = ""
            if theta0 > 150.0:
                factor = 1.1 * 1.2
                extra = "+20%"
                ref = 150.0
            notes.append(
                f"angle type set to 10 since {high_fraction:.1%} of the histogram is at θ≥{res_bend_angle:.1f} and part of a dihedral, k increased by 10%{extra}"
            )
            if ref != theta0:
                notes.append(
                    f"WARNING: ref angle capped from {theta0:.2f} to 150.00 — angle too close to 180, consider picking a different dihedral"
                )
        capped = ktheta * factor > angle_cap
        if capped:
            notes.insert(0, f"capped from k={ktheta:.1f}")
        terms.append(
            _term(
                "angle",
                tgt,
                10 if use_res_bend else 1,
                ref,
                min(ktheta * factor, angle_cap),
                ktheta,
                capped_from=ktheta if capped else None,
                ref_estimated=theta0,
                notes=notes,
            )
        )

    for tgt in harm_dihed_tgts:
        bins, hist = _get_hist("dihedrals", tgt)
        model = fit_dihedral_workflow(
            bins,
            hist,
            tgt=tgt,
            outfile=outfile,
            transparent=transparent,
            show=show,
        )
        fourier = []
        for term in model["report"]:
            tokens = term.split()
            if len(tokens) < 3:
                raise ValueError(
                    f"Unexpected format in dihedral report for {tgt}: {term!r}"
                )
            try:
                phase, k, mult = float(tokens[0]), float(tokens[1]), int(tokens[2])
            except ValueError as e:
                raise ValueError(
                    f"Could not parse dihedral report term for {tgt}: {term!r}"
                ) from e
            fourier.append({"phase": phase, "k": k, "mult": mult})
        rec = _term("proper", tgt, 9, None, None, None)
        rec["fourier"] = fourier
        terms.append(rec)

    for tgt in imp_dihed_tgts:
        bins, hist = _get_hist("dihedrals", tgt)
        theta0, ktheta = _estimate_improper_params_from_hist(
            bins, hist, T=T, units="deg"
        )
        capped = ktheta > improper_cap
        terms.append(
            _term(
                "improper",
                tgt,
                2,
                theta0,
                min(ktheta, improper_cap),
                ktheta,
                capped_from=ktheta if capped else None,
                notes=[f"capped from k={ktheta:.4f}"] if capped else [],
            )
        )

    if as_terms:
        return terms
    return _format_terms(terms, bead_index, use_indices)


def _term(
    kind,
    beads,
    funct,
    ref,
    k,
    k_estimated,
    capped_from=None,
    ref_estimated=None,
    notes=(),
):
    """One estimated term record (see `bonded_estimator(as_terms=True)`).
    `ref_estimated` defaults to `ref` (only angles moved to 150° differ)."""

    def num(x):
        return None if x is None else float(x)

    if ref_estimated is None:
        ref_estimated = ref
    return {
        "kind": kind,
        "beads": list(beads),
        "funct": funct,
        "ref": num(ref),
        "ref_estimated": num(ref_estimated),
        "k": num(k),
        "k_estimated": num(k_estimated),
        "capped_from": num(capped_from),
        "notes": list(notes),
    }


def _format_terms(terms, bead_index=None, use_indices=False):
    """GROMACS topology text from term records; the text `bonded_estimator` returns."""

    def _lookup(name):
        if name not in bead_index:
            raise ValueError(f"Bead name '{name}' not found in bead_index")
        return bead_index[name]

    def _atoms(beads):
        if use_indices:
            return " ".join(f"{_lookup(b):4d}" for b in beads), "-".join(beads)
        return " ".join(f"{b:>6}" for b in beads), None

    def _build_comment(line, *parts):
        comments = [p for p in parts if p]
        if comments:
            line += " ; " + ", ".join(comments)
        return line

    def _header(key):
        return _SECTION_HEADERS[key][0 if use_indices else 1]

    sections = {k: [] for k in ("bond", "constraint", "angle", "proper", "improper")}
    for t in terms:
        ids, comment = _atoms(t["beads"])
        kind = t["kind"]
        if kind == "bond":
            line = _build_comment(
                f"{ids}   1   {t['ref']:8.3f}   {t['k']:10.1f}", comment, *t["notes"]
            )
        elif kind == "constraint":
            line = _build_comment(f"{ids}   1   {t['ref']:8.3f}", comment, *t["notes"])
        elif kind == "angle":
            funct = "10" if t["funct"] == 10 else " 1"
            line = _build_comment(
                f"{ids}   {funct}   {t['ref']:8.2f}   {t['k']:10.1f}",
                *t["notes"],
                comment,
            )
        elif kind == "proper":
            sections[kind].append(f"; {comment or '-'.join(t['beads'])}")
            for i, f in enumerate(t["fourier"]):
                line = f"{ids}   9   {f['phase']:8.2f}   {f['k']:10.4f}   {f['mult']}"
                if i == 0:
                    line = _build_comment(line, comment, *t["notes"])
                sections[kind].append(line)
            sections[kind].append("")
            continue
        elif kind == "improper":
            line = _build_comment(
                f"{ids}   2   {t['ref']:8.2f}   {t['k']:10.4f}", *t["notes"], comment
            )
        else:
            raise ValueError(f"Unknown term kind {kind!r}")
        sections[kind].append(line)

    lines = []
    if sections["bond"]:
        lines += ["[ bonds ]", _header("bonds")] + sections["bond"] + [""]
    if sections["constraint"]:
        lines += (
            ["[ constraints ]", _header("constraints")] + sections["constraint"] + [""]
        )
    if sections["angle"]:
        lines += ["[ angles ]", _header("angles")] + sections["angle"] + [""]
    if sections["proper"] or sections["improper"]:
        lines.append("[ dihedrals ]")
        if sections["proper"]:
            lines += [_header("proper_dihedrals")] + sections["proper"]
        if sections["improper"]:
            lines += (
                ["; improper dihedrals", _header("improper_dihedrals")]
                + sections["improper"]
                + [""]
            )
    return "\n".join(lines)


def _estimate_bond_params_from_hist(bins_x, hist, T=300, units="A"):
    """
    Estimate harmonic bond parameters from a histogrammed bond-length distribution.

    U(r) = ½ k (r − r₀)²  →  σ² = k_B T / k

    Parameters
    ----------
    bins_x : array-like
        Histogram bin centers representing bond distances.
    hist : array-like
        Probability density values corresponding to `bins_x`.
    T : float, optional
        Temperature in Kelvin. Default is 300 K.
    units : {"nm", "A"}, optional
        Units of the bond distances. "A" (Ångström) are converted to nm internally.

    Returns
    -------
    r0 : float
        Estimated equilibrium bond length in nanometers.
    k : float
        Estimated harmonic force constant in kJ mol⁻¹ nm⁻².
    """
    bins_x = np.asarray(bins_x)
    hist = np.asarray(hist)

    mask = np.isfinite(hist) & (hist > 0)
    x = bins_x[mask]
    p = hist[mask]

    r0 = np.sum(x * p) / np.sum(p)
    var = np.sum(p * (x - r0) ** 2) / np.sum(p)
    k = _KB * T / var

    if units == "A":
        r0 = r0 / 10.0  # Å -> nm
        k = k * 100.0  # kJ/mol/Å² -> kJ/mol/nm²
    elif units != "nm":
        raise ValueError("units must be 'nm' or 'A'")

    return r0, k


def _estimate_angle_params_from_hist(bins_x, hist, T=300, units="deg"):
    """
    Estimate harmonic angle parameters from a histogrammed angle distribution.

    U(θ) = ½ kθ (θ − θ₀)²  →  σ² = k_B T / kθ

    Parameters
    ----------
    bins_x : array-like
        Histogram bin centers representing angles.
    hist : array-like
        Probability density values corresponding to `bins_x`.
    T : float, optional
        Temperature in Kelvin. Default is 300 K.
    units : {"deg", "rad"}, optional
        Units of the angles in `bins_x`. "deg" is converted to radians internally.

    Returns
    -------
    theta0 : float
        Estimated equilibrium angle in degrees.
    ktheta : float
        Estimated harmonic force constant in kJ mol⁻¹ rad⁻².
    """
    bins_x = np.asarray(bins_x)
    hist = np.asarray(hist)

    mask = np.isfinite(hist) & (hist > 0)
    x = bins_x[mask]
    p = hist[mask]

    if units == "deg":
        x = np.deg2rad(x)
    elif units != "rad":
        raise ValueError("units must be 'deg' or 'rad'")

    theta0 = np.sum(x * p) / np.sum(p)
    var = np.sum(p * (x - theta0) ** 2) / np.sum(p)
    ktheta = _KB * T / var

    return np.rad2deg(theta0), ktheta


def _estimate_improper_params_from_hist(bins_x, hist, T=300, units="deg"):
    """
    Estimate harmonic improper dihedral parameters from a histogrammed
    distribution, with correct handling of periodicity near ±180°.

    U(ξ) = ½ kξ (ξ − ξ₀)²  →  σ² = k_B T / kξ

    Distributions near ±180° wrap around the periodic boundary, inflating the
    variance and underestimating kξ. This is corrected by shifting the
    distribution so the peak sits at 0° before computing statistics, then
    shifting the equilibrium angle back.

    Parameters
    ----------
    bins_x : array-like
        Histogram bin centers representing improper dihedral angles.
    hist : array-like
        Probability density values corresponding to `bins_x`.
    T : float, optional
        Temperature in Kelvin. Default is 300 K.
    units : {"deg", "rad"}, optional
        Units of the angles in `bins_x`. "deg" is converted to radians internally.

    Returns
    -------
    xi0 : float
        Estimated equilibrium improper angle in degrees, in [-180°, 180°].
    kxi : float
        Estimated harmonic force constant in kJ mol⁻¹ rad⁻².
    """
    bins_x = np.asarray(bins_x, dtype=float)
    hist = np.asarray(hist, dtype=float)

    mask = np.isfinite(hist) & (hist > 0)
    x = bins_x[mask]
    p = hist[mask]

    if units == "deg":
        x = np.deg2rad(x)
    elif units != "rad":
        raise ValueError("units must be 'deg' or 'rad'")

    # shift so the peak sits at 0 to avoid wrap-around variance inflation
    peak = x[np.argmax(p)]
    x_shifted = ((x - peak + np.pi) % (2 * np.pi)) - np.pi

    theta0_shifted = np.sum(x_shifted * p) / np.sum(p)
    var = np.sum(p * (x_shifted - theta0_shifted) ** 2) / np.sum(p)

    xi0 = ((theta0_shifted + peak + np.pi) % (2 * np.pi)) - np.pi
    kxi = _KB * T / var

    return np.rad2deg(xi0), kxi
