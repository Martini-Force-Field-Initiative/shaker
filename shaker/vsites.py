"""Rigid units, virtual-site frames, virtual site generation and molecule alignment."""

import copy
import itertools

import MDAnalysis as md
import numpy as np
from MDAnalysis.analysis import align
from MDAnalysis.lib.distances import minimize_vectors
from scipy.optimize import lsq_linear

from .helper import _bead_mass_from_type
from .options import _progress, _resolve


def _atom_label(atom_group, i, output):
    """
    Return a GROMACS-compatible label for atom at local index ``i``.

    Parameters
    ----------
    atom_group : MDAnalysis.AtomGroup
        The atom group containing the atom.
    i : int
        Local index within ``atom_group``.
    output : {"index", "name"}
        Label type: 1-based integer index or atom name.

    Returns
    -------
    str
        Atom label string.
    """
    if output == "index":
        return str(atom_group.indices[i] + 1)
    if output == "name":
        return str(atom_group.names[i])
    raise ValueError("output must be 'index' or 'name'")


def _resolve_frame_atoms(cgats, frame_names, output):
    """
    Resolve frame atom names to local indices within ``cgats`` and return the
    associated bookkeeping needed by virtual-site builders.

    Parameters
    ----------
    cgats : MDAnalysis.AtomGroup
        Atom group containing the CG selection.
    frame_names : sequence of str
        Names of the frame atoms, in order.
    output : {"index", "name"}
        Label type passed through to ``_atom_label``.

    Returns
    -------
    tuple
        A 4-tuple containing:

        frame : numpy.ndarray of int
            Local indices (within ``cgats``) of the frame atoms, in the
            order given by ``frame_names``.

        frame_set : set of int
            Same indices as a set, for O(1) membership checks.

        frame_pos : numpy.ndarray, shape (N, 3)
            Positions of the frame atoms, in Å (as stored by MDAnalysis;
            callers should convert to nm if needed).

        frame_labels : list of str
            GROMACS-compatible labels for the frame atoms.

    Raises
    ------
    ValueError
        If any frame atom name is not found or not unique in ``cgats``.
    """
    index_map = {idx: i for i, idx in enumerate(cgats.indices)}

    frame_local_indices = []
    for name in frame_names:
        matches = cgats.select_atoms(f"name {name}")
        if len(matches) == 0:
            raise ValueError(f"No atom named {name!r} found in selection")
        if len(matches) > 1:
            raise ValueError(
                f"Atom name {name!r} is not unique in selection "
                f"({len(matches)} matches found)"
            )
        frame_local_indices.append(index_map[matches.indices[0]])

    frame = np.array(frame_local_indices, dtype=int)
    frame_set = set(frame.tolist())
    frame_pos = cgats.positions[frame].copy()
    frame_labels = [_atom_label(cgats, i, output) for i in frame]

    return frame, frame_set, frame_pos, frame_labels


def _solve_vsiten_weights(
    A,
    frame_pos,
    target,
    original,
    weight_cutoff,
    reconstruction_cutoff,
    atom_name_for_error,
):
    """
    Solve for non-negative, normalized center-of-weights coefficients for a
    single virtual site and validate the reconstruction quality.

    Parameters
    ----------
    A : numpy.ndarray, shape (4, N)
        Linear system matrix: frame positions stacked with a row of ones to
        enforce ``sum(w) = 1``.
    frame_pos : numpy.ndarray, shape (N, 3)
        Frame atom positions, in nm.
    target : numpy.ndarray, shape (3,)
        Position to solve for (may be a plane-projected version of
        ``original`` for the N=4 coplanar case).
    original : numpy.ndarray, shape (3,)
        The true, unprojected position of the virtual site, in nm. Used to
        validate the final reconstruction regardless of what ``target`` was.
    weight_cutoff : float
        Weights below this threshold are set to zero before renormalizing.
    reconstruction_cutoff : float
        Maximum allowed distance, in nm, between ``original`` and the
        position reconstructed from the solved weights.
    atom_name_for_error : str
        Atom name to include in the error message if validation fails.

    Returns
    -------
    numpy.ndarray, shape (N,)
        Normalized, non-negative weights for the frame atoms.

    Raises
    ------
    ValueError
        If the reconstruction error exceeds ``reconstruction_cutoff``.
    """
    b = np.append(target, 1.0)
    result = lsq_linear(A, b, bounds=(0, 1))
    w_full = result.x

    # Always validate against the ORIGINAL position, never the (possibly
    # projected) target, so projection error itself is also caught here.
    error = np.linalg.norm(frame_pos.T @ w_full - original)
    if error > reconstruction_cutoff:
        raise ValueError(
            f"Atom {atom_name_for_error!r} could not be accurately reconstructed "
            f"from the frame atoms (error={error:.2e} nm). "
            "Check your frame selection or structure."
        )

    w_full[w_full < weight_cutoff] = 0.0
    w_full /= w_full.sum()  # renormalize after zeroing
    return w_full


def _vsites3_factors(pos, frame):
    """
    Coordinates of every position in the basis of a 3-bead frame, as used by
    `generate_virtual_sites3`: ``r = a*v1 + b*v2 + c*(v1 x v2)`` with
    ``v1 = r(frame[1]) - r(frame[0])`` and ``v2 = r(frame[2]) - r(frame[0])``.

    Returns ``(factors, rel)``: the (a, b, c) of each position, shape (N, 3),
    and the positions relative to ``frame[0]``. Raises ValueError if the
    frame is (nearly) collinear.
    """
    rel = pos - pos[frame[0]]
    v1, v2 = rel[frame[1]], rel[frame[2]]
    basis = np.vstack((v1, v2, np.cross(v1, v2)))
    if abs(np.linalg.det(basis)) < 1e-12:
        raise ValueError(
            "Chosen frame atoms are collinear or nearly collinear; "
            "cannot define a virtual-site basis."
        )
    return rel @ np.linalg.inv(basis), rel


def _vsitesn_solver(frame_pos, planar_tolerance):
    """
    Weight solver for sites built from `frame_pos` (nm), as in
    `generate_virtual_sitesN`: returns ``solve(site, name, weight_cutoff,
    reconstruction_cutoff) -> weights``.

    Projection only matters for 4 frame atoms: with 2 or 3 the system is
    overdetermined, and any out-of-span component is caught by the
    reconstruction check. With 4 (nearly) coplanar atoms, each site is
    projected onto their best-fit plane before solving.
    """
    centroid = normal = None
    if len(frame_pos) == 4:
        centroid = frame_pos.mean(axis=0)
        _, sv, Vt = np.linalg.svd(frame_pos - centroid)
        if sv[-1] < planar_tolerance * sv[0]:
            normal = Vt[-1]
    # System with sum=1 constraint appended: shape (4, N)
    A = np.vstack([frame_pos.T, np.ones(len(frame_pos))])

    def solve(site, name, weight_cutoff, reconstruction_cutoff):
        target = (
            site if normal is None else site - np.dot(site - centroid, normal) * normal
        )
        return _solve_vsiten_weights(
            A,
            frame_pos,
            target=target,
            original=site,
            weight_cutoff=weight_cutoff,
            reconstruction_cutoff=reconstruction_cutoff,
            atom_name_for_error=name,
        )

    return solve


def align_mol_to_single_traj(
    topology,
    trajectory,
    selection="resname MOL",
    align_selection="name A B C",
    reference_residue=0,
    output_xtc="aligned_molecules.xtc",
    output_gro="reference_molecule.gro",
    return_average=True,
    average_gro="average_molecule.gro",
):
    """
    Align N molecules over X frames into a single-molecule trajectory with N*X frames.

    Parameters
    ----------
    topology : str
        Topology/structure file readable by MDAnalysis (e.g. .gro, .pdb).
    trajectory : str
        Trajectory file (e.g. .xtc, .trr).
    selection : str, optional
        Atom selection that identifies the molecules of interest.
        The selected atoms are split by residues.
    align_selection : str, optional
        Atom selection applied within each residue to define the alignment frame.
        Must select the same number of atoms in every residue.
    reference_residue : int, optional
        Index of the selected residue to use as structural reference.
    output_xtc : str, optional
        Output trajectory containing one aligned molecule per frame.
    output_gro : str, optional
        Output structure of the reference molecule.
    return_average : bool, optional
        If True, compute the average coordinates over the aligned trajectory
        and write them to ``average_gro``.
    average_gro : str, optional
        Output structure containing the average coordinates of the aligned
        trajectory. Only written if ``return_average=True``.
    """

    u = md.Universe(topology, trajectory)
    residues = u.select_atoms(selection).residues

    if len(residues) == 0:
        raise ValueError(f"No residues matched selection: {selection!r}")

    if not (0 <= reference_residue < len(residues)):
        raise ValueError(
            f"reference_residue={reference_residue} is out of range for "
            f"{len(residues)} selected residues."
        )

    # Check that all residues contain the same number of atoms
    n_atoms_ref = len(residues[reference_residue].atoms)
    for i, res in enumerate(residues):
        if len(res.atoms) != n_atoms_ref:
            raise ValueError(
                f"Residue {i} ({res.resname} {res.resid}) has {len(res.atoms)} atoms, "
                f"but reference residue has {n_atoms_ref}. "
                "All molecules must have the same number of atoms."
            )

    # Build reference molecule from the chosen residue
    ref_atoms = residues[reference_residue].atoms
    ref = md.Merge(ref_atoms)
    ref_sel = ref.select_atoms(align_selection)

    if len(ref_sel) == 0:
        raise ValueError(
            f"align_selection {align_selection!r} selected 0 atoms in the reference residue."
        )

    # Check that alignment selection is valid and consistent across all residues
    for i, res in enumerate(residues):
        mob_sel = res.atoms.select_atoms(align_selection)
        if len(mob_sel) != len(ref_sel):
            raise ValueError(
                f"Residue {i} ({res.resname} {res.resid}) selected {len(mob_sel)} atoms "
                f"with align_selection, but reference selected {len(ref_sel)}. "
                "Alignment selection must match across all molecules."
            )

    # Save the reference molecule structure
    ref.atoms.write(output_gro)

    # Reusable mobile universe with same topology as one molecule
    mobile = md.Merge(ref_atoms)
    with md.Writer(output_xtc, n_atoms=len(ref.atoms)) as writer:
        for ts in _progress(u.trajectory, desc="Aligning molecules"):
            for res in residues:
                mobile.atoms.positions = res.atoms.positions.copy()
                align.alignto(mobile, ref, select=align_selection)
                writer.write(mobile.atoms)

    # Load aligned trajectory and compute average structure
    if return_average:
        aligned = md.Universe(output_gro, output_xtc)
        allpos = np.empty(
            (len(aligned.trajectory), len(aligned.atoms), 3), dtype=np.float32
        )

        for i, ts in _progress(
            enumerate(aligned.trajectory),
            total=len(aligned.trajectory),
            desc="Averaging aligned trajectory",
        ):
            allpos[i] = aligned.atoms.positions

        avg_pos = allpos.mean(axis=0)
        aligned.atoms.positions = avg_pos
        aligned.atoms.write(average_gro)


def generate_virtual_sites3(
    universe,
    frame_names,
    selection="all",
    output="index",
    c_cutoff=0.1,
    include_constraints=True,
    include_exclusions=True,
    mass_split=None,
    mapping=None,
    resname=None,
):
    """
    Build GROMACS [constraints], [virtual_sites3], and [exclusions] entries
    from an existing CG structure.

    Parameters
    ----------
    universe : MDAnalysis.Universe
        Universe containing the CG model.
    frame_names : sequence of str
        Names of the three atoms defining the virtual-site frame, in order.
    selection : str, optional
        Atom selection defining which atoms participate in the virtual-site
        construction. Default is "all".
    output : {"index", "name"}, optional
        Whether to label atoms using 1-based atom indices ("index") or
        atom names ("name") in the generated topology entries.
    c_cutoff : float, optional
        Threshold for switching between GROMACS virtual_sites3 function
        types 1 and 4. If ``abs(c) < c_cutoff``, the site is written as
        function type 1 using only ``a`` and ``b``. Otherwise function
        type 4 is used with ``a``, ``b``, and ``c``.
    include_constraints : bool, optional
        Whether to include a [constraints] section for the three frame atoms.
    include_exclusions : bool, optional
        Whether to include an [exclusions] section excluding all atoms in
        the selected group from one another.
    mass_split : {None, "equal"}, optional
        Optional mass redistribution scheme. If ``None`` (default), no
        mass handling is performed. If ``"equal"``, the masses of the other
        beads in `selection` (the sites) are added in equal shares to the
        three frame beads, which keep their own, and the sites get mass
        0.0, as for naphthalene in Alessandri et al. 2022. A dummy site
        (type U) has no mass to add. Beads outside `selection` are left as
        they are, so pass the rigid unit's beads as `selection` (the
        default "all" would give every non-frame bead of the molecule mass
        0). `mapping` itself is not modified: the masses are in the
        returned copy.
    mapping : dict, optional
        Mapping dictionary describing bead types for the residue. Required
        if ``mass_split`` is not ``None``. The bead types are used to infer
        default Martini bead masses.
    resname : str, optional
        Residue name key used to access the bead definitions in ``mapping``.
        Required if ``mass_split`` is not ``None``.

    Returns
    -------
    tuple
        A 2-tuple containing:

        topology_lines : list of str
            Lines for the generated [constraints], [virtual_sites3], and
            [exclusions] topology sections.

        mapping : dict or None
            A copy of `mapping` with the bead masses if ``mass_split`` was
            applied, otherwise ``None``.

    Notes
    -----
    Coordinates are internally converted from Å to nm to match GROMACS
    topology units.

    Each site position is expressed in the local frame defined by the
    three constructing atoms as

    .. math::

        r = a * v1 + b * v2 + c * (v1 \\times v2)

    where

        v1 = r(frame[1]) − r(frame[0])
        v2 = r(frame[2]) − r(frame[0]).
    """

    cgats = universe.select_atoms(selection)

    if len(cgats) == 0:
        raise ValueError(f"No atoms matched selection {selection!r}")

    if len(frame_names) != 3:
        raise ValueError("frame_names must contain exactly 3 atom names")

    frame, frame_set, _, frame_labels = _resolve_frame_atoms(cgats, frame_names, output)

    # Work entirely in nm, first frame atom at the origin
    factors, pos = _vsites3_factors(cgats.positions.copy() * 0.1, frame)

    lines = []
    frame_txt = "  ".join(frame_labels)

    if include_constraints:
        lines.append("[ constraints ]")
        for i, j in itertools.combinations(frame, 2):
            dist_nm = np.linalg.norm(pos[i] - pos[j])
            lines.append(
                f"{_atom_label(cgats, i, output):>6} "
                f"{_atom_label(cgats, j, output):>6}   1  {dist_nm:.5f}"
            )
        lines.append("")

    lines.append("[ virtual_sites3 ]")
    for i in range(len(cgats)):
        if i in frame_set:
            continue

        a, b, c = factors[i]
        if abs(c) < c_cutoff:
            lines.append(
                f"{_atom_label(cgats, i, output):>6}   {frame_txt}   1  {a:.5f}  {b:.5f}"
            )
        else:
            lines.append(
                f"{_atom_label(cgats, i, output):>6}   {frame_txt}   4  {a:.5f}  {b:.5f}  {c:.5f}"
            )
    lines.append("")

    if include_exclusions:
        lines.append("[ exclusions ]")
        all_labels = [_atom_label(cgats, i, output) for i in range(len(cgats))]
        for i in range(len(all_labels) - 1):
            lines.append(f"{all_labels[i]:>6}   " + "  ".join(all_labels[i + 1 :]))
        lines.append("")

    if mass_split is not None:
        if mapping is None:
            raise ValueError("mapping must be provided when mass_split is used")
        if resname is None:
            raise ValueError("resname must be provided when mass_split is used")

        updated_mapping = _add_masses_to_mapping(
            mapping=mapping,
            resname=resname,
            selected_names=list(cgats.names),
            frame_names=frame_names,
            mass_split=mass_split,
        )
        return lines, updated_mapping
    else:
        return lines, None


def generate_virtual_sitesN(
    universe,
    frame_names,
    selection="all",
    output="index",
    include_constraints=False,
    include_exclusions=True,
    weight_cutoff=1e-6,
    reconstruction_cutoff=1e-3,
    planar_tolerance=1e-2,
    mass_split=None,
    mapping=None,
    resname=None,
):
    """
    Build GROMACS [virtual_sitesn] and [exclusions] entries from an existing
    CG structure using a linear combination of N frame atoms with relative
    weights (center of weights, function type 3).

    For each non-frame atom in the selection, non-negative normalized weights
    are found by solving the bounded least-squares problem:

    .. math::

        \\min_w \\|\\mathbf{r}_s - \\sum_{i=1}^N w_i \\, \\mathbf{r}_i\\|^2
        \\quad \\text{subject to} \\quad
        \\sum_{i=1}^N w_i = 1, \\quad w_i \\geq 0

    Parameters
    ----------
    universe : MDAnalysis.Universe
        Universe containing the CG model. Should contain a single averaged
        structure (this construction is only meaningful for rigid molecules).
    frame_names : sequence of str
        Names of the N atoms defining the constructing frame, in order.
        Must contain between 2 and 4 atoms.
    selection : str, optional
        Atom selection defining which atoms participate. Frame atoms and
        virtual sites must all be within this selection. Default is "all".
    output : {"index", "name"}, optional
        Whether to label atoms using 1-based atom indices ("index") or
        atom names ("name") in the generated topology entries.
    include_constraints : bool, optional
        Whether to write a [constraints] section for the frame, at the
        distances in `universe`. With 4 frame atoms ``a, b, c, d`` (a hinge:
        two triangles sharing the edge ``b-c``, as `vsite_frames` gives
        them) these are the five pairs a-b, a-c, b-c, b-d and c-d; with 2
        or 3, every frame pair. Default False.
    include_exclusions : bool, optional
        Whether to include an [exclusions] section excluding all atoms in
        the selected group from one another.
    weight_cutoff : float, optional
        Weights below this threshold are set to zero. Default is 1e-6.
    reconstruction_cutoff : float, optional
        Maximum allowed reconstruction error, in nm, between the original
        virtual site position and the position reconstructed from the
        solved weights. Default is 1e-3 nm.
    planar_tolerance : float, optional
        Relative threshold for deciding whether 4 frame atoms are coplanar.
        The frame is considered planar if the smallest singular value of the
        centered frame positions is smaller than ``planar_tolerance`` times
        the largest singular value. Default is 1e-2. Only used when
        ``len(frame_names) == 4``.
    mass_split : {None, "equal"}, optional
        Optional mass redistribution scheme. If ``None`` (default), no
        mass handling is performed. If ``"equal"``, the masses of the other
        beads in `selection` (the sites) are added in equal shares to the N
        frame beads, which keep their own, and the sites get mass 0.0, as
        for naphthalene in Alessandri et al. 2022. A dummy site (type U)
        has no mass to add. Beads outside `selection` are left as they
        are, so pass the rigid unit's beads as `selection` (the default
        "all" would give every non-frame bead of the molecule mass 0).
        `mapping` itself is not modified: the masses are in the returned
        copy.
    mapping : dict, optional
        Mapping dictionary describing bead types for the residue. Required
        if ``mass_split`` is not ``None``.
    resname : str, optional
        Residue name key used to access the bead definitions in ``mapping``.
        Required if ``mass_split`` is not ``None``.

    Returns
    -------
    tuple
        A 2-tuple containing:

        topology_lines : list of str
            Lines for the generated [constraints] (if requested),
            [virtual_sitesn] and [exclusions] topology sections.

        mapping : dict or None
            A copy of `mapping` with the bead masses if ``mass_split`` was
            applied, otherwise ``None``.

    Raises
    ------
    ValueError
        If any frame atom is not found or not unique in the selection,
        if fewer than 2 or more than 4 frame atoms are provided, or if
        the reconstruction error exceeds ``reconstruction_cutoff``.

    Notes
    -----
    Coordinates are internally converted from Å to nm to match GROMACS
    topology units.

    With 2 or 3 frame atoms, the system has more equations (3 spatial + 1
    sum-to-1) than unknowns, so it is solved in a least-squares sense. Any
    component of the virtual site that lies outside the line/plane spanned by
    the frame atoms is absorbed as residual error and naturally caught by
    ``reconstruction_cutoff``.

    With 4 frame atoms, the system is exactly square (4 equations, 4
    unknowns). If the 4 frame atoms are coplanar, this exact system becomes
    nearly singular, so even sub-angstrom out-of-plane noise from trajectory
    averaging can be amplified into large, unphysical (including negative)
    weights for a site that is geometrically well-placed. To avoid this, when
    4 frame atoms are detected to be (nearly) coplanar, each virtual site is
    projected onto the frame's best-fit plane before solving, removing the
    noise the unstable direction would otherwise amplify. If the 4 frame
    atoms are genuinely non-coplanar (e.g. tetrahedral), the system is
    well-conditioned and solved directly. In all cases, the final
    reconstruction error is checked against the original (unprojected)
    position, so genuinely bad frame choices are still caught.

    The topology block format is:

    .. code-block:: text

        [ virtual_sitesn ]
        ; site   funct   constructing_atom_1  weight_1  constructing_atom_2  weight_2 ...
        s        3       i  w_i  j  w_j  k  w_k  ...
    """

    if len(frame_names) < 2:
        raise ValueError("frame_names must contain at least 2 atom names.")

    if len(frame_names) > 4:
        raise ValueError(
            f"frame_names contains {len(frame_names)} atoms, but the system is "
            "underdetermined with more than 4 frame atoms in 3 spatial dimensions "
            "(at most N-1=3 independent weights can be solved)."
        )

    cgats = universe.select_atoms(selection)
    if len(cgats) == 0:
        raise ValueError(f"No atoms matched selection {selection!r}")

    frame, frame_set, _, frame_labels = _resolve_frame_atoms(cgats, frame_names, output)

    # Work in nm
    pos = cgats.positions.copy() * 0.1
    solve = _vsitesn_solver(pos[frame], planar_tolerance)

    lines = []
    if include_constraints:
        pairs = list(itertools.combinations(frame, 2))
        if len(frame) == 4:  # a hinge: a and d are not constrained
            pairs.remove((frame[0], frame[3]))
        lines.append("[ constraints ]")
        for i, j in pairs:
            dist_nm = np.linalg.norm(pos[i] - pos[j])
            lines.append(
                f"{_atom_label(cgats, i, output):>6} "
                f"{_atom_label(cgats, j, output):>6}   1  {dist_nm:.5f}"
            )
        lines.append("")

    lines.append("[ virtual_sitesn ]")
    lines.append(
        "; site   funct   constructing_atom_1  weight_1  constructing_atom_2  weight_2 ..."
    )

    for i in range(len(cgats)):
        if i in frame_set:
            continue

        w_full = solve(pos[i], cgats.names[i], weight_cutoff, reconstruction_cutoff)

        pairs_str = "  ".join(f"{lbl}  {w:.5f}" for lbl, w in zip(frame_labels, w_full))
        lines.append(f"{_atom_label(cgats, i, output):>6}   3   {pairs_str}")

    lines.append("")

    if include_exclusions:
        lines.append("[ exclusions ]")
        all_labels = [_atom_label(cgats, i, output) for i in range(len(cgats))]
        for i in range(len(all_labels) - 1):
            lines.append(f"{all_labels[i]:>6}   {'  '.join(all_labels[i + 1 :])}")
        lines.append("")

    if mass_split is not None:
        if mapping is None:
            raise ValueError("mapping must be provided when mass_split is used")
        if resname is None:
            raise ValueError("resname must be provided when mass_split is used")

        updated_mapping = _add_masses_to_mapping(
            mapping=mapping,
            resname=resname,
            selected_names=list(cgats.names),
            frame_names=frame_names,
            mass_split=mass_split,
        )
        return lines, updated_mapping
    else:
        return lines, None


def _add_masses_to_mapping(mapping, resname, selected_names, frame_names, mass_split):
    """
    A copy of `mapping` with masses on the selected beads of
    ``mapping[resname]``, according to the chosen scheme. Beads outside
    `selected_names` keep what they had; `mapping` itself is not modified.

    Parameters
    ----------
    mapping : dict
        Mapping dictionary.
    resname : str
        Residue name key in ``mapping``.
    selected_names : sequence of str
        Bead names included in the virtual-site scheme.
    frame_names : sequence of str
        Names of the N constructing beads.
    mass_split : {"equal"}
        Mass redistribution scheme.

    Returns
    -------
    dict
        The updated copy of `mapping`.
    """

    mapping = copy.deepcopy(mapping)
    bead_map = mapping[resname]
    selected_names = set(selected_names)
    frame_names = set(frame_names)

    missing = selected_names - set(bead_map)
    if missing:
        raise ValueError(
            f"Selected beads not found in mapping[{resname!r}]: {sorted(missing)}"
        )

    missing_frame = frame_names - selected_names
    if missing_frame:
        raise ValueError(
            f"Frame beads must be part of the selection: {sorted(missing_frame)}"
        )

    base_masses = {
        bead: _bead_mass_from_type(bead_map[bead]["type"]) for bead in selected_names
    }

    if mass_split == "equal":
        # Each frame bead keeps its own mass plus an equal share of the
        # sites' masses (Alessandri et al. 2022, naphthalene).
        share = sum(m for b, m in base_masses.items() if b not in frame_names)
        share /= len(frame_names)

        for bead in selected_names:
            bead_map[bead]["mass"] = (
                base_masses[bead] + share if bead in frame_names else 0.0
            )
    else:
        raise ValueError("Unsupported mass_split type")

    return mapping


# ---------------------------------------------------------------------------
# Rigid units and the frames that can build them
# ---------------------------------------------------------------------------


def _bead_coordinates(universe, resname, names, start=0, stop=None, stride=1):
    """
    Positions (Å) of the beads `names` in every residue named `resname`, one
    sample per residue and frame: array of shape (samples, len(names), 3).

    Each residue is made whole by putting every bead at its minimum-image
    position from the first bead, when the trajectory has a box.
    """
    residues = universe.select_atoms(f"resname {resname}").residues
    if len(residues) == 0:
        raise ValueError(f"No residues named {resname!r}")
    index = []
    for res in residues:
        where = {}
        for atom in res.atoms:
            where.setdefault(atom.name, []).append(atom.index)
        row = []
        for name in names:
            found = where.get(name, [])
            if len(found) != 1:
                raise ValueError(
                    f"Bead {name!r} appears {len(found)} times in residue "
                    f"{res.resname} {res.resid} (expected once)"
                )
            row.append(found[0])
        index.append(row)
    index = np.asarray(index)

    samples = []
    for ts in universe.trajectory[start:stop:stride]:
        pos = universe.atoms.positions[index].astype(float)
        rel = pos - pos[:, :1]
        box = ts.dimensions
        if box is not None and np.all(box[:3] > 0):
            rel = minimize_vectors(rel.reshape(-1, 3), box).reshape(rel.shape)
        samples.append(pos[:, :1] + rel)
    if not samples:
        raise ValueError("No frames selected (check start, stop, stride)")
    return np.concatenate(samples)


def _rigidity(max_sd, sd_rigid, sd_max):
    if max_sd <= sd_rigid:
        return "rigid"
    return "borderline" if max_sd <= sd_max else "flexible"


def rigid_units(
    universe,
    resname,
    survey,
    beads=None,
    sd_rigid=0.10,
    sd_max=0.15,
    start=0,
    stop=None,
    stride=1,
    verbose=None,
):
    """
    Find the fused rigid units of a molecule, as data: groups of 3-bead
    rings that share a bead, and how rigid they are in the reference.
    With `beads`, measure that group instead.

    This is the detection step of martini_rules.md ("Rigid and fused
    systems"): two or more 3-bead rings from `bead_neighbours` sharing an
    edge or a vertex form one unit, which counts as rigid only if every pair
    distance within it is sharp in the mapped trajectory. A 3-bead ring
    whose sides are all "via_unmapped" through the same atoms (beads around
    one unmapped group) is not a triangle and is left out. Single rings are
    not units.

    Parameters
    ----------
    universe : MDAnalysis.Universe
        The mapped reference trajectory (e.g. ``cg_mapped.gro`` and
        ``cg_mapped.xtc``). Every residue named `resname` is used, each
        made whole (PBC) before measuring.
    resname : str
        Residue name of the mapped molecule.
    survey : dict
        What `bead_neighbours` returned for this molecule.
    beads : sequence of str, optional
        Measure these beads as one unit instead of finding the units, e.g.
        a unit plus the attached beads that would join it. The result has
        the same form (one unit); its rings are the 3-bead rings within it.
    sd_rigid, sd_max : float, optional
        Pair-distance standard deviations in Å: a unit is "rigid" if every
        pair is at most `sd_rigid` (default 0.10), "borderline" if the
        largest is at most `sd_max` (default 0.15), else "flexible". The
        same marks apply to each attached bead's distances to the unit.
    start, stop, stride : int or None, optional
        Frames to use. Default: all.
    verbose : bool or None, optional
        Whether to print the units found. None (default) uses the
        SHAKER-wide setting (see `set_options`).

    Returns
    -------
    list of dict
        One per unit, by mapping order of its first bead:

        - beads: unit beads, in mapping order;
        - rings: the 3-bead rings it is made of;
        - status: "rigid", "borderline" or "flexible" (see `sd_rigid`);
        - max_sd: the largest pair-distance sd within the unit (Å);
        - pair_sd: ``{"A-B": sd}`` for every pair of unit beads (Å);
        - attached: beads outside the unit bonded to it, one dict each:
          bead, to (the unit beads it is bonded to), max_sd (the largest
          sd of its distances to the unit beads, Å) and status;
        - inside_terms: the survey's angles, dihedrals and skip_angles with
          every bead in the unit. A unit built from a frame and virtual
          sites fixes these, so they get no terms.

        Pair sds come from the raw distances, not histograms, which would
        widen sds this small.
    """
    order = list(survey["neighbours"])
    rank = {b: i for i, b in enumerate(order)}
    links = {tuple(link["beads"]): link for link in survey["links"]}

    def side(a, b):
        return links[tuple(sorted((a, b), key=rank.get))]

    def is_triangle(ring):
        sides = [side(a, b) for a, b in itertools.combinations(ring, 2)]
        around_one_group = all(s["kinds"] == ["via_unmapped"] for s in sides) and (
            len({tuple(s["linker_atoms"]) for s in sides}) == 1
        )
        return not around_one_group

    triangles = [list(r) for r in survey["rings"] if len(r) == 3 and is_triangle(r)]
    groups = []  # each: [set of beads, list of rings]
    if beads is None:
        for ring in triangles:
            members, rings = set(ring), [ring]
            for g in [g for g in groups if g[0] & members]:
                members |= g[0]
                rings = g[1] + rings
                groups.remove(g)
            groups.append([members, rings])
        groups = [g for g in groups if len(g[1]) >= 2]
        groups.sort(key=lambda g: min(rank[b] for b in g[0]))
    else:
        unknown = sorted(set(beads) - set(order))
        if unknown:
            raise ValueError(f"Beads not in the survey: {unknown}")
        chosen = set(beads)
        if len(chosen) < 3:
            raise ValueError("A rigid unit needs at least 3 beads")
        groups = [[chosen, [r for r in triangles if set(r) <= chosen]]]

    units = []
    if groups:
        names = sorted(
            set().union(
                *(
                    g[0] | {n for b in g[0] for n in survey["neighbours"][b]}
                    for g in groups
                )
            ),
            key=rank.get,
        )
        col = {b: i for i, b in enumerate(names)}
        xyz = _bead_coordinates(universe, resname, names, start, stop, stride)

        def sd(a, b):
            return float(np.linalg.norm(xyz[:, col[a]] - xyz[:, col[b]], axis=1).std())

        for members, rings in groups:
            members = sorted(members, key=rank.get)
            pair_sd = {
                f"{a}-{b}": sd(a, b) for a, b in itertools.combinations(members, 2)
            }
            max_sd = max(pair_sd.values())
            attached = []
            for n in order:
                if n in members:
                    continue
                to = [b for b in members if n in survey["neighbours"][b]]
                if to:
                    worst = max(sd(n, b) for b in members)
                    attached.append(
                        {
                            "bead": n,
                            "to": to,
                            "max_sd": worst,
                            "status": _rigidity(worst, sd_rigid, sd_max),
                        }
                    )
            inside = set(members)
            units.append(
                {
                    "beads": members,
                    "rings": sorted(rings, key=lambda r: [rank[b] for b in r]),
                    "status": _rigidity(max_sd, sd_rigid, sd_max),
                    "max_sd": max_sd,
                    "pair_sd": pair_sd,
                    "attached": attached,
                    "inside_terms": {
                        key: [t for t in survey[key] if set(t) <= inside]
                        for key in ("angles", "dihedrals", "skip_angles")
                    },
                }
            )
        n_samples = len(xyz)
    else:
        n_samples = 0

    if _resolve(verbose, "verbose"):
        print(
            _rigid_units_report(
                units, resname, n_samples, sd_rigid, sd_max, given=beads is not None
            )
        )
    return units


def _rigid_units_report(units, resname, n_samples, sd_rigid, sd_max, given=False):
    """Text block printed by `rigid_units`."""
    if not units:
        return f"Rigid units ({resname}): none (no two 3-bead rings share a bead)"
    source = "beads as given" if given else "fused 3-bead rings"
    header = (
        f"Rigid units ({resname}; {source}; pair-distance sd over {n_samples} "
        f"samples; rigid ≤ {sd_rigid:.2f} Å, flexible > {sd_max:.2f} Å):"
    )
    lines = [header]
    for unit in units:
        worst = max(unit["pair_sd"], key=unit["pair_sd"].get)
        lines.append(
            f"  {' '.join(unit['beads'])}   {unit['status']} "
            f"(largest pair sd {unit['max_sd']:.3f} Å: {worst})"
        )
        rings = ", ".join("-".join(r) for r in unit["rings"]) or "none"
        lines.append(f"    rings: {rings}")
        above = [
            f"{pair} {sd:.3f}"
            for pair, sd in sorted(unit["pair_sd"].items(), key=lambda kv: -kv[1])
            if sd > sd_rigid
        ]
        if above:
            lines.append(f"    pairs above {sd_rigid:.2f} Å: " + ", ".join(above))
        for a in unit["attached"]:
            lines.append(
                f"    attached: {a['bead']} → {' '.join(a['to'])} "
                f"(largest sd to the unit {a['max_sd']:.2f} Å, {a['status']})"
            )
        inside = unit["inside_terms"]
        lines.append(
            f"    inside the unit (fixed by the construction, no terms): "
            f"{len(inside['angles'])} chain angles, {len(inside['dihedrals'])} "
            f"chain dihedrals, {len(inside['skip_angles'])} skip-bead angles"
        )
    return "\n".join(lines)


def _angle_deg(u, v):
    cos = np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v))
    return float(np.degrees(np.arccos(np.clip(cos, -1.0, 1.0))))


def _triangle_shape(p):
    """(min side / max side, largest angle in degrees) of a triangle (3, 3)."""
    sides = [np.linalg.norm(p[i] - p[j]) for i, j in ((0, 1), (1, 2), (0, 2))]
    angles = [
        _angle_deg(p[(i + 1) % 3] - p[i], p[(i + 2) % 3] - p[i]) for i in range(3)
    ]
    return float(min(sides) / max(sides)), max(angles)


def _dihedrals_deg(xyz):
    """Dihedral a-b-c-d in degrees for each sample of xyz (samples, 4, 3)."""
    b0 = xyz[:, 0] - xyz[:, 1]
    b1 = xyz[:, 2] - xyz[:, 1]
    b2 = xyz[:, 3] - xyz[:, 2]
    b1 = b1 / np.linalg.norm(b1, axis=1, keepdims=True)
    v = b0 - np.sum(b0 * b1, axis=1, keepdims=True) * b1
    w = b2 - np.sum(b2 * b1, axis=1, keepdims=True) * b1
    x = np.sum(v * w, axis=1)
    y = np.sum(np.cross(b1, v) * w, axis=1)
    return np.degrees(np.arctan2(y, x))


def _circular_mean_sd(deg):
    z = np.exp(1j * np.radians(deg)).mean()
    r = min(abs(z), 1.0)
    sd = np.degrees(np.sqrt(-2.0 * np.log(r))) if r > 0 else float("inf")
    return float(np.degrees(np.angle(z))), float(sd)


def vsite_frames(
    universe,
    resname,
    beads,
    average,
    survey=None,
    kinds=("hinge", "triangle"),
    c_cutoff=0.1,
    reconstruction_cutoff=1e-3,
    planar_tolerance=1e-2,
    weight_cutoff=1e-6,
    start=0,
    stop=None,
    stride=1,
    top=5,
    verbose=None,
):
    """
    Score every frame that could build a rigid unit with virtual sites, as
    data, by the criteria in martini_rules.md ("Rigid and fused systems").

    Two kinds of frame, each with every other unit bead as a virtual site:

    - "hinge": 4 beads ``a, b, c, d`` forming two triangles that share the
      edge ``b-c``: frame pairs a-b, a-c, b-c, b-d, c-d (constraints),
      improper a-b-c-d (the fold), sites as `virtual_sitesn`
      (`generate_virtual_sitesN`);
    - "triangle": 3 beads, constrained, sites as `virtual_sites3`
      (`generate_virtual_sites3`).

    Alessandri et al. 2022 build fused rings as a hinge whose shared edge
    is a diagonal of the four beads (the two triangles side by side) and
    advise against a fully rigid 3-bead body, so those hinges come first.

    Each site's parameters come from `average` with the same maths as the
    generators, then the site is rebuilt from the frame in every sample of
    `universe`, and compared with where it actually is: the reconstruction
    error. Nothing is written.

    Parameters
    ----------
    universe : MDAnalysis.Universe
        The mapped reference trajectory (e.g. ``cg_mapped.gro/.xtc``).
    resname : str
        Residue name of the mapped molecule.
    beads : sequence of str
        The unit's beads (e.g. ``rigid_units(...)[0]["beads"]``).
    average : MDAnalysis.Universe
        The average structure the generators will use (e.g.
        ``md.Universe("average_molecule.gro")`` from
        `align_mol_to_single_traj`).
    survey : dict, optional
        `bead_neighbours`' result. If given, each frame lists which unit
        beads with a bonded bead outside the unit (attachment beads) are
        frame beads and which are sites.
    kinds : sequence of {"hinge", "triangle"}, optional
        Frame kinds to score. Default both.
    c_cutoff : float, optional
        As in `generate_virtual_sites3`: a site with ``|c| < c_cutoff`` is
        written as type 1 (in the frame's plane), which the error includes.
    reconstruction_cutoff, planar_tolerance, weight_cutoff : float, optional
        As in `generate_virtual_sitesN`. A hinge is buildable only if
        `generate_virtual_sitesN` accepts every site (error at the average
        structure ≤ `reconstruction_cutoff` nm), i.e. every site lies
        within the frame.
    start, stop, stride : int or None, optional
        Frames of `universe` to use. Default: all.
    top : int, optional
        Frames printed per kind. Default 5.
    verbose : bool or None, optional
        Whether to print the best frames of each kind. None (default) uses
        the SHAKER-wide setting (see `set_options`).

    Returns
    -------
    list of dict
        One per frame: buildable ones first; then hinges before triangles,
        and hinges sharing a diagonal before the others; then by worst_p95
        (to 0.001 Å), max_side_sd and mean_side_sd:

        - kind: "hinge" or "triangle";
        - frame: beads to pass as `frame_names` to the generator (hinge:
          ``[a, b, c, d]``, shared edge b-c);
        - sites: the other unit beads, built as virtual sites;
        - constraints: frame pairs to hold (the generators write them:
          `generate_virtual_sitesN(..., include_constraints=True)` for a
          hinge, `generate_virtual_sites3` for a triangle);
        - diagonal (hinge): whether the shared edge b-c is a diagonal of the
          four beads, i.e. a and d lie on opposite sides of it (|fold| >
          90°), so the two triangles sit side by side, as in the paper's
          naphthalene. With a side as the shared edge the triangles
          overlap. None for a triangle;
        - improper: ``[a, b, c, d]`` for a hinge (its fold), else None;
        - buildable, problem: whether the generator accepts the frame, and
          why not;
        - error: ``{site: {"average", "mean", "p95", "max"}}``, the
          reconstruction error in Å at the average structure and over the
          samples (95th percentile, maximum);
        - worst_p95, worst_max: the worst site's p95 and maximum (0 with no
          sites);
        - side_sd: ``{"A-B": sd}`` of the frame pairs in the samples (Å);
          max_side_sd, mean_side_sd: the largest and the mean;
        - equilateral: shortest / longest side of the triangle (hinge: of
          its less regular triangle), 1 for equilateral; max_angle: its
          largest angle (degrees), at the average structure;
        - inside (triangle): how many sites project inside the triangle,
          so they are interpolated rather than extrapolated; None for a
          hinge (every site of a buildable hinge is within the frame);
        - funct (triangle): ``{site: 1 or 4}`` as the generator will write;
        - fold (hinge): ``{"mean", "sd"}`` of the improper a-b-c-d in the
          samples (degrees);
        - attachments_on_frame, attachments_as_sites: attachment beads that
          are frame beads / sites (empty without `survey`).
    """
    beads = list(beads)
    if len(set(beads)) != len(beads):
        raise ValueError("beads has repeated names")
    if len(beads) < 3:
        raise ValueError("A rigid unit needs at least 3 beads")
    unknown = set(kinds) - {"hinge", "triangle"}
    if unknown:
        raise ValueError(f"Unknown frame kinds {sorted(unknown)}")

    avg = _bead_coordinates(average, resname, beads)[0] * 0.1  # nm
    xyz = _bead_coordinates(universe, resname, beads, start, stop, stride) * 0.1
    attach = set()
    if survey is not None:
        inside = set(beads)
        attach = {
            b for b in beads if any(n not in inside for n in survey["neighbours"][b])
        }

    def pair_sd(i, j):
        return float(np.linalg.norm(xyz[:, i] - xyz[:, j], axis=1).std() * 10)

    def errors(sites, rebuilt_avg, rebuilt):
        out = {}
        for k, s in enumerate(sites):
            e = np.linalg.norm(rebuilt[:, k] - xyz[:, s], axis=1) * 10
            out[beads[s]] = {
                "average": float(np.linalg.norm(rebuilt_avg[k] - avg[s]) * 10),
                "mean": float(e.mean()),
                "p95": float(np.percentile(e, 95)),
                "max": float(e.max()),
            }
        return out

    def record(kind, frame, sites, pairs, err, **extra):
        p95 = [e["p95"] for e in err.values()]
        mx = [e["max"] for e in err.values()]
        side_sd = {f"{beads[i]}-{beads[j]}": pair_sd(i, j) for i, j in pairs}
        names = [beads[i] for i in frame]
        rec = {
            "kind": kind,
            "frame": names,
            "sites": [beads[s] for s in sites],
            "constraints": [[beads[i], beads[j]] for i, j in pairs],
            "improper": None,
            "buildable": True,
            "problem": None,
            "error": err,
            "worst_p95": max(p95, default=0.0),
            "worst_max": max(mx, default=0.0),
            "side_sd": side_sd,
            "max_side_sd": max(side_sd.values()),
            "mean_side_sd": float(np.mean(list(side_sd.values()))),
            "diagonal": None,
            "inside": None,
            "funct": None,
            "fold": None,
            "attachments_on_frame": [b for b in names if b in attach],
            "attachments_as_sites": [beads[s] for s in sites if beads[s] in attach],
        }
        rec.update(extra)
        return rec

    frames = []
    n = len(beads)
    if "triangle" in kinds:
        for frame in itertools.combinations(range(n), 3):
            sites = [s for s in range(n) if s not in frame]
            pairs = list(itertools.combinations(frame, 2))
            ratio, max_angle = _triangle_shape(avg[list(frame)])
            try:
                factors, _ = _vsites3_factors(avg, list(frame))
            except ValueError as err:
                frames.append(
                    record(
                        "triangle",
                        frame,
                        sites,
                        pairs,
                        {},
                        buildable=False,
                        problem=str(err),
                        equilateral=ratio,
                        max_angle=max_angle,
                    )
                )
                continue
            a, b, c = factors[sites].T
            funct = np.where(np.abs(c) < c_cutoff, 1, 4)
            c = np.where(funct == 4, c, 0.0)

            def build(pos, a=a, b=b, c=c, frame=frame):
                o = pos[..., frame[0], :]
                v1 = pos[..., frame[1], :] - o
                v2 = pos[..., frame[2], :] - o
                cross = np.cross(v1, v2)
                return (
                    o[..., None, :]
                    + a[:, None] * v1[..., None, :]
                    + b[:, None] * v2[..., None, :]
                    + c[:, None] * cross[..., None, :]
                )

            frames.append(
                record(
                    "triangle",
                    frame,
                    sites,
                    pairs,
                    errors(sites, build(avg), build(xyz)),
                    equilateral=ratio,
                    max_angle=max_angle,
                    inside=int(np.sum((a >= 0) & (b >= 0) & (a + b <= 1))),
                    funct={beads[s]: int(f) for s, f in zip(sites, funct)},
                )
            )

    if "hinge" in kinds and n >= 4:
        for quad in itertools.combinations(range(n), 4):
            for edge in itertools.combinations(quad, 2):
                wa, wd = [q for q in quad if q not in edge]
                frame = (wa, edge[0], edge[1], wd)
                a_, b_, c_, d_ = frame
                sites = [s for s in range(n) if s not in quad]
                pairs = [(a_, b_), (a_, c_), (b_, c_), (b_, d_), (c_, d_)]
                shapes = [
                    _triangle_shape(avg[[a_, b_, c_]]),
                    _triangle_shape(avg[[b_, c_, d_]]),
                ]
                solve = _vsitesn_solver(avg[list(frame)], planar_tolerance)
                weights, problem = [], None
                for s in sites:
                    try:
                        w = solve(
                            avg[s], beads[s], weight_cutoff, reconstruction_cutoff
                        )
                    except ValueError as err:
                        problem = problem or str(err)
                        w = solve(avg[s], beads[s], weight_cutoff, np.inf)
                    weights.append(w)
                weights = np.array(weights).reshape(len(sites), 4)
                fold = _circular_mean_sd(_dihedrals_deg(xyz[:, list(frame)]))
                frames.append(
                    record(
                        "hinge",
                        frame,
                        sites,
                        pairs,
                        errors(
                            sites,
                            weights @ avg[list(frame)],
                            np.einsum("sk,nkx->nsx", weights, xyz[:, list(frame)]),
                        ),
                        improper=[beads[i] for i in frame],
                        buildable=problem is None,
                        problem=problem,
                        equilateral=min(s[0] for s in shapes),
                        max_angle=max(s[1] for s in shapes),
                        fold={"mean": fold[0], "sd": fold[1]},
                        diagonal=bool(abs(fold[0]) > 90),
                    )
                )

    # The paper's construction first: a hinge, sharing a diagonal. Errors
    # within 0.001 Å count as equal (one hinge's four beads build the sites
    # the same way whatever the shared edge), then the sharper sides first.
    frames.sort(
        key=lambda f: (
            not f["buildable"],
            f["kind"] != "hinge",
            f["diagonal"] is False,
            round(f["worst_p95"], 3),
            f["max_side_sd"],
            f["mean_side_sd"],
        )
    )
    if _resolve(verbose, "verbose"):
        print(_vsite_frames_report(frames, beads, resname, len(xyz), kinds, top))
    return frames


def _vsite_frames_report(frames, beads, resname, n_samples, kinds, top):
    """Text block printed by `vsite_frames`."""
    header = (
        f"Virtual-site frames for {' '.join(beads)} ({resname}; reconstruction "
        f"error of the worst site over {n_samples} samples, Å):"
    )
    lines = [header]
    for kind in ("hinge", "triangle"):
        if kind not in kinds:
            continue
        of_kind = [f for f in frames if f["kind"] == kind]
        ok = [f for f in of_kind if f["buildable"]]
        if not of_kind:
            lines.append(f"{kind}: none (needs at least 4 beads)")
            continue
        lines.append(
            f"{kind} (best {min(top, len(ok))} of {len(ok)} buildable; "
            f"{len(of_kind) - len(ok)} not buildable)"
        )
        if not ok:
            continue
        if kind == "hinge":
            lines.append(
                "  frame (a [b c] d)        sites          p95 / max    "
                "side sd  fold (°)        edge  equil.  angle  attachments"
            )
        else:
            lines.append(
                "  frame               sites          p95 / max    "
                "side sd  inside  equil.  angle  attachments"
            )
        for f in ok[:top]:
            a, b, c, d = (f["frame"] + [None])[:4]
            att = []
            if f["attachments_on_frame"]:
                att.append(" ".join(f["attachments_on_frame"]) + " on frame")
            if f["attachments_as_sites"]:
                att.append(" ".join(f["attachments_as_sites"]) + " as site")
            common = (
                f"{' '.join(f['sites']) or '-':<14} "
                f"{f['worst_p95']:4.2f} / {f['worst_max']:4.2f}  "
                f"{f['max_side_sd']:6.3f}  "
            )
            if kind == "hinge":
                frame = f"{a} [{b} {c}] {d}"
                fold = f"{f['fold']['mean']:7.1f} ± {f['fold']['sd']:4.1f}"
                edge = "diag" if f["diagonal"] else "side"
                lines.append(
                    f"  {frame:<24} {common}{fold:<15} {edge:<5} "
                    f"{f['equilateral']:5.2f}  {f['max_angle']:5.0f}  {'; '.join(att)}"
                )
            else:
                frame = " ".join(f["frame"])
                inside = f"{f['inside']}/{len(f['sites'])}"
                lines.append(
                    f"  {frame:<19} {common}{inside:<7} {f['equilateral']:5.2f}  "
                    f"{f['max_angle']:5.0f}  {'; '.join(att)}"
                )
    return "\n".join(lines)
