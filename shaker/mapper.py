"""Map AA/QM trajectories to CG representations."""

import warnings
from itertools import combinations
from pathlib import Path

import MDAnalysis as md
import numpy as np

from .helper import _BEAD_RATIOS, _size_from_name, _size_label
from .options import _progress, _resolve


def _write_mapping_report(u, mapping, outdir, outname, verbose=True):
    """
    Write a mapping quality report to a log file.

    For each residue in the mapping, reports the number of heavy atoms,
    beads produced (with type breakdown if bead types are available), and
    the bead-to-atom mismatch evaluated against the Martini 3 tolerance
    (±1 per 10 heavy atoms).

    Bead size classes are inferred from the bead type string via
    `_size_from_name` (R=regular, S=small, T=tiny, U=virtual). Virtual
    beads contribute 0 to the expected heavy atom count. If no ``type``
    fields are present in the mapping, an unweighted 4:1 ratio is assumed.
    If only some beads have a type field, a warning is emitted and the
    unweighted ratio is used.

    Parameters
    ----------
    u : MDAnalysis.Universe
        The atomistic universe.
    mapping : dict
        The atom-to-bead mapping dictionary (same format as in `map_aa2cg`).
    outdir : Path
        Directory where the log file will be written.
    outname : str
        Base name used for the log file ({outname}_mapping.log).
    verbose : bool, optional
        If ``True`` (default), print where the log was written and the report
        itself, in addition to writing it to the log file.
    """
    log_path = outdir / f"{outname}_mapping.log"

    lines = []
    lines.append("Mapping summary")
    lines.append("=" * 50)
    lines.append("")

    for resname, beads in mapping.items():
        residues = u.select_atoms(f"resname {resname}").residues
        if len(residues) == 0:
            continue

        ref_res = residues[0]
        n_heavy = len(ref_res.atoms.select_atoms("not name H*"))
        n_beads = len(beads)

        all_typed = all("type" in bead_def for bead_def in beads.values())
        any_typed = any("type" in bead_def for bead_def in beads.values())

        if any_typed and not all_typed:
            missing = [
                name for name, bead_def in beads.items() if "type" not in bead_def
            ]
            lines.append(
                f"  WARNING: mixed typing for {resname} — "
                f"beads missing type: {missing}. "
                f"Falling back to unweighted ratio."
            )
            lines.append("")

        if all_typed:
            bead_types = [bead_def["type"] for bead_def in beads.values()]
            size_classes = _size_from_name(bead_types)
            type_counts = {"R": 0, "S": 0, "T": 0, "U": 0}
            for sc in size_classes:
                type_counts[sc] += 1

            type_str = (
                f"[{type_counts['R']} regular, "
                f"{type_counts['S']} small, "
                f"{type_counts['T']} tiny"
                + (f", {type_counts['U']} virtual]" if type_counts["U"] else "]")
            )

            expected_heavy = sum(
                _BEAD_RATIOS.get(_size_label.get(sc, "regular"), 4)
                for sc in size_classes
                if sc != "U"
            )
            ratio_label = "Bead/atom mismatch (weighted)  "
        else:
            type_str = "[bead types not specified]"
            expected_heavy = n_beads * 4
            ratio_label = "Bead/atom mismatch (unweighted)"

        ratio_diff = n_heavy - expected_heavy
        tolerance = max(1, round(n_heavy / 10))
        abs_diff = abs(ratio_diff)

        if abs_diff == 0:
            ratio_status = "OK"
        elif abs_diff <= tolerance:
            ratio_status = f"ACCEPTABLE (within Martini 3 tolerance of ±{tolerance})"
        elif ratio_diff > tolerance:
            ratio_status = f"UNDER-MAPPED (exceeds tolerance of ±{tolerance})"
        else:
            ratio_status = f"OVER-MAPPED  (exceeds tolerance of ±{tolerance})"

        lines.append(f"Residue : {resname}")
        lines.append(f"  Heavy atoms in residue   : {n_heavy}")
        lines.append(f"  Beads produced           : {n_beads} {type_str}")
        lines.append(f"  {ratio_label}  : {ratio_diff:+d}  [{ratio_status}]")
        lines.append("")

    report_str = "\n".join(lines)

    with open(log_path, "w") as f:
        f.write(report_str)

    if verbose:
        print(f"Mapping log written to {log_path}\n")
        print(report_str)


def map_aa2cg(
    gro, xtc, mapping, outname="cg_mapped", outdir=".", report=True, verbose=None
):
    """
    Map an atomistic trajectory to a coarse-grained representation.

    This function constructs coarse-grained beads from atomistic coordinates by
    computing the center of geometry of user-defined groups of atoms for each
    residue. The mapping is applied to every frame of the input trajectory,
    producing a coarse-grained trajectory and a representative structure.

    Parameters
    ----------
    gro : str or Path
        Atomistic structure file (.gro or .pdb) used to initialize the system.
    xtc : str or Path
        Atomistic trajectory file (.xtc or .trr) containing the coordinates
        to be mapped.
    mapping : dict
        Dictionary defining the atom-to-bead mapping. The expected format is::

            mapping = {
                "RESNAME": {
                    "BEAD1": {
                        "type": "BEADTYPE",
                        "charge": 0,
                        "atoms": ["ATOM1", "ATOM2", ...],
                    },
                    "BEAD2": {
                        "type": "BEADTYPE",
                        "charge": 0,
                        "atoms": ["ATOM3", "ATOM4", ...],
                    },
                }
            }

        The top-level keys correspond to residue names present in the atomistic
        system. Each bead entry is keyed by the desired CG bead name and must
        contain an ``atoms`` field listing the atom names contributing to that
        bead. Optional ``type`` and ``charge`` fields may be provided; the
        ``type`` field is used to infer bead size class (R/S/T/U) for
        type-weighted mismatch reporting.
    outname : str, optional
        Base name of the output files. Default is ``"cg_mapped"``.
    outdir : str or Path, optional
        Directory where the mapped structure and trajectory will be written.
        Created if it does not exist. Default is ``"."``.
    report : bool, optional
        If ``True`` (default), write a mapping quality report to
        ``{outdir}/{outname}_mapping.log`` after the trajectory is written.
        The report lists for each residue: the number of heavy atoms, the
        number and type breakdown of beads produced, and the bead-to-atom
        mismatch evaluated against the Martini 3 tolerance (±1 per 10 heavy
        atoms). When bead ``type`` fields are present the mismatch is
        type-weighted (regular=4, small=3, tiny=2, virtual=0); otherwise an
        unweighted 4:1 ratio is assumed.
    verbose : bool or None, optional
        Whether to print the mapping report (and where its log was written)
        in addition to writing it to the log file. None (default) uses the
        SHAKER-wide setting (see `set_options`), which is True unless
        changed. Has no effect if ``report`` is ``False``.

    Returns
    -------
    None

    Notes
    -----
    - Bead coordinates are computed as the center of geometry (COG) of the
      atoms assigned to each bead.
    - Atom names may appear multiple times in a bead definition to apply
      weighting when computing the bead center.
    - The output trajectory contains one particle per bead in the order defined
      by the mapping dictionary.
    - The output structure corresponds to the first frame of the mapped
      trajectory.
    - Atom selections that do not match any atoms will raise a ``ValueError``.
    """

    gro = Path(gro).resolve()
    xtc = Path(xtc).resolve()
    outdir = Path(outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            message=r"Element information is missing, elements attribute will not be populated.*",
            category=UserWarning,
            module=r"MDAnalysis\.topology\.PDBParser",
        )
        u = md.Universe(gro, xtc)

    # Build bead AtomGroups in the exact order we want
    bead_agg = []
    out_resids = []
    out_resnames = []
    out_atomnames = []

    for resname, beads in mapping.items():
        for res in u.select_atoms(f"resname {resname}").residues:
            atoms = res.atoms
            for bead_name, bead_def in beads.items():
                agg_whole = u.select_atoms("name empty")
                for atom in bead_def["atoms"]:
                    agg = atoms.select_atoms(f"name {atom}")
                    if len(agg) == 0:
                        raise ValueError(
                            f"Atom '{atom}' not found in resname "
                            f"'{resname}' (resid {res.resid})"
                        )
                    agg_whole += agg

                bead_agg.append(agg_whole)
                out_resids.append(res.resid)
                out_resnames.append(res.resname)
                out_atomnames.append(bead_name)

    n_beads = len(bead_agg)
    if n_beads == 0:
        raise ValueError(
            "No beads were generated. Check the mapping and residue names."
        )

    # Create an empty CG Universe with n_beads atoms
    cg = md.Universe.empty(
        n_atoms=n_beads,
        n_residues=n_beads,
        atom_resindex=np.arange(n_beads),
        trajectory=True,
    )

    cg.add_TopologyAttr("name", out_atomnames)
    cg.add_TopologyAttr("resname", out_resnames)
    cg.add_TopologyAttr("resid", out_resids)

    coords = np.zeros((n_beads, 3), dtype=np.float32)
    out_gro = outdir / f"{outname}.gro"
    out_xtc = outdir / f"{outname}.xtc"

    wrote_gro = False
    with md.Writer(out_xtc.as_posix(), n_beads) as W:
        for ts in _progress(u.trajectory, desc="Mapping the trajectory"):
            for k, ag in enumerate(bead_agg):
                with warnings.catch_warnings():
                    warnings.filterwarnings("ignore", message=".*duplicates.*")
                    coords[k] = ag.center_of_geometry()
            cg.atoms.positions = coords
            W.write(cg.atoms)
            if not wrote_gro:
                with warnings.catch_warnings():
                    warnings.filterwarnings(
                        "ignore",
                        message=r"missing dimension - setting unit cell to zeroed box.*",
                        category=UserWarning,
                    )
                    cg.atoms.write(out_gro.as_posix())
                wrote_gro = True

    if report:
        _write_mapping_report(
            u, mapping, outdir, outname, verbose=_resolve(verbose, "verbose")
        )


def bead_neighbours(structure, mapping, resname, verbose=None):
    """
    Find which CG beads are bonded and how, from the AA bonds, as data.

    This is what choosing the bonded terms starts from: which beads are
    bonded and how, the bead rings, and the candidate angles and
    dihedrals. Two beads are neighbours if an atom of one is bonded to an
    atom of the other, directly or through atoms that belong to no bead,
    or if they share an atom. AA bonds are guessed by MDAnalysis from
    interatomic distances, on the first residue named `resname` in
    `structure`.

    Parameters
    ----------
    structure : str or Path
        AA structure file (e.g. .gro or .pdb). No trajectory is needed.
    mapping : dict
        Mapping dictionary in SHAKER format.
    resname : str
        Residue name of the mapped molecule.
    verbose : bool or None, optional
        Whether to print each bead's neighbours, the bead rings, how the
        pairs are linked (naming the beads joined through unmapped atoms)
        and the number of candidate terms. None (default) uses the
        SHAKER-wide setting (see `set_options`), which is True unless
        changed.

    Returns
    -------
    dict
        - neighbours: ``{bead: [neighbouring beads]}``, in mapping order.
        - links: one dict per neighbouring pair: beads ``(a, b)``; kinds,
          from "shared_atom" (an atom in both beads), "direct" (an AA bond
          between atoms of the two beads) and "via_unmapped" (bonded
          through atoms that belong to no bead); linker_atoms, the shared
          atoms and the unmapped atoms joining the two.
        - rings: bead rings, cycles of up to 8 bonded beads with no
          shortcut through them. These usually, but not always, follow
          chemical rings. For Martini the bead ring is what matters: a
          3-bead ring is a triangle of bonds or constraints, unless its
          sides are all "via_unmapped" through the same atoms (beads
          around one unmapped group).
        - angles: chain angles ``(a, b, c)``, paths of three neighbouring
          beads.
        - dihedrals: chain dihedrals ``(a, b, c, d)``, paths of four
          different neighbouring beads.
        - skip_angles: skip-bead angles ``(a, b, c)``: each consecutive pair
          one or two neighbour steps apart, at least one pair two, and
          neither outer bead the bead in between the other pair (the angle
          would fold back on itself).
        - dummies: ``{dummy: [frame beads]}`` for beads of type U (virtual
          sites with no interactions, e.g. at a ring's centre): the beads
          that share atoms with it, which it is built from. Dummies are
          left out of everything above (no neighbours, rings or paths).
        - dummy_links: one dict per link between the frames of two
          different dummies: dummies ``(Da, Db)``, the linked beads
          ``(a, b)`` (a in Da's frame) and the link kinds. These links are
          left out of `neighbours` and `links`: the two frames are joined
          through their dummies instead ("divide and conquer",
          martini_rules.md).

        Pairs and paths come once each, with the first bead before the last
        in mapping order, and lists are sorted by mapping order.

    Warns
    -----
    UserWarning
        If mapped atom names are absent from the first matching residue. The
        warning identifies the affected beads; those atoms are ignored.

    Raises
    ------
    ValueError
        If `resname` is not in `structure` or `mapping`, or if bonds cannot
        be guessed (e.g. atom types cannot be inferred from atom names).

    Examples
    --------
    >>> survey = bead_neighbours("AA.pdb", mapping, "MOL")
    >>> [l["beads"] for l in survey["links"] if "via_unmapped" in l["kinds"]]
    """
    survey = _survey(structure, mapping, resname)
    if _resolve(verbose, "verbose"):
        print(_neighbours_report(survey, mapping[resname], resname))
    return survey


def _survey(structure, mapping, resname):
    """`bead_neighbours`' result, without printing (warnings point at the caller)."""
    if resname not in mapping:
        raise ValueError(f"No mapping found for resname '{resname}'")
    beads = mapping[resname]
    order = list(beads)
    rank = {b: i for i, b in enumerate(order)}

    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=r"Element information is missing")
        u = md.Universe(str(structure))
    residues = u.select_atoms(f"resname {resname}").residues
    if len(residues) == 0:
        raise ValueError(f"No residue named '{resname}' in {structure}")
    atoms = residues[0].atoms
    try:
        atoms.guess_bonds()
    except (ValueError, KeyError) as err:
        raise ValueError(
            f"Could not guess AA bonds for '{resname}' in {structure}: {err}"
        ) from err

    # Beads each atom belongs to (by atom name), and atom-atom bonds. Dummy
    # beads (type U) are virtual sites with no interactions: they are kept
    # out of the links and only recorded with the beads whose atoms they share.
    names = list(atoms.names)
    atom_names = set(names)
    missing_by_bead = {}
    atom_beads = [set() for _ in names]
    dummy_atoms = {b: set() for b, info in beads.items() if info.get("type") == "U"}
    for bead, info in beads.items():
        missing = sorted(set(info["atoms"]) - atom_names)
        if missing:
            missing_by_bead[bead] = missing
        for name in info["atoms"]:
            if name in atom_names:
                k = names.index(name)
                if bead in dummy_atoms:
                    dummy_atoms[bead].add(k)
                else:
                    atom_beads[k].add(bead)
    dummies = {
        d: sorted(set().union(*(atom_beads[k] for k in ks)), key=rank.get)
        for d, ks in dummy_atoms.items()
    }
    if missing_by_bead:
        details = "; ".join(
            f"bead '{bead}': {', '.join(missing)}"
            for bead, missing in missing_by_bead.items()
        )
        warnings.warn(
            f"Atom names in the mapping are absent from residue '{resname}' "
            f"in {structure}: {details}",
            UserWarning,
            stacklevel=3,  # the public function's caller
        )
    local = {a.index: k for k, a in enumerate(atoms)}
    bonded = [set() for _ in names]
    for a, b in atoms.bonds.indices:
        if a in local and b in local:
            bonded[local[a]].add(local[b])
            bonded[local[b]].add(local[a])

    links = {}  # (a, b) in mapping order → kinds and linker atom indices

    def link(a, b, kind, linker=()):
        rec = links.setdefault(
            tuple(sorted((a, b), key=rank.get)), {"kinds": set(), "atoms": set()}
        )
        rec["kinds"].add(kind)
        rec["atoms"].update(linker)

    for k, own in enumerate(atom_beads):
        for a, b in combinations(own, 2):
            link(a, b, "shared_atom", [k])
        for n in bonded[k]:
            for a in own:
                for b in atom_beads[n] - {a}:
                    link(a, b, "direct")
    # Atoms in no bead, in bonded groups: every two beads bonded to the same
    # group are linked through it.
    grouped = set()
    for start, own in enumerate(atom_beads):
        if own or start in grouped:
            continue
        group, stack = {start}, [start]
        while stack:
            for n in bonded[stack.pop()]:
                if not atom_beads[n] and n not in group:
                    group.add(n)
                    stack.append(n)
        grouped |= group
        touching = set().union(*(atom_beads[n] for k in group for n in bonded[k]))
        for a, b in combinations(touching, 2):
            link(a, b, "via_unmapped", group)

    # A link between the frames of two different dummies is left to the
    # dummies (divide and conquer): out of the neighbours, into dummy_links.
    dummy_links = []
    for pair in sorted(links, key=lambda p: _ranks(p, rank)):
        a, b = pair
        joined = [
            (da, db)
            for da, fa in dummies.items()
            for db, fb in dummies.items()
            if da != db and a in fa and b in fb and a not in fb and b not in fa
        ]
        if joined:
            da, db = joined[0]
            first = rank[da] < rank[db]
            dummy_links.append(
                {
                    "dummies": (da, db) if first else (db, da),
                    "beads": pair if first else pair[::-1],
                    "kinds": sorted(links.pop(pair)["kinds"]),
                }
            )

    neighbours = {b: [] for b in order}
    for a, b in links:
        neighbours[a].append(b)
        neighbours[b].append(a)
    neighbours = {b: sorted(n, key=rank.get) for b, n in neighbours.items()}
    return {
        "neighbours": neighbours,
        "links": [
            {
                "beads": pair,
                "kinds": sorted(rec["kinds"]),
                "linker_atoms": [names[k] for k in sorted(rec["atoms"])],
            }
            for pair, rec in sorted(links.items(), key=lambda kv: _ranks(kv[0], rank))
        ],
        "rings": _bead_rings(neighbours),
        **_bead_paths(neighbours),
        "dummies": dummies,
        "dummy_links": dummy_links,
    }


def _ranks(beads, rank):
    return [rank[b] for b in beads]


def _bead_paths(neighbours):
    """Chain angles, chain dihedrals and skip-bead angles (see `bead_neighbours`)."""
    rank = {b: i for i, b in enumerate(neighbours)}

    def once(path):  # first bead before the last in mapping order
        return path if rank[path[0]] < rank[path[-1]] else path[::-1]

    def by_rank(paths):
        return sorted(paths, key=lambda p: _ranks(p, rank))

    angles = {
        once((a, b, c)) for b in neighbours for a, c in combinations(neighbours[b], 2)
    }
    dihedrals = {
        once((a, b, c, d))
        for b in neighbours
        for c in neighbours[b]
        for a in neighbours[b]
        for d in neighbours[c]
        if len({a, b, c, d}) == 4
    }
    # Beads two steps from each bead, with the bead(s) in between.
    between = {
        b: {
            x: set(neighbours[b]) & set(neighbours[x])
            for m in neighbours[b]
            for x in neighbours[m]
            if x != b and x not in neighbours[b]
        }
        for b in neighbours
    }
    skip = set()
    for b in neighbours:
        near = [*neighbours[b], *between[b]]
        for a, c in combinations(near, 2):
            two_a, two_c = a in between[b], c in between[b]
            if not (two_a or two_c):
                continue  # a chain angle
            if (two_a and c in between[b][a]) or (two_c and a in between[b][c]):
                continue  # folds back on itself
            skip.add(once((a, b, c)))
    return {
        "angles": by_rank(angles),
        "dihedrals": by_rank(dihedrals),
        "skip_angles": by_rank(skip),
    }


def _bead_rings(neighbours, max_size=8):
    """
    Cycles of bonded beads with no shortcut (chord) through them, up to
    `max_size` beads, each listed once starting from its first bead.
    """
    rank = {b: i for i, b in enumerate(neighbours)}
    adj = {b: set(n) for b, n in neighbours.items()}
    rings = []

    def extend(path):
        for n in adj[path[-1]]:
            # Only grow from the ring's first bead, never revisit, and skip
            # beads bonded to the middle of the path (that would be a chord).
            if rank[n] <= rank[path[0]] or n in path:
                continue
            if any(n in adj[p] for p in path[1:-1]):
                continue
            if len(path) >= 2 and path[0] in adj[n]:  # closes the ring
                if rank[path[1]] < rank[n]:  # once, not also reversed
                    rings.append(path + [n])
            elif len(path) < max_size - 1:
                extend(path + [n])

    for bead in neighbours:
        extend([bead])
    return rings


def _neighbours_report(survey, beads, resname):
    """Text block printed by `bead_neighbours`."""
    neighbours = survey["neighbours"]
    labels = {
        b: f"{b} ({info['type']})" if "type" in info else b for b, info in beads.items()
    }
    width = max(map(len, labels.values()))
    dummies = survey.get("dummies", {})
    lines = [f"Bonded bead neighbours ({resname}, from AA bonds):"]
    lines += [
        f"  {labels[b]:<{width}} : "
        + (
            f"dummy, built from {' '.join(dummies[b]) or '-'}"
            if b in dummies
            else " ".join(n) or "-"
        )
        for b, n in neighbours.items()
    ]
    for l in survey.get("dummy_links", []):
        lines.append(
            f"dummy link: {'-'.join(l['dummies'])} (their frames are joined by "
            f"{'-'.join(l['beads'])}, which is left to the dummies)"
        )
    rings = ", ".join("-".join(r) for r in survey["rings"]) or "none"
    lines.append(f"{len(survey['links'])} bonded pairs; bead rings: {rings}")
    via = [l for l in survey["links"] if l["kinds"] == ["via_unmapped"]]
    lines.append(
        f"links: {len(survey['links']) - len(via)} direct or through a shared atom, "
        f"{len(via)} only through unmapped atoms"
    )
    groups = {}  # unmapped atoms → beads joined through them
    for l in via:
        groups.setdefault(tuple(l["linker_atoms"]), set()).update(l["beads"])
    order = list(beads)
    for atoms, joined in groups.items():
        lines.append(
            f"  through {'+'.join(atoms)}: " + " ".join(sorted(joined, key=order.index))
        )
    lines.append(
        f"candidates: {len(survey['angles'])} chain angles, "
        f"{len(survey['dihedrals'])} chain dihedrals, "
        f"{len(survey['skip_angles'])} skip-bead angles"
    )
    return "\n".join(lines)
