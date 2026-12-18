"""
The rules' constructions, built in full in iteration 1 (R05) because nothing
of them can wait for a later run. They make the topology before the first
action.

- Rigid units (X02, X03): a hinge, or a triangle if no hinge is buildable; a
  constrained frame and the other beads as virtual sites.
- Divide and conquer (X08, R03): rigid fragments joined by a rotatable bond,
  through their dummies.

The other bonds of iteration 1 are actions like any other, checked by
`policy.py`. Code makes every choice here by the rules' defaults; only the
frame of a rigid unit can be given.

Rule IDs (R.., X..) are the rows of plans/rule-classification.md.
"""

from itertools import permutations, product
from pathlib import Path

import MDAnalysis as md

from ..measurer import measure_bonded_terms
from ..plot import describe_distribution
from ..vsites import (
    align_mol_to_single_traj,
    generate_virtual_sites3,
    generate_virtual_sitesN,
    rigid_units,
    vsite_frames,
)
from .build import estimate, set_angle_types
from .policy import check_frame
from .topology import Change, Exclusion, Site, Term, Topology


def start_topology(
    mapping,
    resname,
    candidates,
    structure,
    trajectory,
    workdir,
    units=None,
    frames=None,
):
    """
    The molecule's beads with its rigid units and divide-and-conquer links.

    Parameters
    ----------
    mapping : dict
    resname : str
    candidates : Candidates
        Of this molecule. The terms built here that aren't in it yet are
        measured and added, with each dummy's out-of-plane dihedrals, which
        get no term but are compared after the run (X09).
    structure, trajectory : str or Path
        The mapped AA trajectory.
    workdir : str or Path
        Existing folder for the average structures.
    units : list of dict, optional
        What `rigid_units` returned, e.g. with the beads attached to a large
        rigid core (X06). Flexible ones aren't built. Default: the units it
        finds by itself.
    frames : dict, optional
        ``{("A", "B", "C", "D"): reason}`` to build a unit on another frame
        than the first one `vsite_frames` lists (X02, X03).

    Returns
    -------
    Topology
        Its `units` also have the frame's kind, the worst reconstruction error
        (Å) and why the frame was chosen, for the report.
    """
    topology, survey = Topology.from_mapping(mapping, resname), candidates.survey
    universe = md.Universe(str(structure), str(trajectory))
    if units is None:
        units = rigid_units(universe, resname, survey, verbose=False)

    def average(beads):
        return average_structure(structure, trajectory, resname, beads, workdir)

    frames = dict(frames or {})
    for unit in units:
        if unit["status"] == "flexible":
            continue
        mean = average(unit["beads"])
        options = vsite_frames(
            universe, resname, unit["beads"], mean, survey=survey, verbose=False
        )
        frame, reason = _choose_frame(options, frames)
        _add_unit(topology, candidates, universe, mean, unit, frame, reason)
    if frames:
        raise ValueError(f"No rigid unit has these frames: {list(frames)}")

    for dummy, frame in survey["dummies"].items():
        lines, _ = generate_virtual_sitesN(
            average(frame),
            frame,
            selection=f"name {' '.join([*frame, dummy])}",
            output="name",
            include_exclusions=False,
        )
        _add_lines(topology, lines, "X08", "")
    links = {}  # two fragments can be linked through more than one pair of beads
    for link in survey["dummy_links"]:
        links.setdefault(tuple(link["dummies"]), []).append(link["beads"])
    for dummies, linked in links.items():
        _add_link(topology, candidates, universe, dummies, linked)
    set_angle_types(topology, candidates, 1)
    return topology


def average_structure(structure, trajectory, resname, beads, workdir):
    """
    The molecule averaged over the trajectory after aligning it on these beads
    (Universe). The files are written to `workdir`.
    """
    files = {
        key: str(Path(workdir) / f"{what}_{'-'.join(beads)}{suffix}")
        for key, what, suffix in (
            ("output_xtc", "aligned", ".xtc"),
            ("output_gro", "reference", ".gro"),
            ("average_gro", "average", ".gro"),
        )
    }
    align_mol_to_single_traj(
        str(structure),
        str(trajectory),
        selection=f"resname {resname}",
        align_selection=f"name {' '.join(beads)}",
        **files,
    )
    return md.Universe(files["average_gro"])


def _measure(universe, resname, terms):
    """`measure_bonded_terms` of bead tuples of any length."""
    return measure_bonded_terms(
        universe, resname, *([t for t in terms if len(t) == n] for n in (2, 3, 4))
    )


# ------------------------------------------------------------------ rigid units


def _choose_frame(options, frames):
    """The frame to use and why; a given one is taken out of `frames`."""
    frame, reason = options[0], "the first frame of vsite_frames"
    for option in options:
        if (beads := tuple(option["frame"])) in frames:
            frame, reason = option, frames.pop(beads)
            if not reason.strip():
                raise ValueError(f"{'-'.join(beads)}: say why this frame")
            break
    if found := check_frame(frame, options):
        raise ValueError(str(found[0]))
    return frame, reason


def _add_unit(topology, candidates, universe, average, unit, frame, reason):
    """Frame constraints, sites, masses, exclusions and a hinge's improper."""
    hinge = frame["kind"] == "hinge"
    rule = "X02" if hinge else "X03"
    generate = generate_virtual_sitesN if hinge else generate_virtual_sites3
    lines, mapping = generate(
        average,
        frame["frame"],
        selection=f"name {' '.join(unit['beads'])}",
        output="name",
        include_constraints=True,
        mass_split="equal",
        mapping={topology.resname: topology.beads},
        resname=topology.resname,
    )
    topology.beads = mapping[topology.resname]
    _add_lines(topology, lines, rule, f"{frame['kind']} of a rigid unit")
    if hinge:
        candidates.add(_measure(universe, topology.resname, [frame["improper"]]))
        why = "keeps the hinge flat"
        _add_term(topology, candidates, frame["improper"], "improper", rule, why)
    about_frame = ("kind", "frame", "sites", "diagonal", "worst_p95", "worst_max")
    topology.units.append(
        {
            "beads": list(unit["beads"]),
            "status": unit["status"],
            "max_sd": unit["max_sd"],
            **{key: frame[key] for key in about_frame},
            "reason": reason,
        }
    )


def _add_term(topology, candidates, beads, kind, rule, reason):
    sites = [s.bead for s in topology.sites]
    term = estimate(candidates, candidates.find(beads), kind, sites=sites)
    term.changes = [Change(1, rule, reason)]
    topology.add(term)


def _add_lines(topology, lines, rule, reason):
    """Add what a virtual-site generator wrote with ``output="name"``."""
    section = None
    for line in lines:
        values = line.split(";")[0].split()
        if line.startswith("["):
            section = values[1]
        elif not values:
            continue
        elif section == "constraints":
            ref = float(values[3])
            change = Change(1, rule, reason)
            topology.add(Term("constraint", values[:2], 1, ref, ref, changes=[change]))
        elif section == "virtual_sites3":
            site, *frame, funct = values[:5]
            params = [float(v) for v in values[5:]]
            topology.add(Site(site, section, int(funct), frame, params))
        elif section == "virtual_sitesn":
            weights = [float(v) for v in values[3::2]]
            topology.add(
                Site(values[0], section, int(values[1]), values[2::2], weights)
            )
        elif section == "exclusions":
            for other in values[1:]:
                change = Change(1, "R03", reason)
                topology.add(Exclusion((values[0], other), [change]))


# ----------------------------------------------------------- divide and conquer


def _add_link(topology, candidates, universe, dummies, linked):
    """
    Join two fragments through their dummies (X08): the dummy-dummy bond, one
    linking angle per fragment, the torsion with its two angles, and the
    exclusions between the fragments (R03).

    The stages of the other terms still hold: the torsion goes in now only if
    its minima are sharp (a borderline one waits for iteration 4, R24), and no
    multimodal angle goes in before iteration 3 (R32).
    """
    d1, d2 = dummies
    f1, f2 = (candidates.survey["dummies"][d] for d in dummies)
    # Each angle is picked from all the beads of the fragment that could make it.
    ends = [(f1, {a for a, _ in linked}, d2), (f2, {b for _, b in linked}, d1)]
    linking = [
        [(x, bead, other) for bead in frame if bead in at for x in frame if x != bead]
        for frame, at, other in ends
    ]
    axis = [[(i, d1, d2) for i in f1], [(d1, d2, j) for j in f2]]
    corners = [list(permutations(frame, 3)) for frame in (f1, f2)]
    options = [t for group in (*linking, *axis, *corners) for t in group]
    aa = _measure(universe, topology.resname, options)["angles"]
    mean = {
        tuple(beads): describe_distribution(aa["bins"], hist, "angle")["mean"]
        for beads, hist in zip(aa["targets"], aa["hist"])
    }

    def closest(angles, value):
        return min(angles, key=lambda t: abs(mean[t] - value))

    linking = [closest(angles, 180) for angles in linking]
    torsion = (*closest(axis[0], 90), closest(axis[1], 90)[2])
    out_of_plane = [
        (closest([t for t in found if t[1:] == (x, bead)], 90)[0], x, bead, other)
        for found, (x, bead, other) in zip(corners, linking)
    ]
    terms = [dummies, *linking, torsion[:3], torsion[1:], torsion, *out_of_plane]
    candidates.add(_measure(universe, topology.resname, terms))

    def add(beads, kind, reason):
        _add_term(topology, candidates, beads, kind, "X08", reason)

    def is_unimodal(beads):
        return "multimodal" not in candidates.find(beads).tags

    add(dummies, "bond", "joins the two fragments")
    for beads in filter(is_unimodal, linking):
        add(beads, "angle", "linking angle, the closest to linear")
    angles = torsion[:3], torsion[1:]
    if "sharp" in candidates.find(torsion).tags and all(map(is_unimodal, angles)):
        for beads in angles:
            add(beads, "angle", "angle of the torsion")
        add(torsion, "proper", "torsion between the two fragments")
    for pair in product(f1, f2):
        change = Change(1, "R03", "the dummies hold the two fragments")
        topology.add(Exclusion(pair, [change]))
