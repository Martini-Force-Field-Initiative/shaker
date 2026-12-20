"""
The candidate terms of a molecule, and what code can say about each one.

Everything measured in the mapped AA trajectory becomes a candidate with an
ID, and gets tags from its distribution. The rules use these tags, and so does
the model, which picks candidates by ID instead of typing bead names. Nothing
here decides anything: which terms to add is the decider's choice, and what is
allowed is checked elsewhere.

Rule IDs (R.., S..) are the rows of plans/rule-classification.md.
"""

from dataclasses import dataclass, field
from itertools import combinations, pairwise, product

import numpy as np

from ..plot import describe_distribution

TYPE10_ANGLE, TYPE10_FRACTION = 140.0, 0.01  # R16; the estimator's defaults
CLOSE_PAIR = 5.5  # S04 (Å)
OBVIOUS_SD = 15.0  # S07
STIFF_ANGLE_SD, STIFF_PEAK_SD = 25.0, 40.0  # S08
SHARP_PEAK_SD, FLAT_PEAK_SD = 40.0, 60.0  # R24
OBTUSE_TRIANGLE = 150.0  # R12


def targets(survey):
    """
    What to measure in AA first, as the arguments of `measure_bonded_terms`:
    every bead pair, so that close pairs and end-to-end distances are always
    compared (R39), and the survey's chain angles, skip-bead angles and chain
    dihedrals. For the CG runs, see `Candidates.targets`.
    """
    return {
        "dist_tgts": list(combinations(survey["neighbours"], 2)),
        "ang_tgts": [*survey["angles"], *survey["skip_angles"]],
        "dihed_tgts": list(survey["dihedrals"]),
    }


def reproduced(record):
    """Whether the CG run already shows this `compare_bonded` term (S06)."""
    return record["status"] == "✓" and not record["mean_off"]


def is_off(record):
    """Whether the CG run clearly misses this term: ✗ or `mean-off`."""
    return record["status"] == "✗" or record["mean_off"]


@dataclass
class Candidate:
    """
    One possible term.

    id : "P01" (pair), "A01" (angle) or "D01" (dihedral).
    aa : `describe_distribution` of its AA distribution.
    tags : facts about it:

        - from `describe_distribution`: ``multimodal``, ``flat``, ``planar``,
          ``near-linear``;
        - pairs: ``close_pair`` (beads that aren't neighbours and feel each
          other's full LJ at < 5.5 Å);
        - angles: ``reaches_140`` (type 10 if a dihedral runs through it);
        - dihedrals: ``sharp``, ``borderline`` or ``flat``, by the widest peak;
        - ``stiff_enough`` to get a term from iteration 3 on;
        - ``skip_bead``: not along neighbouring beads; ``link``: through a
          dummy (divide and conquer);
        - ``alternative``: measured after the survey as an alternative of a
          stuck term (S11); the orchestrator sets it. It counts in C3 only
          once the topology has a term on it (M47).
    link : for neighbouring beads, how they are linked (kinds, linker_atoms).
    """

    id: str
    kind: str
    beads: tuple
    aa: dict
    tags: list = field(default_factory=list)
    link: dict | None = None

    @property
    def name(self):
        """Its beads joined by "-", as in `compare_bonded`'s "term"."""
        return "-".join(self.beads)


def _angle_tags(bins, hist, shape):
    w = np.nan_to_num(np.asarray(hist, float))
    tags = []
    if w[np.asarray(bins) >= TYPE10_ANGLE].sum() >= TYPE10_FRACTION * w.sum():
        tags.append("reaches_140")
    if shape["sd"] <= STIFF_ANGLE_SD:
        tags.append("stiff_enough")
    return tags


def _dihedral_tags(shape):
    """By its peaks: two sharp peaks far apart are not a flat torsion."""
    widest = max((p["sd"] for p in shape["peaks"]), default=np.inf)
    if "flat" in shape["flags"] or widest > FLAT_PEAK_SD:
        return ["flat"]
    tags = ["sharp" if widest < SHARP_PEAK_SD else "borderline"]
    return tags + ["stiff_enough"] * (widest <= STIFF_PEAK_SD)


class Candidates:
    """
    The candidates of one molecule, in the order they were measured.
    `measured` keeps their AA distributions, from which the values of every
    term are estimated.

    Parameters
    ----------
    survey : dict
        What `bead_neighbours` returned.
    aa : dict, optional
        `measure_bonded_terms` of the mapped AA trajectory, with at least the
        `targets` of the survey.

    Examples
    --------
    >>> survey = shaker.bead_neighbours("AA.pdb", mapping, "MOL")
    >>> aa = shaker.measure_bonded_terms(u_aa, "MOL", **targets(survey))
    >>> candidates = Candidates(survey, aa)
    >>> candidates["A01"].tags
    """

    def __init__(self, survey, aa=None):
        self.survey = survey
        self._items = []
        self.measured = {}
        if aa is not None:
            self.add(aa)

    def __iter__(self):
        return iter(self._items)

    def __len__(self):
        return len(self._items)

    def __getitem__(self, id):
        found = next((c for c in self._items if c.id == id), None)
        if found is None:
            raise KeyError(f"No candidate {id!r}")
        return found

    @property
    def targets(self):
        """
        Everything to measure in every CG run, as the arguments of
        `measure_bonded_terms`: the candidates, however they came in.
        """
        found = {"dist_tgts": [], "ang_tgts": [], "dihed_tgts": []}
        for key, category in zip(found, ("distances", "angles", "dihedrals")):
            found[key] = list(self.measured.get(category, {}).get("targets", []))
        return found

    def find(self, beads):
        """The candidate on these beads, in either direction, or None."""
        both = tuple(beads), tuple(beads)[::-1]
        return next((c for c in self._items if c.beads in both), None)

    def near_linear_angle(self, candidate):
        """
        A near-linear angle of a dihedral's own (S05: mean > 150° or p99 >
        170° in AA), or None. Such a dihedral isn't judged in C3 nor an S08
        target (M49). An angle that isn't a candidate counts as not
        near-linear: the survey's dihedrals have theirs among its angles, and
        the alternatives of a stuck term are measured with theirs.
        """
        if candidate.kind != "dihedral":
            return None
        angles = (self.find(b) for b in (candidate.beads[:3], candidate.beads[1:]))
        return next((a for a in angles if a and "near-linear" in a.tags), None)

    def add(self, aa):
        """Add what was measured and isn't a candidate yet; IDs continue."""
        for category, kind in (
            ("distances", "pair"),
            ("angles", "angle"),
            ("dihedrals", "dihedral"),
        ):
            number = sum(c.kind == kind for c in self._items)
            measured = aa.get(category) or {"targets": []}
            for i, beads in enumerate(measured["targets"]):
                if self.find(beads):
                    continue
                number += 1
                bins, hist = measured["bins"], measured["hist"][i]
                self._items.append(
                    self._candidate(f"{kind[0].upper()}{number:02d}", beads, bins, hist)
                )
                kept = self.measured.setdefault(
                    category, {"targets": [], "bins": bins, "hist": []}
                )
                if not np.array_equal(kept["bins"], bins):
                    raise ValueError(f"{'-'.join(beads)}: measured with other bins")
                kept["targets"].append(list(beads))
                kept["hist"].append(hist)

    def _candidate(self, id, beads, bins, hist):
        beads = tuple(beads)
        kind = {2: "pair", 3: "angle", 4: "dihedral"}[len(beads)]
        shape = describe_distribution(
            bins, hist, "distance" if kind == "pair" else kind
        )
        if np.isnan(shape["mean"]):
            raise ValueError(f"No AA data for {'-'.join(beads)}")
        tags, link = list(shape["flags"]), None
        if kind == "pair":
            link = next(
                (x for x in self.survey["links"] if set(x["beads"]) == set(beads)), None
            )
            if (
                link is None
                and shape["mean"] < CLOSE_PAIR
                and not self.never_interact(*beads)
            ):
                tags.append("close_pair")
        else:
            if kind == "angle":
                tags += _angle_tags(bins, hist, shape)
            else:
                tags += [t for t in _dihedral_tags(shape) if t not in tags]
            if set(beads) & set(self.survey["dummies"]):
                tags.append("link")
            elif not self._is_chain(beads):
                tags.append("skip_bead")
        return Candidate(id, kind, beads, shape, tags, link)

    def _is_chain(self, beads):
        return all(b in self.survey["neighbours"][a] for a, b in pairwise(beads))

    def never_interact(self, a, b):
        """A dummy with any bead, or beads of two fragments joined by dummies."""
        frames = self.survey["dummies"]
        return bool({a, b} & set(frames)) or any(
            (a in frames[da] and b in frames[db])
            or (b in frames[da] and a in frames[db])
            for da, db in (link["dummies"] for link in self.survey["dummy_links"])
        )

    # ------------------------------------------------------------ same geometry

    def spanned(self, skip):
        """
        The chain angles a skip-bead angle covers (R29, R30): those along its
        path once the beads it skips are put back (A-C-D → A-B-C, B-C-D).
        """
        near = self.survey["neighbours"]
        a, b, c = skip.beads

        def between(x, y):
            return [()] if y in near[x] else [(m,) for m in near[x] if m in near[y]]

        found = set()
        for left, right in product(between(a, b), between(b, c)):
            path = (a, *left, b, *right, c)
            found |= {path[i : i + 3] for i in range(len(path) - 2)}
        return [c for c in self._items if c.beads in found or c.beads[::-1] in found]

    def same_dof(self, x, y):
        """
        Whether two angles fix the same geometry: same vertex, one outer bead
        in common and the other two neighbours; or a skip-bead angle and a
        chain angle it spans.
        """
        for skip, other in ((x, y), (y, x)):
            if "skip_bead" in skip.tags and other in self.spanned(skip):
                return True
        ends = [{c.beads[0], c.beads[2]} for c in (x, y)]
        only_x, only_y = ends[0] - ends[1], ends[1] - ends[0]
        return (
            x.beads[1] == y.beads[1]
            and len(only_x) == len(only_y) == 1
            and only_y.pop() in self.survey["neighbours"][only_x.pop()]
        )

    def preferred(self, x, y):
        """
        Of two angles that fix the same geometry, the one to keep (R21): the
        one further from 180° if either is near-linear, else the stiffer one.
        """
        if any("near-linear" in c.tags for c in (x, y)):
            return max((x, y), key=lambda c: abs(180 - c.aa["mean"]))
        return min((x, y), key=lambda c: c.aa["sd"])

    def alternatives(self, candidate):
        """
        Bead tuples of other coordinates for the same degree of freedom (R27,
        R32, S11), skip-bead ones first. Those that aren't candidates yet have
        to be measured and added.

        - Angle: the angles that fix the same geometry, then the out-of-plane
          dihedral if two of its beads are in a 3-bead ring.
        - Dihedral: the same central bond with other end beads, up to one step
          further out.
        - Pair: the angles between its beads.
        """
        near, beads = self.survey["neighbours"], candidate.beads
        angles = [c for c in self._items if c.kind == "angle" and c is not candidate]
        if candidate.kind == "pair":
            found = [c.beads for c in angles if {c.beads[0], c.beads[2]} == set(beads)]
        elif candidate.kind == "angle":
            found = [c.beads for c in angles if self.same_dof(candidate, c)]
            found += [
                d
                for d in self.survey["dihedrals"]
                for p in (d, d[::-1])
                if tuple(p[:3]) in (beads, beads[::-1]) and p[3] in near[p[1]]
            ]
        else:
            i, j, k, l = beads
            first = dict.fromkeys([*near[j], *near.get(i, ())])
            last = dict.fromkeys([*near[k], *near.get(l, ())])
            found = [(x, j, k, l) for x in first] + [(i, j, k, x) for x in last]
            found += [
                tuple(d if d[1] == j else d[::-1])
                for d in self.survey["dihedrals"]
                if {d[1], d[2]} == {j, k}
            ]
            found = [d for d in dict.fromkeys(found) if len(set(d)) == 4 and d != beads]
        return sorted(found, key=self._is_chain)

    # -------------------------------------- with the topology and the last CG run
    # `comparison`: `compare_bonded` of AA and the last CG run, for all candidates.

    @staticmethod
    def _records(comparison):
        return {record["term"]: record for record in comparison}

    def iteration2(self, comparison, topology):
        """
        The angles iteration 2 can add, as ``{id: [reasons]}``:

        - "obvious" (S07): along neighbouring beads, sd ≤ 15° and not
          reproduced by the CG run;
        - "spans P07" (S15): between the beads of a close pair that the run
          distorts, whatever its sd.

        Never multimodal (R32), nor in a constraint triangle or a built rigid
        unit (R18, X05).
        """
        records, found = self._records(comparison), {}
        for c in self._items:
            if (
                c.kind != "angle"
                or "multimodal" in c.tags
                or not self._is_chain(c.beads)
                or not self._is_free(c, topology)
            ):
                continue
            reasons = []
            if c.aa["sd"] <= OBVIOUS_SD and not reproduced(records[c.name]):
                reasons.append("obvious")
            pair = self.find((c.beads[0], c.beads[2]))
            if (
                "close_pair" in pair.tags
                and not topology.is_excluded(*pair.beads)
                and is_off(records[pair.name])
            ):
                reasons.append(f"spans {pair.id}")
            if reasons:
                found[c.id] = reasons
        return found

    def later(self, comparison, topology):
        """
        The angles and dihedrals worth a term from iteration 3 on (S08): stiff
        enough in AA, not in the topology, and ⚠, ✗ or `mean-off` in CG.
        """
        records = self._records(comparison)
        return [
            c
            for c in self._items
            if "stiff_enough" in c.tags
            and self._is_free(c, topology)
            and not reproduced(records[c.name])
        ]

    def open_close_pairs(self, topology):
        """
        Close pairs that nothing holds (R37): no bond, constraint or exclusion
        between them, and no angle term spanning them.
        """
        spanned = [
            {t.beads[0], t.beads[2]} for t in topology.terms if t.kind == "angle"
        ]
        return [
            c
            for c in self._items
            if "close_pair" in c.tags
            and topology.find(c.beads) is None
            and not topology.is_excluded(*c.beads)
            and set(c.beads) not in spanned
        ]

    def obtuse_triangles(self, topology):
        """Constraint triangles with an angle > 150°, by that angle (R12)."""
        return [
            c
            for c in self._items
            if c.kind == "angle"
            and c.aa["mean"] > OBTUSE_TRIANGLE
            and topology.is_constraint_triangle(c.beads)
        ]

    def _is_free(self, candidate, topology):
        """Whether a term could still go there: none yet, and not fixed already."""
        beads = candidate.beads
        return (
            topology.find(beads) is None
            and not topology.is_inside_unit(beads)
            and not (len(beads) == 3 and topology.is_constraint_triangle(beads))
        )
