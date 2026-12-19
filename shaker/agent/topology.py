"""
The CG topology of one molecule, as data.

The agent edits a `Topology`, never an itp file: the itp is written from it
for every iteration, so the file that is simulated always matches the data.
Every term records when, by which rule and why it was added or changed.

This module only refuses what can't be written as a valid itp (unknown beads,
two terms on the same beads, a missing value). Whether a term is allowed by
the Martini rules is decided elsewhere.
"""

import json
import math
import textwrap
from dataclasses import asdict, dataclass, field
from itertools import combinations
from pathlib import Path

from ..estimator import _format_terms
from ..itp import write_initial_CGitp

# Beads and GROMACS function types of each kind of term. These are the only
# ones the itp writer knows; there are no tabulated potentials on purpose.
_KINDS = {
    "bond": (2, {1}),
    "constraint": (2, {1}),
    "angle": (3, {1, 10}),
    "proper": (4, {9}),
    "improper": (4, {2}),
}

# Parameters of each kind of virtual site: (section, function type) → number,
# None meaning one weight per frame bead.
_SITES = {
    ("virtual_sitesn", 3): None,
    ("virtual_sites3", 1): 2,
    ("virtual_sites3", 4): 3,
}


def _same(a, b):
    """Whether two bead tuples are the same term (i-j-k is k-j-i)."""
    return tuple(a) in (tuple(b), tuple(b)[::-1])


def runs_through(dihedral, angle):
    """Whether the angle is one of the dihedral's two, in either direction."""
    return any(_same(dihedral[i : i + 3], angle) for i in (0, 1))


@dataclass
class Change:
    """When, by which rule (a row of plans/rule-classification.md) and why."""

    iteration: int
    rule: str
    reason: str = ""

    def comment(self):
        """
        The change as an itp comment, on one line. Long reasons are cut there
        because GROMACS limits the line length; `reason` keeps the full text.
        """
        reason = textwrap.shorten(self.reason, 150, placeholder=" ...")
        return f"[iteration {self.iteration}, {self.rule}{reason and ': '}{reason}]"


@dataclass
class Term:
    """
    One bonded term. The fields up to `fourier` are a record of
    `bonded_estimator(..., as_terms=True)` (units: nm, degrees, kJ/mol), so
    `Term(**record)` works. `changes` starts with the change that added it.
    """

    kind: str
    beads: tuple
    funct: int
    ref: float | None = None
    ref_estimated: float | None = None
    k: float | None = None
    k_estimated: float | None = None
    capped_from: float | None = None
    notes: list = field(default_factory=list)
    fourier: list | None = None
    changes: list[Change] = field(default_factory=list)

    def __post_init__(self):
        self.beads = tuple(self.beads)
        name = f"{self.kind} {'-'.join(self.beads)}"
        if self.kind not in _KINDS:
            raise ValueError(f"Unknown term kind {self.kind!r}")
        n_beads, functs = _KINDS[self.kind]
        if len(self.beads) != n_beads or len(set(self.beads)) != n_beads:
            raise ValueError(f"{name}: needs {n_beads} different beads")
        if self.funct not in functs:
            raise ValueError(f"{name}: function type {self.funct} isn't supported")
        if self.kind == "proper":
            values = [f[x] for f in self.fourier or [] for x in ("phase", "k", "mult")]
        else:
            values = [self.ref] if self.kind == "constraint" else [self.ref, self.k]
        if not values or not all(v is not None and math.isfinite(v) for v in values):
            raise ValueError(f"{name}: missing or non-finite parameters {values}")


@dataclass
class Site:
    """
    A virtual site: `bead` is placed from its `frame` beads. `params` are the
    weights, one per frame bead (`virtual_sitesn`), or a, b and, for function
    type 4, c (`virtual_sites3`).
    """

    bead: str
    section: str
    funct: int
    frame: list
    params: list

    def __post_init__(self):
        if (self.section, self.funct) not in _SITES:
            raise ValueError(
                f"Site {self.bead}: [ {self.section} ] with function type "
                f"{self.funct} isn't supported"
            )
        if self.bead in self.frame or len(set(self.frame)) != len(self.frame):
            raise ValueError(f"Site {self.bead}: invalid frame {self.frame}")
        if self.section == "virtual_sites3" and len(self.frame) != 3:
            raise ValueError(f"Site {self.bead}: needs 3 frame beads")
        expected = _SITES[self.section, self.funct] or len(self.frame)
        if len(self.params) != expected or not all(map(math.isfinite, self.params)):
            raise ValueError(f"Site {self.bead}: needs {expected} finite parameters")


@dataclass
class Exclusion:
    """A pair of beads without non-bonded interactions."""

    beads: tuple
    changes: list[Change] = field(default_factory=list)

    def __post_init__(self):
        self.beads = tuple(self.beads)
        if len(self.beads) != 2 or self.beads[0] == self.beads[1]:
            raise ValueError(f"An exclusion needs 2 different beads, not {self.beads}")


@dataclass
class Topology:
    """
    Beads, bonded terms, virtual sites and exclusions of one molecule.

    beads : ``{name: {"type", "charge", "mass"}}`` in mapping order, which is
        the itp's numbering. "mass" only where it isn't the bead type's own.
    units : rigid units built with virtual sites, one dict each with at least
        "beads", "frame" and "sites" (bead names).
    """

    resname: str
    beads: dict
    terms: list[Term] = field(default_factory=list)
    sites: list[Site] = field(default_factory=list)
    exclusions: list[Exclusion] = field(default_factory=list)
    units: list[dict] = field(default_factory=list)

    @classmethod
    def from_mapping(cls, mapping, resname):
        """An empty topology with the beads of ``mapping[resname]``."""
        if resname not in mapping:
            raise ValueError(f"No mapping found for resname '{resname}'")
        keep = ("type", "charge", "mass")
        beads = {
            name: {key: bead[key] for key in keep if key in bead}
            for name, bead in mapping[resname].items()
        }
        return cls(resname, beads)

    @property
    def index(self):
        """``{bead: number in the itp}``, from 1."""
        return {name: i for i, name in enumerate(self.beads, 1)}

    def find(self, beads):
        """The term on these beads, in either direction, or None."""
        return next((t for t in self.terms if _same(t.beads, beads)), None)

    def dihedrals_through(self, angle):
        """The proper and improper terms that run through these three beads."""
        return [
            t for t in self.terms if len(t.beads) == 4 and runs_through(t.beads, angle)
        ]

    def is_excluded(self, a, b):
        """Whether the pair has an explicit exclusion."""
        return any(_same(e.beads, (a, b)) for e in self.exclusions)

    def is_constraint_triangle(self, beads):
        """Whether the three beads are held by three constraints."""
        sides = [self.find(pair) for pair in combinations(beads, 2)]
        return all(t is not None and t.kind == "constraint" for t in sides)

    def is_inside_unit(self, beads):
        """Whether all the beads belong to one rigid unit built with virtual sites."""
        return any(set(beads) <= set(unit["beads"]) for unit in self.units)

    def add(self, item):
        """Add a `Term`, `Site` or `Exclusion`; each only once."""
        if isinstance(item, Term):
            used, items = item.beads, self.terms
            taken = self.find(item.beads)
        elif isinstance(item, Site):
            used, items = (item.bead, *item.frame), self.sites
            taken = any(s.bead == item.bead for s in self.sites)
        elif isinstance(item, Exclusion):
            used, items = item.beads, self.exclusions
            taken = self.is_excluded(*item.beads)
        else:
            raise TypeError(f"Can't add a {type(item).__name__} to a topology")
        if unknown := [b for b in used if b not in self.beads]:
            raise ValueError(f"Beads not in the mapping: {', '.join(unknown)}")
        if taken:
            raise ValueError(
                f"{'-'.join(used)}: there is already a {type(item).__name__.lower()}"
            )
        items.append(item)

    def remove(self, beads):
        """Take out the term on these beads and return it."""
        term = self.find(beads)
        if term is None:
            raise ValueError(f"No term on {'-'.join(beads)}")
        self.terms.remove(term)
        return term

    def write(self, path):
        """
        Write the itp, overwriting `path`. The comment on each term's line
        gives its beads, the estimator's notes and every change made to it.
        """
        lines = []
        if self.terms:
            terms = [
                asdict(t) | {"notes": [*t.notes, *(c.comment() for c in t.changes)]}
                for t in self.terms
            ]
            lines.append(_format_terms(terms, self.index, use_indices=True))
        write_initial_CGitp(
            self.resname,
            {self.resname: self.beads},
            path,
            footer=lines + self._site_lines() + self._exclusion_lines(),
        )

    def _site_lines(self):
        index, lines = self.index, []
        for section in ("virtual_sites3", "virtual_sitesn"):
            sites = [s for s in self.sites if s.section == section]
            if not sites:
                continue
            columns = "funct  (bead  weight) ..."
            if section == "virtual_sites3":
                columns = "i   j   k   funct   a   b   (c)"
            lines += [f"[ {section} ]", f"; site  {columns}"]
            for s in sites:
                frame = [str(index[b]) for b in s.frame]
                values = [f"{p:.5f}" for p in s.params]
                if section == "virtual_sitesn":
                    parts = [s.funct, *(f"{b} {w}" for b, w in zip(frame, values))]
                else:
                    parts = [*frame, s.funct, *values]
                line = "   ".join(str(p) for p in parts)
                lines.append(f"{index[s.bead]:4d}   {line} ; {s.bead}")
            lines.append("")
        return lines

    def _exclusion_lines(self):
        if not self.exclusions:
            return []
        # One line per first bead, and per reason if its exclusions have several.
        index, excluded = self.index, {}
        for e in self.exclusions:
            i, j = sorted(index[b] for b in e.beads)
            comment = ", ".join(c.comment() for c in e.changes)
            excluded.setdefault((i, comment), []).append(j)
        rows = [
            f"{i:4d}   "
            + "  ".join(map(str, sorted(js)))
            + (comment and " ; ")
            + comment
            for (i, comment), js in sorted(excluded.items())
        ]
        return ["[ exclusions ]", *rows, ""]

    def save(self, path):
        """Save everything as JSON (see `load`)."""
        Path(path).write_text(json.dumps(self.to_dict(), indent=1), encoding="utf-8")

    @classmethod
    def load(cls, path):
        """The topology that `save` wrote."""
        return cls.from_dict(json.loads(Path(path).read_text(encoding="utf-8")))

    def to_dict(self):
        """Everything, as plain data for JSON (see `from_dict`)."""
        return asdict(self)

    @classmethod
    def from_dict(cls, data):
        """The topology that `to_dict` gave."""

        def build(kind, record):
            record = dict(record)
            changes = [Change(**c) for c in record.pop("changes")]
            return kind(**record, changes=changes)

        return cls(
            resname=data["resname"],
            beads=data["beads"],
            terms=[build(Term, t) for t in data["terms"]],
            sites=[Site(**s) for s in data["sites"]],
            exclusions=[build(Exclusion, e) for e in data["exclusions"]],
            units=data["units"],
        )
