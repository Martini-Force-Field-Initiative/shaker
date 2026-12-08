"""What Phase 0 needs that Shaker doesn't return yet. Everything else comes from Shaker itself.

Temporary: each item names where it moves.
- link_provenance        -> Shaker Phase 1, S1 (`survey_beads`); `bead_neighbours` computes it and discards it
- support / reaches_140  -> Shaker Phase 1, S3 (`describe_distribution`); estimator has the 140 deg test inline
- parse_estimator        -> Shaker Phase 1, S4 (estimator term records instead of itp text)
- thresholds, extra_tags -> policy engine, Phase 2 (values from plans/rule-classification.md)
"""

import re
import warnings

import MDAnalysis as mda
import numpy as np

# Review thresholds not present in Shaker (plans/rule-classification.md, Q-answers).
TYPE10_ANGLE = 140.0  # R16, Q1/Q4
TYPE10_FRACTION = 0.01  # R16, Q4 (M18)
OBVIOUS_SD = 15.0  # S07
STIFF_ANGLE_SD, STIFF_DIHEDRAL_SD = 25.0, 40.0  # S08, Q12
SHARP_DIHEDRAL_SD, FLAT_DIHEDRAL_SD = 40.0, 60.0  # R24, Q9
CLOSE_PAIR_A = 5.5  # S04, Q11
REPRODUCED_OC = 0.80  # S06


def link_provenance(structure, mapping, resname, neighbours):
    """For each neighbour pair from `shaker.bead_neighbours`: how the two beads are linked.

    Returns {(a, b): {"kinds": [...], "linker_atoms": [...]}} with kinds from
    "shared_atom", "direct" (an AA bond between atoms of the two beads) and
    "via_unmapped" (a path through atoms in no bead). Same walk as bead_neighbours.
    """
    beads = mapping[resname]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        u = mda.Universe(str(structure))
        atoms = u.select_atoms(f"resname {resname}").residues[0].atoms
        atoms.guess_bonds()
    names = list(atoms.names)
    owner = [{b for b, info in beads.items() if n in info["atoms"]} for n in names]
    local = {a.index: k for k, a in enumerate(atoms)}
    bonded = [set() for _ in names]
    for i, j in atoms.bonds.indices:
        if i in local and j in local:
            bonded[local[i]].add(local[j])
            bonded[local[j]].add(local[i])
    out = {}

    def add(a, b, kind, linkers=()):
        key = tuple(sorted((a, b), key=list(beads).index))
        rec = out.setdefault(key, {"kinds": set(), "linker_atoms": set()})
        rec["kinds"].add(kind)
        rec["linker_atoms"].update(linkers)

    for k, own in enumerate(owner):
        for a in own:
            for b in own - {a}:
                add(a, b, "shared_atom", [names[k]])
        if not own:
            continue
        for n in bonded[k]:  # direct bonds
            for a in own:
                for b in owner[n] - {a}:
                    add(a, b, "direct")
        stack, seen, path = [n for n in bonded[k] if not owner[n]], {k}, set()
        seen.update(stack)
        path.update(stack)
        while stack:  # walk through unmapped atoms
            for n in bonded[stack.pop()] - seen:
                seen.add(n)
                if owner[n]:
                    for a in own:
                        for b in owner[n] - {a}:
                            add(a, b, "via_unmapped", [names[p] for p in path])
                else:
                    stack.append(n)
                    path.add(n)
    pairs = {
        tuple(sorted((a, b), key=list(beads).index))
        for a in neighbours
        for b in neighbours[a]
    }
    assert set(out) == pairs, (
        f"provenance pairs differ from bead_neighbours: {set(out) ^ pairs}"
    )
    return {
        k: {"kinds": sorted(v["kinds"]), "linker_atoms": sorted(v["linker_atoms"])}
        for k, v in out.items()
    }


def support(bins, hist):
    """Lowest/highest populated bin and the 1st/99th percentiles of a density histogram."""
    x, h = np.asarray(bins, float), np.nan_to_num(np.asarray(hist, float))
    nz = np.nonzero(h)[0]
    cdf = np.cumsum(h) / h.sum()
    pick = lambda q: float(x[min(np.searchsorted(cdf, q), len(x) - 1)])
    return {
        "min": float(x[nz[0]]),
        "max": float(x[nz[-1]]),
        "p01": pick(0.01),
        "p99": pick(0.99),
    }


def reaches_140(bins, hist):
    """Same test as the estimator's type-10 rule (M18): at least 1 % of the distribution at >= 140 deg.
    (Was "any population" until 2026-12-07; the frozen fixtures give the same answer under both rules.)"""
    x, h = np.asarray(bins, float), np.nan_to_num(np.asarray(hist, float))
    return bool(h[x >= TYPE10_ANGLE].sum() / h.sum() >= TYPE10_FRACTION)


def extra_tags(cat, sd):
    """Tags from the review that Shaker's report hints (describe_distribution flags) don't produce."""
    tags = []
    if cat == "angles" and sd <= STIFF_ANGLE_SD:
        tags.append("stiff_enough")
    if cat == "dihedrals":
        tags.append(
            "sharp"
            if sd < SHARP_DIHEDRAL_SD
            else "flat"
            if sd > FLAT_DIHEDRAL_SD
            else "borderline"
        )
        if sd <= STIFF_DIHEDRAL_SD:
            tags.append("stiff_enough")
    return tags


_LINE = re.compile(
    r"^\s*(\d+(?:\s+\d+)+)\s+(-?\d+(?:\.\d+)?(?:\s+-?\d+(?:\.\d+)?)*)\s*;\s*(.*)$"
)


def parse_estimator(text, bead_order):
    """Term records from `bonded_estimator` itp text: kind, beads, funct, values, k, capped_from, notes."""
    out, sec = [], None
    width = {"bonds": 2, "constraints": 2, "angles": 3, "dihedrals": 4}
    for raw in text.splitlines():
        m = re.match(r"\s*\[\s*(\w+)\s*\]", raw)
        if m:
            sec = m.group(1)
            continue
        if sec not in width or raw.strip().startswith(";") or not raw.strip():
            continue
        f = raw.split(";")[0].split()
        n = width[sec]
        idx, funct, vals = (
            [int(v) for v in f[:n]],
            int(f[n]),
            [float(v) for v in f[n + 1 :]],
        )
        note = raw.split(";", 1)[1].strip() if ";" in raw else ""
        rec = {
            "kind": sec[:-1],
            "beads": [bead_order[i - 1] for i in idx],
            "funct": funct,
            "values": vals,
            "note": note,
        }
        if sec in ("bonds", "angles"):
            rec["ref"], rec["k"] = vals[0], vals[1]
        if sec == "constraints":
            rec["ref"] = vals[0]
            km = re.search(r"k=([\d.]+)", note)
            rec["k_estimated"] = float(km.group(1)) if km else None
        cm = re.search(r"capped from k=([\d.]+)", note)
        rec["capped_from"] = float(cm.group(1)) if cm else None
        out.append(rec)
    return out
