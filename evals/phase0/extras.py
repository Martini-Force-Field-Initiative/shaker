"""What Phase 0 needs that Shaker doesn't return yet. Everything else comes from Shaker itself.

Temporary: each item names where it moves. (link_provenance moved to `shaker.bead_neighbours`, S1.)
- support / reaches_140  -> Shaker Phase 1, S3 (`describe_distribution`); estimator has the 140 deg test inline
- parse_estimator        -> Shaker Phase 1, S4 (estimator term records instead of itp text)
- thresholds, extra_tags -> policy engine, Phase 2 (values from plans/rule-classification.md)
"""

import re

import numpy as np

# Review thresholds not present in Shaker (plans/rule-classification.md, Q-answers).
TYPE10_ANGLE = 140.0  # R16, Q1/Q4
TYPE10_FRACTION = 0.01  # R16, Q4 (M18)
OBVIOUS_SD = 15.0  # S07
STIFF_ANGLE_SD, STIFF_DIHEDRAL_SD = 25.0, 40.0  # S08, Q12
SHARP_DIHEDRAL_SD, FLAT_DIHEDRAL_SD = 40.0, 60.0  # R24, Q9 (per peak, M26)
CLOSE_PAIR_A = 5.5  # S04, Q11
REPRODUCED_OC = 0.80  # S06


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


def widest_peak(shape):
    """Circular sd of a torsion's widest peak (infinite without peaks)."""
    return max((p["sd"] for p in shape["peaks"]), default=np.inf)


def torsion_tag(shape):
    """
    R24: `flat` if the torsion has no clear peak (Shaker's flag), else by its widest peak. The sd of
    the whole torsion can't tell two sharp peaks far apart from a flat torsion (roadmap M26).
    `shape` is a `describe_distribution` result.
    """
    widest = widest_peak(shape)
    if "flat" in shape["flags"] or widest > FLAT_DIHEDRAL_SD:
        return "flat"
    return "sharp" if widest < SHARP_DIHEDRAL_SD else "borderline"


def extra_tags(cat, sd, shape):
    """Tags from the review that Shaker's report hints (describe_distribution flags) don't produce."""
    tags = []
    if cat == "angles" and sd <= STIFF_ANGLE_SD:
        tags.append("stiff_enough")
    if cat == "dihedrals":
        tags.append(torsion_tag(shape))
        if "flat" not in tags and widest_peak(shape) <= STIFF_DIHEDRAL_SD:  # S08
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
