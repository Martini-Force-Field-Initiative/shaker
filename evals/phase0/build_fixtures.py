"""Freeze Phase 0 fixtures (one JSON per test molecule) from AA references and existing 200 ns CG runs.

Usage: python build_fixtures.py [--later] [MOL ...]      (default: 1MNA GPC TPP)

--later replaces only the `later` snapshot of an existing fixture and keeps the rest frozen.

Run data come from /local/pcardona/shaker_agent_work/pe (built with shipped MDPs, 200 ns each):
- iteration 1 snapshot: bonds-only topology (all neighbour pairs, estimator kinds) and its CG run;
- later-iteration snapshot (since 2026-12-18): the reference's term list built by `shaker/agent` on top of
  the iteration-1 bonds, so values and angle types come from `apply_step` and only terms the policy accepts
  are in (TPP loses D07, a proper on a flat torsion), and its CG run. Built by
  `shaker_agent_work/phase2/later/build_later.py` into `<mol>/agent_later/`.
"""

import json
import os
import re
import sys
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
warnings.filterwarnings("ignore")

import MDAnalysis as mda
import numpy as np

import shaker
from shaker.agent import Candidates
from shaker.helper import _BINS_DIST
from shaker.overlap import (
    _compute_overlap_matrix,
    _measure_intra_bead_distances,
)
from shaker.plot import _hist_stats, compare_bonded, describe_distribution

shaker.set_options(show=False, progress=False, verbose=False)
PE = Path("/local/pcardona/shaker_agent_work/pe")
OUT = Path(__file__).parent / "fixtures"
RES = "LIG"
CATS = ("distances", "angles", "dihedrals")

SOURCES = {
    "1MNA": {
        "base": PE / "1MNA",
        "iter1": "runs/bonds_only",
        "later": "runs/agent_later",
        "later_footer": "agent_later/initial_CG.itp",
    },
    "GPC": {
        "base": PE / "GPC",
        "iter1": "runs/bonds_only",
        "later": "runs/agent_later",
        "later_footer": "agent_later/initial_CG.itp",
    },
    "TPP": {
        "base": PE / "TPP",
        "iter1": "runs/bonds_only",
        "later": "runs/agent_later",
        "later_footer": "agent_later/initial_CG.itp",
    },
}


# Tags the fixtures keep apart from Shaker's hints; the agent's candidates give them (shaker/agent/tags.py).
TAGS = {
    "distances": (),
    "angles": ("stiff_enough",),
    "dihedrals": ("flat", "sharp", "borderline", "stiff_enough"),
}


def support(bins, hist):
    """Lowest/highest populated bin and the 1st/99th percentiles of a density histogram."""
    x, h = np.asarray(bins, float), np.nan_to_num(np.asarray(hist, float))
    nz = np.nonzero(h)[0]
    cdf = np.cumsum(h) / h.sum()

    def pick(q):
        return float(x[min(np.searchsorted(cdf, q), len(x) - 1)])

    return {
        "min": float(x[nz[0]]),
        "max": float(x[nz[-1]]),
        "p01": pick(0.01),
        "p99": pick(0.99),
    }


def describe(meas, cat, i, candidate):
    bins, hist = meas[cat]["bins"], meas[cat]["hist"][i]
    mean, sd = _hist_stats(bins, hist, periodic=cat == "dihedrals")
    rec = {"mean": round(mean, 2), "sd": round(sd, 2)}
    rec.update({k: round(v, 2) for k, v in support(bins, hist).items()})
    # Shaker: multimodal / flat / planar / near-linear
    shape = describe_distribution(bins, hist, cat[:-1])
    rec["hints"] = shape["flags"]
    tags = [t for t in candidate.tags if t in TAGS[cat]]
    rec["tags"] = sorted(tags, key=TAGS[cat].index)
    if cat == "dihedrals":
        rec["peaks"] = [[round(p["position"]), round(p["sd"])] for p in shape["peaks"]]
    if cat == "angles":
        rec["reaches_140"] = "reaches_140" in candidate.tags
    return rec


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


def run_snapshot(run_dir, footer_text, order, u_aa, A, tgts):
    u = mda.Universe(f"{run_dir}/pbc.pdb", f"{run_dir}/pbc.xtc")
    C = shaker.measure_bonded_terms(u, RES, *tgts)
    comp = {}
    for t in compare_bonded(A, C):
        comp[t["term"]] = {
            k: (round(v, 3) if isinstance(v, float) else v)
            for k, v in t.items()
            if k in ("mean", "sd", "delta", "oc", "w", "mean_off")
        }
        comp[t["term"]]["status"] = {"✓": "good", "⚠": "warn", "✗": "bad"}[t["status"]]
    oc = _compute_overlap_matrix(
        _measure_intra_bead_distances(u_aa, RES, bins_dist=_BINS_DIST),
        _measure_intra_bead_distances(u, RES, bins_dist=_BINS_DIST),
    )
    M = np.asarray(oc["matrix"], float)
    per_bead = {
        b: round(float(np.nanmean(np.delete(M[i], i))), 3)
        for i, b in enumerate(oc["bead_names"])
    }
    pairs = sorted(zip(oc["pairs"], oc["overlaps"]), key=lambda p: p[1])
    with open(f"{run_dir}/runSim.status") as fh:
        status = [l.rstrip() for l in fh]
    crash = sorted(p.name for p in Path(run_dir).glob("step*.pdb")) + sorted(
        p.name for p in Path(run_dir).glob("crash*")
    )
    return {
        "run_dir": str(run_dir),
        "frames": len(u.trajectory),
        "topology": parse_estimator(footer_text, order),
        "comparison": comp,
        "overlap": {
            "mean_oc": round(float(np.nanmean(oc["overlaps"])), 3),
            "per_bead": per_bead,
            "worst_pairs": [
                {"pair": "-".join(p), "oc": round(float(v), 3)} for p, v in pairs[:5]
            ],
        },
        "run_status": status,
        "stages_completed": all(l.endswith("✓") for l in status[1:])
        and status[0].startswith("runSim · done"),
        "crash_files": crash,
    }


def sasa_of(run_dir, mp, name):
    """Mean SASA (nm^2) of a CG run, computed once into <run_dir>/SASA_fixture."""
    d = Path(run_dir) / "SASA_fixture"
    xvg = d / "SASA" / name / "SASA.xvg"
    if not xvg.exists():
        d.mkdir(exist_ok=True)
        cwd = os.getcwd()
        os.chdir(d)
        shaker.run_SASA(
            name,
            f"{run_dir}/pbc.pdb",
            f"{run_dir}/pbc.xtc",
            RES,
            isCG=True,
            mapping=mp,
            dir_out=".",
        )
        os.chdir(cwd)
    items = shaker.plot_sasa_dir(root=str(d / "SASA"), outfile=None)[2]
    return {k: v for k, v, _ in items}[name]


def build(mol, later_only=False):
    src = SOURCES[mol]
    base = src["base"]
    with open(base / "mapping.json") as fh:
        mp = json.load(fh)
    order = list(mp[RES])
    pdb = base / f"{mol}_AA.pdb"
    survey = shaker.bead_neighbours(pdb, mp, RES, verbose=False)
    nb, rings = survey["neighbours"], survey["rings"]
    prov = {  # linker atoms sorted by name, as in the frozen fixtures
        l["beads"]: {"kinds": l["kinds"], "linker_atoms": sorted(l["linker_atoms"])}
        for l in survey["links"]
    }
    pairs = [(a, b) for i, a in enumerate(order) for b in order[i + 1 :]]
    angles, diheds = survey["angles"], survey["dihedrals"]
    u_aa = mda.Universe(str(base / "cg_mapped.gro"), str(base / "cg_mapped.xtc"))
    tgts = (pairs, angles, diheds)
    A = shaker.measure_bonded_terms(u_aa, RES, *tgts)
    found = Candidates(survey, A)

    neigh = [p for p in pairs if p in prov]
    est = parse_estimator(
        shaker.bonded_estimator(
            u_aa, RES, dist_tgts=neigh, ang_tgts=angles, use_indices=True, outfile=None
        ),
        order,
    )
    est_by = {"-".join(r["beads"]): r for r in est}

    cand = {"pairs": [], "angles": [], "dihedrals": []}
    for i, p in enumerate(pairs):
        rec = {
            "id": f"P{i + 1:02d}",
            "beads": list(p),
            "aa": describe(A, "distances", i, found.find(p)),
            "neighbours": p in prov,
        }
        if p in prov:
            rec["link"] = prov[p]
            e = est_by.get("-".join(p))
            rec["estimate"] = {
                k: e.get(k) for k in ("kind", "ref", "k", "k_estimated", "note")
            }
        else:
            rec["close_pair"] = "close_pair" in found.find(p).tags
        cand["pairs"].append(rec)
    for i, t in enumerate(angles):
        rec = {
            "id": f"A{i + 1:02d}",
            "beads": list(t),
            "aa": describe(A, "angles", i, found.find(t)),
            "outer_pair_is_neighbour": (t[0], t[2]) in prov or (t[2], t[0]) in prov,
        }
        e = est_by.get("-".join(t))
        rec["estimate"] = (
            {k: e.get(k) for k in ("ref", "k", "capped_from", "note")} if e else None
        )
        cand["angles"].append(rec)
    for i, t in enumerate(diheds):
        cand["dihedrals"].append(
            {
                "id": f"D{i + 1:02d}",
                "beads": list(t),
                "aa": describe(A, "dihedrals", i, found.find(t)),
            }
        )

    sasa_items = {
        k: v
        for k, v, _ in shaker.plot_sasa_dir(root=str(base / "SASA"), outfile=None)[2]
    }
    sasa_aa, sasa_mapped = sasa_items["AA"], sasa_items["CG_Mapped"]

    def snap(rel, footer):
        run_dir = Path(rel) if Path(rel).is_absolute() else base / rel
        footer_path = Path(footer) if Path(footer).is_absolute() else base / footer
        s = run_snapshot(run_dir, footer_path.read_text(), order, u_aa, A, tgts)
        sv = sasa_of(run_dir, mp, "CG_run")
        s["sasa"] = {"nm2": round(sv, 3), "pct_of_aa": round(100 * sv / sasa_aa, 1)}
        return s

    if later_only:
        fx = json.loads((OUT / f"{mol}.json").read_text())
        fx["later"] = snap(src["later"], src["later_footer"])
        (OUT / f"{mol}.json").write_text(json.dumps(fx, indent=1))
        print(
            f"{mol}: later snapshot replaced; meanOC {fx['later']['overlap']['mean_oc']}"
        )
        return
    fx = {
        "molecule": mol,
        "resname": RES,
        "beads": [
            {
                "name": b,
                "type": v["type"],
                "charge": v["charge"],
                "n_atoms": len(v["atoms"]),
            }
            for b, v in mp[RES].items()
        ],
        "survey": {"neighbours": nb, "rings": rings},
        "sasa": {
            "aa_nm2": round(sasa_aa, 3),
            "mapped_nm2": round(sasa_mapped, 3),
            "mapped_pct_of_aa": round(100 * sasa_mapped / sasa_aa, 1),
        },
        "candidates": cand,
        "iteration1": snap(src["iter1"], "footer_bonds.txt"),
        "later": snap(src["later"], src["later_footer"]),
        "aa_frames": len(u_aa.trajectory),
    }
    OUT.mkdir(exist_ok=True)
    (OUT / f"{mol}.json").write_text(json.dumps(fx, indent=1))
    print(
        f"{mol}: {len(order)} beads, {len(neigh)} neighbour pairs, {len(angles)} angles, {len(diheds)} dihedrals, "
        f"rings {rings}; iter1 meanOC {fx['iteration1']['overlap']['mean_oc']}, later {fx['later']['overlap']['mean_oc']}"
    )


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if a != "--later"]
    for m in args or list(SOURCES):
        build(m, later_only="--later" in sys.argv)
