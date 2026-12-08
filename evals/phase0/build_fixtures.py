"""Freeze Phase 0 fixtures (one JSON per test molecule) from AA references and existing 200 ns CG runs.

Usage: python build_fixtures.py [MOL ...]      (default: 1MNA GPC TPP)

Run data come from /local/pcardona/shaker_agent_work/pe (built with shipped MDPs, 200 ns each):
- iteration 1 snapshot: bonds-only topology (all neighbour pairs, estimator kinds) and its CG run;
- later-iteration snapshot: estimator topology for the reference's term list and its CG run
  (TPP: TPP_v2, estimator with the "any population >= 140 deg" type-10 rule).
"""

import json
import os
import sys
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
warnings.filterwarnings("ignore")

import MDAnalysis as mda
import numpy as np

import shaker
from shaker.helper import _BINS_DIST
from shaker.mapper import _bead_rings
from shaker.overlap import (
    _compute_overlap_matrix,
    _measure_intra_bead_distances,
)
from shaker.plot import _bonded_summary, _hist_stats, describe_distribution

sys.path.insert(0, str(Path(__file__).parent))
import extras

shaker.set_options(show=False, progress=False, verbose=False)
PE = Path("/local/pcardona/shaker_agent_work/pe")
OUT = Path(__file__).parent / "fixtures"
RES = "LIG"
CATS = ("distances", "angles", "dihedrals")

SOURCES = {
    "1MNA": {
        "base": PE / "1MNA",
        "iter1": "runs/bonds_only",
        "later": "runs/est_full",
        "later_footer": "footer_full.txt",
    },
    "GPC": {
        "base": PE / "GPC",
        "iter1": "runs/bonds_only",
        "later": "runs/est_full",
        "later_footer": "footer_full.txt",
    },
    "TPP": {
        "base": PE / "TPP",
        "iter1": "runs/bonds_only",
        "later": str(PE / "TPP_v2/runs/cpu_r1"),
        "later_footer": str(PE / "TPP_v2/footer_full.txt"),
    },
}


def candidates(order, nb):
    """All bead pairs; chain angle paths a-b-c; chain dihedral paths a-b-c-d (each listed once)."""
    rank = {b: i for i, b in enumerate(order)}
    pairs = [(a, b) for i, a in enumerate(order) for b in order[i + 1 :]]
    angles = sorted(
        {
            (a, b, c) if rank[a] < rank[c] else (c, b, a)
            for b in order
            for a in nb[b]
            for c in nb[b]
            if a != c
        },
        key=lambda t: [rank[x] for x in t],
    )
    diheds = set()
    for b in order:
        for c in nb[b]:
            for a in nb[b]:
                for d in nb[c]:
                    if len({a, b, c, d}) == 4:
                        t = (a, b, c, d)
                        diheds.add(t if rank[a] < rank[d] else t[::-1])
    return pairs, angles, sorted(diheds, key=lambda t: [rank[x] for x in t])


def describe(meas, cat, i):
    bins, hist = meas[cat]["bins"], meas[cat]["hist"][i]
    mean, sd = _hist_stats(bins, hist, periodic=cat == "dihedrals")
    rec = {"mean": round(mean, 2), "sd": round(sd, 2)}
    rec.update({k: round(v, 2) for k, v in extras.support(bins, hist).items()})
    # Shaker: multimodal / flat / planar / near-linear
    rec["hints"] = describe_distribution(bins, hist, cat[:-1])["flags"]
    rec["tags"] = extras.extra_tags(cat, sd)
    if cat == "angles":
        rec["reaches_140"] = extras.reaches_140(bins, hist)
    return rec


def run_snapshot(run_dir, footer_text, order, u_aa, A, tgts):
    u = mda.Universe(f"{run_dir}/pbc.pdb", f"{run_dir}/pbc.xtc")
    C = shaker.measure_bonded_terms(u, RES, *tgts)
    comp = {}
    for t in _bonded_summary(A, C):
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
        "topology": extras.parse_estimator(footer_text, order),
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


def build(mol):
    src = SOURCES[mol]
    base = src["base"]
    with open(base / "mapping.json") as fh:
        mp = json.load(fh)
    order = list(mp[RES])
    pdb = base / f"{mol}_AA.pdb"
    nb = shaker.bead_neighbours(pdb, mp, RES, verbose=False)
    prov = extras.link_provenance(pdb, mp, RES, nb)
    rings = _bead_rings(nb)
    pairs, angles, diheds = candidates(order, nb)
    u_aa = mda.Universe(str(base / "cg_mapped.gro"), str(base / "cg_mapped.xtc"))
    tgts = (pairs, angles, diheds)
    A = shaker.measure_bonded_terms(u_aa, RES, *tgts)

    neigh = [p for p in pairs if p in prov]
    est = extras.parse_estimator(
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
            "aa": describe(A, "distances", i),
            "neighbours": p in prov,
        }
        if p in prov:
            rec["link"] = prov[p]
            e = est_by.get("-".join(p))
            rec["estimate"] = {
                k: e.get(k) for k in ("kind", "ref", "k", "k_estimated", "note")
            }
        else:
            rec["close_pair"] = rec["aa"]["mean"] < extras.CLOSE_PAIR_A
        cand["pairs"].append(rec)
    for i, t in enumerate(angles):
        rec = {
            "id": f"A{i + 1:02d}",
            "beads": list(t),
            "aa": describe(A, "angles", i),
            "outer_pair_is_neighbour": (t[0], t[2]) in prov or (t[2], t[0]) in prov,
        }
        e = est_by.get("-".join(t))
        rec["estimate"] = (
            {k: e.get(k) for k in ("ref", "k", "capped_from", "note")} if e else None
        )
        cand["angles"].append(rec)
    for i, t in enumerate(diheds):
        cand["dihedrals"].append(
            {"id": f"D{i + 1:02d}", "beads": list(t), "aa": describe(A, "dihedrals", i)}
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
    for m in sys.argv[1:] or list(SOURCES):
        build(m)
