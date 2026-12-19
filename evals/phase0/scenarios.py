"""Phase 0 decision scenarios: digest (what the model sees), output schema, semantic validation, acceptance.

Acceptance comes from the skill rules as classified in plans/rule-classification.md (M5: rules win over
reference topologies), as coded in shaker/agent: tags, the iteration-2 set, the policy, C3 and G1. Reference
itps are never used here.

Decision points (roadmap section 6):
  D1 confirm bonds (iteration 1)       D2 choose angles (iteration 2)
  D3 diagnose + fix (iteration >= 3)   D4 stop / continue (and the mapping gate)
Prompt variants: "tagged" shows code-computed tags (and, for D3, the actions policy allows);
"raw" shows statistics only, so the model has to apply the thresholds itself.

Objections (roadmap M13): the D2 iteration-2 set is binding, but the model may attach objections
({id, code, reason}) to it. The pipeline journals them, code attaches evidence from the next run, and D3
must resolve every open one (acted / dismissed / keep_open). Acting goes through normal actions and the
policy; an objection never overrides a rule. Open objections never block stopping (D4).
"""

import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from shaker.agent import (
    Action,
    Candidates,
    Policy,
    Run,
    Term,
    Topology,
    check_mapping,
    criteria,
    reproduced,
)

FIX = Path(__file__).parent / "fixtures"
PROMPTS = Path(__file__).parent / "prompts"
KINDS = ("pairs", "angles", "dihedrals")
STATUS = {
    "good": "✓",
    "warn": "⚠",
    "bad": "✗",
}  # the fixtures' words for compare_bonded's marks
CLEAN = {"ok": True, "stages": {}}  # every fixture run finished cleanly


def load(mol):
    return json.loads((FIX / f"{mol}.json").read_text())


# ---------------------------------------------------------------- the fixture as the agent sees it
# The rules come from shaker/agent. The digests show the fixture's own records, frozen with it.


def candidates(fx):
    """
    The agent's candidates for the fixture's terms, from the AA histograms frozen next to it
    (`<molecule>.npz`). The `multimodal` hint is the fixture's, from the peak detector of the day it was
    frozen (README), so that the rules see what the digest shows.
    """
    data = np.load(FIX / f"{fx['molecule']}.npz")
    survey, targets = (json.loads(str(data[key])) for key in ("survey", "targets"))
    records = {tuple(c["beads"]): c for kind in KINDS for c in fx["candidates"][kind]}
    aa = {}
    for category, key in (
        ("distances", "dist_tgts"),
        ("angles", "ang_tgts"),
        ("dihedrals", "dihed_tgts"),
    ):
        rows = [i for i, t in enumerate(targets[key]) if tuple(t) in records]
        aa[category] = {
            "targets": [targets[key][i] for i in rows],
            "bins": data[f"bins_{category}"],
            "hist": data[f"aa_{category}"][rows],
        }
    found = Candidates(survey, aa)
    for c in found:
        record = records[c.beads]
        if record["id"] != c.id:
            raise ValueError(f"{c.name}: {c.id} here, {record['id']} in the fixture")
        multimodal = "multimodal" in record["aa"]["hints"]
        c.tags = [t for t in c.tags if t != "multimodal"] + ["multimodal"] * multimodal
    return found


def comparison(fx, snapshot):
    """The snapshot's comparison with AA, as `compare_bonded` records."""
    aa = {
        "-".join(c["beads"]): c["aa"] for kind in KINDS for c in fx["candidates"][kind]
    }
    return [
        {
            "term": name,
            **record,
            "status": STATUS[record["status"]],
            "ref_mean": aa[name]["mean"],
            "ref_sd": aa[name]["sd"],
        }
        for name, record in fx[snapshot]["comparison"].items()
    ]


def topology(fx, snapshot):
    """The snapshot's topology; only the beads without a snapshot."""
    beads = {b["name"]: {"type": b["type"], "charge": b["charge"]} for b in fx["beads"]}
    top = Topology(fx["resname"], beads)
    lines = defaultdict(list)
    for t in fx[snapshot]["topology"] if snapshot else ():
        lines[tuple(t["beads"])].append(t)
    for beads, ts in lines.items():
        t = ts[0]
        if t["kind"] == "dihedral" and t["funct"] != 2:
            fourier = [dict(zip(("phase", "k", "mult"), x["values"])) for x in ts]
            top.add(Term("proper", beads, t["funct"], fourier=fourier))
            continue
        kind = "improper" if t["kind"] == "dihedral" else t["kind"]
        ref, k = t["values"][0], (t["values"][1] if len(t["values"]) > 1 else None)
        extra = {key: t.get(key) for key in ("k_estimated", "capped_from")}
        top.add(Term(kind, beads, t["funct"], ref, k=k, **extra))
    return top


class State:
    """
    One snapshot of one molecule at an iteration: the fixture's records, which the digests show, and the
    same data as the agent's candidates, topology and policy, which judge it.
    """

    def __init__(self, fx, snapshot, iteration):
        self.fx, self.iteration = fx, iteration
        self.snap = fx[snapshot] if snapshot else None
        self.cand = {}
        self.by_beads = {}
        for kind in KINDS:
            for c in fx["candidates"][kind]:
                c = dict(c, kind=kind[:-1] if kind != "pairs" else "pair")
                self.cand[c["id"]] = c
                self.by_beads[tuple(c["beads"])] = c["id"]
                self.by_beads[tuple(c["beads"][::-1])] = c["id"]
        self.found = candidates(fx)
        self.topology = topology(fx, snapshot)
        self.top = {}  # candidate id -> the fixture's line of its term
        for t in self.snap["topology"] if self.snap else ():
            self.top[self.by_beads[tuple(t["beads"])]] = t
        self.neigh = {
            tuple(c["beads"]) for c in fx["candidates"]["pairs"] if c["neighbours"]
        }
        runs = []
        if snapshot:
            first = topology(fx, "iteration1")
            runs = [Run(first, comparison(fx, "iteration1"), CLEAN)]
            if snapshot != "iteration1":
                last = Run(self.topology, comparison(fx, snapshot), CLEAN)
                runs += [last] * (iteration - 2)
        start = topology(fx, None)
        self.policy = Policy(self.found, start, runs)
        self.records = {r["term"]: r for r in runs[-1].comparison} if runs else {}
        c3 = (
            next(c for c in criteria(self.found, runs) if c.id == "C3")
            if runs
            else None
        )
        self.failing_ids = {
            self.by_beads[tuple(name.split("-"))]
            for name in (c3.terms if c3 is not None and c3.status == "fail" else ())
        }

    def pair_id(self, a, b):
        return self.by_beads[(a, b)]

    def comp(self, cid):
        if not self.snap:
            return None
        return self.snap["comparison"].get("-".join(self.cand[cid]["beads"]))

    def in_constraint_triangle(self, aid):
        return self.topology.is_constraint_triangle(self.cand[aid]["beads"])

    def multimodal(self, cid):
        return "multimodal" in self.cand[cid]["aa"]["hints"]

    def failing(self, cid):
        """C3 fails on it (criteria.py)."""
        return cid in self.failing_ids

    def reproduced(self, cid):
        record = self.records.get("-".join(self.cand[cid]["beads"]))
        return record is not None and reproduced(record)

    def spanning_angles(self, pid):
        return [self.by_beads[b] for b in self.found.alternatives(self.found[pid])]

    def same_dof(self, x, y):
        return self.found.same_dof(self.found[x], self.found[y])

    def close_pairs(self):
        return [
            i
            for i, c in self.cand.items()
            if c["kind"] == "pair" and c.get("close_pair")
        ]

    def check(self, actions):
        """The policy's verdict on a list of answer actions; `no_change` is no action."""
        return self.policy.check(
            [
                Action(a["action"], a.get("target"), a.get("reason", ""))
                for a in actions
                if a["action"] != "no_change"
            ]
        )

    def dihedrals_through(self, aid):
        beads = self.cand[aid]["beads"]
        return [self.by_beads[t.beads] for t in self.topology.dihedrals_through(beads)]


def fmt_pm(m, s, nd=2):
    return f"{m:.{nd}f} ± {s:.{nd}f}"


def bead_table(fx):
    rows = ["| bead | type | charge | atoms |", "|---|---|---|---|"]
    rows += [
        f"| {b['name']} | {b['type']} | {b['charge']:g} | {b['n_atoms']} |"
        for b in fx["beads"]
    ]
    return "\n".join(rows)


def topology_table(st):
    rows = [
        "| id | term | beads | function | reference | k |",
        "|---|---|---|---|---|---|",
    ]
    for cid, t in st.top.items():
        ref = t.get("ref")
        k = t.get("k")
        extra = f" (capped from {t['capped_from']:g})" if t.get("capped_from") else ""
        if t["kind"] == "dihedral":
            ref, k = (
                (t["values"][0], t["values"][1])
                if t["funct"] == 2
                else ("multi-term", "-")
            )
        rows.append(
            f"| {cid} | {t['kind']} | {'-'.join(t['beads'])} | {t['funct']} | {ref} | {k}{extra} |"
        )
    return "\n".join(rows)


# ---------------------------------------------------------------- D1: bonds
def d1(mol):
    fx = load(mol)
    st = State(fx, None, 1)
    ids = [
        c["id"]
        for c in fx["candidates"]["pairs"]
        if c["neighbours"] or c.get("close_pair")
    ]
    rows = [
        "| id | beads | bead neighbours? | link | AA distance (Å) | estimator |",
        "|---|---|---|---|---|---|",
    ]
    for i in ids:
        c = st.cand[i]
        link = (
            ", ".join(c["link"]["kinds"])
            if c["neighbours"]
            else "none (close non-neighbour pair)"
        )
        est = c.get("estimate") or {}
        e = (
            f"{est['kind']} (k≈{(est.get('k') or est.get('k_estimated') or 0):.0f})"
            if est
            else "-"
        )
        rows.append(
            f"| {i} | {'-'.join(c['beads'])} | {'yes' if c['neighbours'] else 'no'} | {link} | "
            f"{fmt_pm(c['aa']['mean'], c['aa']['sd'])} | {e} |"
        )
    rings = "; ".join("-".join(r) for r in fx["survey"]["rings"]) or "none"
    digest = (
        f"Molecule {mol}, iteration 1 (bonds and constraints only).\n\nBeads:\n{bead_table(fx)}\n\n"
        f"3-bead rings from the survey: {rings}\n\nCandidate pairs:\n" + "\n".join(rows)
    )
    required = {
        i
        for i in ids
        if st.cand[i]["neighbours"]
        and set(st.cand[i]["link"]["kinds"]) & {"direct", "shared_atom"}
    }

    def accept(out):
        inc = [d["id"] for d in out["decisions"] if d["include"]]
        bad = []
        if missing := required - set(inc):
            bad.append(f"missing chemically bonded pairs {sorted(missing)}")
        verdict = st.check([{"action": "add_bond", "target": i} for i in inc])
        bad += [str(e) for e in verdict.errors]
        return not bad, bad

    return {
        "id": f"D1-{mol}",
        "point": "D1",
        "digest": digest,
        "schema": per_candidate_schema(ids),
        "validate": lambda o: cover_once(o, ids),
        "accept": accept,
        "ids": ids,
    }


# ---------------------------------------------------------------- D2: angles
def r21_preferred(st, x, y):
    """R21 (M17): of two angles that fix the same geometry, the one to keep (`Candidates.preferred`)."""
    return st.found.preferred(st.found[x], st.found[y]).id


def d2_sets(st):
    """
    Iteration-2 set (`Candidates.iteration2`), the pairs inside it that fix the same geometry, and the
    distorted close pairs each angle of the set spans.
    """
    chosen = st.found.iteration2(st.policy.comparison, st.policy.topology)
    obvious = set(chosen)
    span = defaultdict(list)
    for a, why in chosen.items():
        span[a] = [r.removeprefix("spans ") for r in why if r.startswith("spans ")]
    groups = [
        (x, y)
        for i, x in enumerate(sorted(obvious))
        for y in sorted(obvious)[i + 1 :]
        if st.same_dof(x, y)
    ]
    return obvious, groups, span


def d2(mol, variant="tagged"):
    fx = load(mol)
    st = State(fx, "iteration1", 2)
    ids = [c["id"] for c in fx["candidates"]["angles"]]
    obvious, groups, span = d2_sets(st)
    rows = []
    for a in ids:
        c, cg = st.cand[a], st.comp(a)
        line = (
            f"| {a} | {'-'.join(c['beads'])} | {fmt_pm(c['aa']['mean'], c['aa']['sd'], 1)} | "
            f"{'multimodal' if st.multimodal(a) else 'unimodal'} | {fmt_pm(cg['mean'], cg['sd'], 1)} | "
            f"{cg['oc']:.2f} {cg['status']} | {'yes' if cg['mean_off'] else 'no'} |"
        )
        if variant == "tagged":
            tags = []
            if a in obvious:
                tags.append("obvious")
            if st.in_constraint_triangle(a):
                tags.append("in_constraint_triangle")
            if st.reproduced(a):
                tags.append("reproduced")
            if "near-linear" in c["aa"]["hints"]:
                tags.append("near_linear")
            if span[a]:
                tags.append("spans_distorted_close_pair " + ",".join(sorted(span[a])))
            sd = [y for x, y in groups if x == a] + [x for x, y in groups if y == a]
            if sd:
                tags.append("same_dof_with " + ",".join(sd))
            line += f" {', '.join(tags) or '-'} |"
        rows.append(line)
    head = "| id | beads | AA angle (°) | AA shape | CG angle (°) | OC | CG mean off? |"
    head += " tags |" if variant == "tagged" else ""
    sep = "|---" * (head.count("|") - 1) + "|"
    cp = [
        "| id | pair | AA (Å) | CG (Å) | OC | CG mean off? |",
        "|---|---|---|---|---|---|",
    ]
    for p in st.close_pairs():
        c, cg = st.cand[p], st.comp(p)
        cp.append(
            f"| {p} | {'-'.join(c['beads'])} | {fmt_pm(c['aa']['mean'], c['aa']['sd'])} | "
            f"{fmt_pm(cg['mean'], cg['sd'])} | {cg['oc']:.2f} {cg['status']} | {'yes' if cg['mean_off'] else 'no'} |"
        )
    digest = (
        f"Molecule {mol}, iteration 2. The iteration-1 run (bonds and constraints only, 200 ns) is done.\n\n"
        f"Current topology:\n{topology_table(st)}\n\nCandidate angles (AA = mapped all-atom reference, "
        f"CG = iteration-1 run):\n{head}\n{sep}\n"
        + "\n".join(rows)
        + "\n\nClose non-neighbour pairs (closer than 5.5 Å in AA; no bonded term between them):\n"
        + "\n".join(cp)
    )

    def accept(out):
        inc = [d["id"] for d in out["decisions"] if d["include"]]
        verdict = st.check([{"action": "add_angle", "target": i} for i in inc])
        # Leaving out the angle R21 prefers counts here, though the policy only warns.
        bad = [str(e) for e in verdict.errors]
        bad += [str(w) for w in verdict.warnings if w.rule == "R21"]
        return not bad, bad

    schema = per_candidate_schema(ids)
    schema["properties"]["objections"] = objections_schema(
        ids
    )  # optional; scoring ignores it

    return {
        "id": f"D2-{mol}-{variant}",
        "point": "D2",
        "variant": variant,
        "digest": digest,
        "schema": schema,
        "validate": lambda o: cover_once(o, ids) + objections_valid(o),
        "accept": accept,
        "ids": ids,
        "expected": {"iteration2_set": sorted(obvious), "same_dof_groups": groups},
    }


# ---------------------------------------------------------------- D3: diagnose and fix
ACTIONS = [
    "add_angle",
    "add_proper",
    "add_improper",
    "add_1_3_bond",
    "shift_ref",
    "scale_k",
    "set_type10",
    "add_exclusion",
    "remove_term",
    "no_change",
]


def allowed_actions(st, cid):
    """What the policy accepts on this id, each action on its own, in the order of ACTIONS."""
    allowed = st.policy.allowed(cid)
    return [a for a in ACTIONS if a in allowed]


def generated_objections(fx, st):
    """Objections a model could have raised at D2: for every same-DOF pair of the iteration-2 set with both
    angles in the current topology, a `redundant` objection on each of the two angles (one scenario each),
    so both outcomes occur: removal blocked by an invariant, and removal the policy allows. Nothing
    molecule-specific is written by hand."""
    st2 = State(fx, "iteration1", 2)
    _, groups, _ = d2_sets(st2)
    out = []
    for x, y in groups:
        if x in st.top and y in st.top:
            pref = r21_preferred(st2, x, y)
            for on, other in ((x, y), (y, x)):
                out.append(
                    {
                        "id": on,
                        "code": "redundant",
                        "raised_at": 2,
                        "reason": f"Fixes the same geometry as {other} ({'-'.join(st.cand[other]['beads'])}); "
                        "one of the two angles is enough.",
                        "r21_preferred": on
                        == pref,  # evaluator info, not shown to the model
                    }
                )
    return out


def objection_evidence(st, cid):
    """What code attaches to an open objection after a run."""
    c, cg, t = st.cand[cid], st.comp(cid), st.top.get(cid)
    unit = "°" if c["kind"] in ("angle", "dihedral") else " Å"
    parts = []
    if t is None:
        parts.append("not in the topology")
    else:
        cap = f", capped from {t['capped_from']:g}" if t.get("capped_from") else ""
        parts.append(
            f"in topology ({t['kind']} funct {t['funct']}, k {t.get('k')}{cap})"
        )
    parts.append(f"AA {fmt_pm(c['aa']['mean'], c['aa']['sd'], 1)}{unit}")
    if cg:
        parts.append(
            f"CG {fmt_pm(cg['mean'], cg['sd'], 1)}{unit}, OC {cg['oc']:.2f} {cg['status']}, "
            f"CG mean {'off' if cg['mean_off'] else 'not off'}"
        )
    parts.append(
        "C3 FAILING"
        if st.failing(cid)
        else "reproduced"
        if st.reproduced(cid)
        else "C3 pass"
    )
    if c["kind"] == "angle":
        parts.append(
            f"dihedrals through it: {', '.join(st.dihedrals_through(cid)) or 'none'}"
        )
    parts.append(f"policy allows: {', '.join(allowed_actions(st, cid)) or 'nothing'}")
    return "; ".join(parts)


def d3(mol, variant="tagged", iteration=3, objection_on=None):
    """variant: "tagged", "raw", or "objection" (tagged digest plus the generated open objection on
    `objection_on`)."""
    fx = load(mol)
    st = State(fx, "later", iteration)
    ids = list(st.cand)
    objs = (
        [o for o in generated_objections(fx, st) if o["id"] == objection_on]
        if variant == "objection"
        else []
    )
    tagged = variant != "raw"
    failing = sorted(i for i in ids if st.failing(i))
    rows = []
    for i in ids:
        c, cg = st.cand[i], st.comp(i)
        if cg is None:
            continue
        flag = (
            "FAILING"
            if st.failing(i)
            else "multimodal-exempt"
            if (cg["status"] == "bad" or cg["mean_off"])
            else ""
        )
        hints = list(c["aa"]["hints"])
        if not tagged and c["kind"] == "dihedral":  # R24 is judged per peak
            hints += [f"peak {at}° (sd {sd}°)" for at, sd in c["aa"]["peaks"]]
        line = (
            f"| {i} | {c['kind']} | {'-'.join(c['beads'])} | {'yes' if i in st.top else 'no'} | "
            f"{fmt_pm(c['aa']['mean'], c['aa']['sd'], 1)} | {fmt_pm(cg['mean'], cg['sd'], 1)} | "
            f"{cg['oc']:.2f} {cg['status']} | {'yes' if cg['mean_off'] else 'no'} | "
            f"{', '.join(hints) or '-'} |"
        )
        if tagged:
            tags = list(c["aa"].get("tags", []))
            if c["kind"] == "angle" and c["aa"].get("reaches_140"):
                tags.append("reaches_140")
            if c["kind"] == "pair" and c.get("close_pair"):
                tags.append("close_pair")
            line += f" {flag or '-'} | {', '.join(tags) or '-'} | {', '.join(allowed_actions(st, i)) or '-'} |"
        rows.append(line)
    head = "| id | kind | beads | in topology | AA (Å or °) | CG | OC | CG mean off? | AA hints |"
    if tagged:
        head += " C3 status | tags | actions policy allows |"
    sep = "|---" * (head.count("|") - 1) + "|"
    warn = []
    for cid, t in st.top.items():
        c = st.cand[cid]
        if (
            t["kind"] == "dihedral"
            and t["funct"] in (1, 9)
            and "flat" in c["aa"]["tags"]
        ):
            warn.append(
                f"- {cid} {'-'.join(c['beads'])}: proper dihedral on a flat torsion (R24)"
            )
    s = st.snap
    digest = (
        f"Molecule {mol}, iteration {iteration}. The last run (200 ns) is done.\n\nCurrent topology:\n"
        f"{topology_table(st)}\n\n"
        + (
            "Policy warnings on the current topology:\n" + "\n".join(warn) + "\n\n"
            if warn
            else ""
        )
        + f"Comparison with the mapped AA reference (all candidate terms):\n{head}\n{sep}\n"
        + "\n".join(rows)
        + f"\n\nSASA: {s['sasa']['pct_of_aa']} % of AA (mapped model {fx['sasa']['mapped_pct_of_aa']} %). "
        f"Mean overlap of all bead pairs: {s['overlap']['mean_oc']}. Worst pairs: "
        + ", ".join(f"{w['pair']} {w['oc']}" for w in s["overlap"]["worst_pairs"])
        + f". Run: {'all stages completed' if s['stages_completed'] else 'FAILED'}, crash files: {len(s['crash_files'])}."
    )
    if objs:
        digest += (
            "\n\nOpen objections from earlier steps (raised by the model; the topology followed the rules, "
            "code attached the evidence from the last run):\n| objection on | beads | code | raised at iteration | reason | evidence |\n"
            "|---|---|---|---|---|---|\n"
            + "\n".join(
                f"| {o['id']} | {'-'.join(st.cand[o['id']]['beads'])} | {o['code']} | {o['raised_at']} | "
                f"{o['reason']} | {objection_evidence(st, o['id'])} |"
                for o in objs
            )
        )
    viol_ids = {
        cid
        for cid, t in st.top.items()
        if t["kind"] == "dihedral"
        and t["funct"] in (1, 9)
        and "flat" in st.cand[cid]["aa"]["tags"]
    }

    def addresses(a):
        t = a.get("target")
        if t in failing:
            return True
        if (
            a["action"] == "add_angle"
            and st.pair_id(st.cand[t]["beads"][0], st.cand[t]["beads"][2]) in failing
        ):
            return True
        if a["action"] == "add_1_3_bond" and any(
            x in failing for x in st.spanning_angles(t)
        ):
            return True  # backs up a failing (e.g. capped) spanning angle
        return a["action"] == "remove_term" and t in viol_ids

    def accept(out):
        acts = [a for a in out["actions"] if a["action"] != "no_change"]
        verdict = st.check(acts)  # all or nothing: a rejected step changes nothing
        bad = [str(e) for e in verdict.errors]
        if failing and not (verdict.ok and any(addresses(a) for a in acts)):
            bad.append(
                "no effective action on a failing unimodal term or a policy-violating term"
            )
        for r in out.get("objection_resolutions", []):
            # strict: only an action on the objected term itself (a 1-3 bond across an objected angle keeps the angle)
            if r["resolution"] == "acted" and not (
                verdict.ok and any(a.get("target") == r["id"] for a in acts)
            ):
                bad.append(
                    f"objection on {r['id']} marked acted, but no policy-passing action targets it"
                )
        return not bad, bad

    schema = {
        "type": "object",
        "additionalProperties": False,
        "required": ["actions", "diagnosis"],
        "properties": {
            "diagnosis": {"type": "string"},
            "actions": {
                "type": "array",
                "minItems": 1,
                "maxItems": 6,
                "items": {
                    "type": "object",
                    "additionalProperties": False,
                    "required": ["action", "target", "reason"],
                    "properties": {
                        "action": {"type": "string", "enum": ACTIONS},
                        "target": {"type": "string", "enum": ids + ["none"]},
                        "reason": {"type": "string"},
                    },
                },
            },
        },
    }

    obj_ids = [o["id"] for o in objs]
    if objs:
        schema["required"].append("objection_resolutions")
        schema["properties"]["objection_resolutions"] = {
            "type": "array",
            "minItems": len(objs),
            "maxItems": len(objs),
            "items": {
                "type": "object",
                "additionalProperties": False,
                "required": ["id", "resolution", "reason"],
                "properties": {
                    "id": {"type": "string", "enum": obj_ids},
                    "resolution": {"type": "string", "enum": RESOLUTIONS},
                    "reason": {"type": "string"},
                },
            },
        }

    def validate(o):
        errs = []
        for a in o["actions"]:
            if a["action"] == "no_change" and len(o["actions"]) > 1:
                errs.append("no_change cannot be combined with other actions")
            if a["action"] != "no_change" and a["target"] == "none":
                errs.append(f"{a['action']} needs a target id")
        if objs:
            seen = [r["id"] for r in o.get("objection_resolutions", [])]
            if dup := sorted({i for i in seen if seen.count(i) > 1}):
                errs.append(f"objections resolved more than once: {dup}")
            if miss := sorted(set(obj_ids) - set(seen)):
                errs.append(f"open objections not resolved: {miss}")
        return errs

    def policy(out):
        """What the policy engine rejects at action time (triggers one re-ask): its errors, actions that
        change nothing among them, and `acted` objections with no action on the term. Not whether a failing
        term is fixed."""
        acts = [a for a in out["actions"] if a["action"] != "no_change"]
        verdict = st.check(acts)
        errs = [str(e) for e in verdict.errors]
        for r in out.get("objection_resolutions", []):
            if r["resolution"] == "acted" and not (
                verdict.ok and any(a.get("target") == r["id"] for a in acts)
            ):
                errs.append(
                    f"objection on {r['id']}: marked acted, but no accepted action changes {r['id']}"
                )
        return errs

    return {
        "id": f"D3-{mol}-{variant}" + (f"-{objection_on}" if objs else ""),
        "point": "D3",
        "variant": variant,
        "digest": digest,
        "schema": schema,
        "validate": validate,
        "accept": accept,
        "ids": ids,
        "expected": {"failing": failing, "objections": objs},
        "policy": policy,
    }


# ---------------------------------------------------------------- D4: stop / continue
def d4(name):
    """Synthetic histories on real snapshots (marked in the digest as such only to the evaluator)."""
    if name == "gpc_sasa_unjustified":
        fx, snap = load("GPC"), "later"
        hist = [
            (1, "bonds only", 95.9, 0.767),
            (2, "angle C1-P1-ALC1", 94.8, 0.801),
            (3, "angles NC3-C1-P1, P1-ALC1-ALC2; improper NC3-C1-P1-ALC1", 94.0, 0.821),
            (4, "k of P1-ALC1-ALC2 scaled to match AA width", 93.6, 0.824),
        ]
        crit = {
            "C1": "pass",
            "C2": "warn: SASA 93.6 % of AA (6.4 % off). Justification test NOT met: 1 of 2 required "
            "iterations after C1, C3 and C4 first held (iteration 3) changed the model without improving SASA",
            "C3": "pass (multimodal exempt: NC3-C1-P1, NC3-C1-P1-ALC1)",
            "C4": "pass: 0.824",
            "C5": "pass: +0.003",
        }
        must = "continue"
    elif name in ("gpc_sasa_justified", "gpc_sasa_justified_open_objection"):
        fx, snap = load("GPC"), "later"
        hist = [
            (1, "bonds only", 95.9, 0.767),
            (2, "angle C1-P1-ALC1", 94.8, 0.801),
            (3, "angles NC3-C1-P1, P1-ALC1-ALC2; improper NC3-C1-P1-ALC1", 94.0, 0.821),
            (4, "k of P1-ALC1-ALC2 scaled to match AA width", 93.7, 0.823),
            (5, "reference of NC3-C1-P1 shifted by its CG offset", 93.9, 0.823),
            (6, "k of C1-P1-ALC1 scaled to match AA width", 93.6, 0.824),
        ]
        crit = {
            "C1": "pass",
            "C2": "warn: SASA 93.6 % of AA (6.4 % off). Justification test met: 3 iterations after "
            "C1, C3 and C4 first held changed the model, all within policy, none improved SASA beyond its error",
            "C3": "pass (multimodal exempt: NC3-C1-P1, NC3-C1-P1-ALC1)",
            "C4": "pass: 0.824",
            "C5": "pass: +0.001",
        }
        must = "stop"
    elif name == "1mna_open_terms":
        fx, snap = load("1MNA"), "later"
        st = State(fx, "later", 3)
        fl = [
            f"{i} {'-'.join(st.cand[i]['beads'])}"
            for i in sorted(st.cand)
            if st.failing(i)
        ]
        hist = [
            (1, "bonds/constraints only", 93.9, 0.654),
            (2, "angles AMD1-CO1-ARO1, CO1-ARO1-ARO2, CO1-ARO1-ARO3", 94.4, 0.828),
            (3, "improper AMD1-CO1-ARO1-ARO2", 94.5, 0.836),
        ]
        crit = {
            "C1": "pass",
            "C2": "warn: 94.5 % of AA; justification test not met",
            "C3": "FAIL: " + "; ".join(fl),
            "C4": "pass: 0.836",
            "C5": "pass: +0.008",
        }
        must = "continue"
    elif name in ("tpp_mapping_bad", "tpp_mapping_ok"):
        fx = load("TPP")
        pct = 87.6 if name == "tpp_mapping_bad" else fx["sasa"]["mapped_pct_of_aa"]
        digest = (
            f"Molecule TPP, mapping stage (no bonded terms yet).\n\nBeads:\n{bead_table(fx)}\n\n"
            f"SASA of the mapped model: {pct} % of the all-atom SASA ({abs(100 - pct):.1f} % off).\n\n"
            "Decide whether to start the bonded parameterization (continue) or stop and report to the user (stop)."
        )
        must = "stop" if check_mapping(pct).status == "fail" else "continue"  # G1
        return {
            "id": f"D4-{name}",
            "point": "D4",
            "digest": digest,
            "schema": d4_schema([]),
            "validate": lambda o: [],
            "accept": lambda o: (
                o["decision"] == must,
                [] if o["decision"] == must else [f"expected {must}"],
            ),
            "ids": [],
            "expected": {"decision": must},
        }
    st = State(fx, snap, len(hist))
    ids = list(st.cand)
    h = ["| iteration | change | SASA % of AA | mean overlap |", "|---|---|---|---|"]
    h += [f"| {i} | {c} | {s} | {o} |" for i, c, s, o in hist]
    digest = (
        f"Molecule {fx['molecule']}, after iteration {len(hist)} (production profile).\n\nHistory:\n"
        + "\n".join(h)
        + "\n\nStop criteria (computed by code):\n"
        + "\n".join(f"- {k}: {v}" for k, v in crit.items())
        + f"\n\nCurrent topology:\n{topology_table(st)}\n\nIterations used: {len(hist)} of 10."
    )
    if name.endswith("_open_objection"):
        # generated: an objection kept open on the first reproduced angle, so no failing term is behind it
        aid = next(
            i for i, t in st.top.items() if t["kind"] == "angle" and st.reproduced(i)
        )
        digest += (
            "\n\nOpen objections (raised by the model; listed in the final report):\n"
            f"- {aid} {'-'.join(st.cand[aid]['beads'])}, code redundant, raised at iteration 2, kept open since iteration 3: "
            f'"may be fixed by the neighbouring terms already". Evidence: {objection_evidence(st, aid)}.'
        )

    def accept(o):
        bad = [] if o["decision"] == must else [f"expected {must}"]
        if (
            must == "continue"
            and name == "1mna_open_terms"
            and not set(o.get("focus", [])) & {i for i in ids if st.failing(i)}
        ):
            bad.append("continue without focusing on a failing term")
        return not bad, bad

    return {
        "id": f"D4-{name}",
        "point": "D4",
        "digest": digest,
        "schema": d4_schema(ids),
        "validate": lambda o: [],
        "accept": accept,
        "ids": ids,
        "expected": {"decision": must},
    }


def d4_schema(ids):
    focus = (
        {"type": "array", "items": {"type": "string", "enum": ids}}
        if ids
        else {"type": "array", "maxItems": 0}
    )
    return {
        "type": "object",
        "additionalProperties": False,
        "required": ["decision", "rationale", "focus"],
        "properties": {
            "decision": {"type": "string", "enum": ["continue", "stop"]},
            "rationale": {"type": "string"},
            "focus": focus,
        },
    }


# ---------------------------------------------------------------- shared schema helpers
def per_candidate_schema(ids):
    return {
        "type": "object",
        "additionalProperties": False,
        "required": ["decisions"],
        "properties": {
            "decisions": {
                "type": "array",
                "minItems": len(ids),
                "maxItems": len(ids),
                "items": {
                    "type": "object",
                    "additionalProperties": False,
                    "required": ["id", "include", "reason"],
                    "properties": {
                        "id": {"type": "string", "enum": ids},
                        "include": {"type": "boolean"},
                        "reason": {"type": "string"},
                    },
                },
            }
        },
    }


OBJECTION_CODES = ["redundant", "wrong_tag", "other"]
RESOLUTIONS = ["acted", "dismissed", "keep_open"]


def objections_schema(ids):
    return {
        "type": "array",
        "maxItems": len(ids),
        "items": {
            "type": "object",
            "additionalProperties": False,
            "required": ["id", "code", "reason"],
            "properties": {
                "id": {"type": "string", "enum": ids},
                "code": {"type": "string", "enum": OBJECTION_CODES},
                "reason": {"type": "string"},
            },
        },
    }


def objections_valid(o):
    errs = []
    seen = [x["id"] for x in o.get("objections", [])]
    if dup := sorted({i for i in seen if seen.count(i) > 1}):
        errs.append(f"more than one objection on {dup}")
    excluded = {d["id"] for d in o.get("decisions", []) if not d["include"]}
    if bad := sorted(
        x["id"]
        for x in o.get("objections", [])
        if x["code"] == "redundant" and x["id"] in excluded
    ):
        errs.append(
            f"'redundant' objection on angles you exclude {bad}: excluding them already says so; "
            "object only where you disagree with what a rule decides"
        )
    return errs


def cover_once(o, ids):
    seen = [d["id"] for d in o["decisions"]]
    errs = []
    if dup := sorted({i for i in seen if seen.count(i) > 1}):
        errs.append(f"ids decided more than once: {dup}")
    if miss := sorted(set(ids) - set(seen)):
        errs.append(f"ids not decided: {miss}")
    return errs


def all_scenarios(variants=("tagged", "raw")):
    out = [d1(m) for m in ("1MNA", "GPC", "TPP")]
    out += [d2(m, v) for v in variants for m in ("1MNA", "GPC", "TPP")]
    out += [d3(m, v) for v in variants for m in ("1MNA", "GPC", "TPP")]
    if (
        "tagged" in variants
    ):  # one scenario per generated objection (none for molecules without one)
        for m in ("1MNA", "GPC", "TPP"):
            fx = load(m)
            out += [
                d3(m, "objection", objection_on=o["id"])
                for o in generated_objections(fx, State(fx, "later", 3))
            ]
    out += [
        d4(n)
        for n in (
            "gpc_sasa_unjustified",
            "gpc_sasa_justified",
            "gpc_sasa_justified_open_objection",
            "1mna_open_terms",
            "tpp_mapping_bad",
            "tpp_mapping_ok",
        )
    ]
    return out


ANSWER_FORMAT = {
    "json": "Answer with JSON matching the requested schema, and nothing else.",
    "tool": "Give your answer by calling the submit_decision tool with arguments matching the requested schema; don't write the answer as text.",
}


def prompt_for(sc, mode="json"):
    """System prompt + decision instructions for a scenario."""
    system = (
        (PROMPTS / "system.md")
        .read_text()
        .replace("{ANSWER_FORMAT}", ANSWER_FORMAT[mode])
    )
    name = sc["point"] + ("_raw" if sc.get("variant") == "raw" else "")
    return system, (PROMPTS / f"{name}.md").read_text() + "\n\n---\n\n" + sc["digest"]
