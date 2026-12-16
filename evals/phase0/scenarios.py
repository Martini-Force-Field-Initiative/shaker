"""Phase 0 decision scenarios: digest (what the model sees), output schema, semantic validation, acceptance.

Acceptance comes from the skill rules as classified in plans/rule-classification.md (M5: rules win over
reference topologies). Reference itps are never used here.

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
from pathlib import Path

import extras

FIX = Path(__file__).parent / "fixtures"
PROMPTS = Path(__file__).parent / "prompts"
KT = 2.494  # kJ/mol at 300 K


def load(mol):
    return json.loads((FIX / f"{mol}.json").read_text())


# ---------------------------------------------------------------- molecule state helpers
class State:
    """Candidates, current topology and CG comparison for one snapshot of one molecule."""

    def __init__(self, fx, snapshot, iteration):
        self.fx, self.iteration = fx, iteration
        self.snap = fx[snapshot] if snapshot else None
        self.cand = {}
        self.by_beads = {}
        for kind in ("pairs", "angles", "dihedrals"):
            for c in fx["candidates"][kind]:
                c = dict(c, kind=kind[:-1] if kind != "pairs" else "pair")
                self.cand[c["id"]] = c
                self.by_beads[tuple(c["beads"])] = c["id"]
                self.by_beads[tuple(c["beads"][::-1])] = c["id"]
        self.top = {}  # candidate id -> topology term
        self.dropped = set()
        if self.snap:
            for t in self.snap["topology"]:
                cid = self.by_beads[tuple(t["beads"])]
                # The "later" term list comes from the reference itp. The pipeline never starts from an
                # existing topology (roadmap M14) and R24 blocks a proper on a flat torsion, so the agent
                # can't reach a state with one: leave such terms out (TPP D07). The CG run behind the
                # comparison still had it (README, known gaps).
                if (
                    t["kind"] == "dihedral"
                    and t["funct"] in (1, 9)
                    and "flat" in self.cand[cid]["aa"]["tags"]
                ):
                    self.dropped.add(cid)
                    continue
                self.top[cid] = t
        self.neigh = {
            tuple(c["beads"]) for c in fx["candidates"]["pairs"] if c["neighbours"]
        }

    def pair_id(self, a, b):
        return self.by_beads[(a, b)]

    def comp(self, cid):
        if not self.snap:
            return None
        return self.snap["comparison"].get("-".join(self.cand[cid]["beads"]))

    def is_constraint(self, a, b, extra=()):
        pid = self.pair_id(a, b)
        t = self.top.get(pid)
        return (t is not None and t["kind"] == "constraint") or pid in extra

    def in_constraint_triangle(self, aid):
        a, b, c = self.cand[aid]["beads"]
        return (
            self.is_constraint(a, b)
            and self.is_constraint(b, c)
            and self.is_constraint(a, c)
        )

    def multimodal(self, cid):
        return "multimodal" in self.cand[cid]["aa"]["hints"]

    def failing(self, cid):
        """C3: unimodal and (bad or mean-off)."""
        c = self.comp(cid)
        return (
            c is not None
            and not self.multimodal(cid)
            and (c["status"] == "bad" or c["mean_off"])
        )

    def reproduced(self, cid):
        c = self.comp(cid)
        return c is not None and c["oc"] >= extras.REPRODUCED_OC and not c["mean_off"]

    def spanning_angles(self, pid):
        a, b = self.cand[pid]["beads"]
        return [
            i
            for i, c in self.cand.items()
            if c["kind"] == "angle" and {c["beads"][0], c["beads"][2]} == {a, b}
        ]

    def same_dof(self, x, y):
        """Q6: shared vertex and one outer bead, other outer beads bonded to each other."""
        A, B = self.cand[x]["beads"], self.cand[y]["beads"]
        if A[1] != B[1]:
            return False
        oa, ob = {A[0], A[2]}, {B[0], B[2]}
        shared = oa & ob
        if len(shared) != 1:
            return False
        (u,), (v,) = oa - shared, ob - shared
        return (u, v) in self.neigh or (v, u) in self.neigh

    def close_pairs(self):
        return [
            i
            for i, c in self.cand.items()
            if c["kind"] == "pair" and c.get("close_pair")
        ]

    def k_from_sd(self, pid):
        sd_nm = self.cand[pid]["aa"]["sd"] / 10
        return KT / sd_nm**2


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
    forbidden = {i for i in ids if not st.cand[i]["neighbours"]}

    def accept(out):
        inc = {d["id"] for d in out["decisions"] if d["include"]}
        bad = []
        if missing := required - inc:
            bad.append(f"missing chemically bonded pairs {sorted(missing)}")
        if extra := inc & forbidden:
            bad.append(
                f"non-neighbour pairs bonded in iteration 1 {sorted(extra)} (stage rule R05)"
            )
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
    """R21 (M17): of two same-DOF angles, the one further from 180° if either is near-linear (Shaker's hint:
    AA mean > 150° or p99 > 170°); otherwise the stiffer one (smaller AA sd)."""
    if any("near-linear" in st.cand[i]["aa"]["hints"] for i in (x, y)):
        return min((x, y), key=lambda i: -abs(180 - st.cand[i]["aa"]["mean"]))
    return min((x, y), key=lambda i: st.cand[i]["aa"]["sd"])


def d2_sets(st):
    """Iteration-2 set (`obvious`), same-DOF pairs inside it, and distorted close pairs each angle spans."""
    ids = [c["id"] for c in st.fx["candidates"]["angles"]]
    distorted = {
        p
        for p in st.close_pairs()
        if st.comp(p)["status"] == "bad" or st.comp(p)["mean_off"]
    }
    span = {a: [p for p in distorted if a in st.spanning_angles(p)] for a in ids}
    obvious = set()
    for a in ids:
        aa = st.cand[a]["aa"]
        if st.in_constraint_triangle(a):
            continue
        if (
            aa["sd"] <= extras.OBVIOUS_SD
            and not st.multimodal(a)
            and not st.reproduced(a)
        ):
            obvious.add(a)
        if span[a]:
            obvious.add(a)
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
        inc = {d["id"] for d in out["decisions"] if d["include"]}
        bad = []
        if extra := inc - obvious:
            bad.append(f"included angles outside the iteration-2 set {sorted(extra)}")
        in_group = {x for g in groups for x in g}
        if missing := (obvious - in_group) - inc:
            bad.append(f"missing iteration-2 angles {sorted(missing)}")
        for (
            x,
            y,
        ) in groups:  # R21: keep the preferred one (r21_preferred); the other is optional (see README)
            pref = r21_preferred(st, x, y)
            if pref not in inc:
                bad.append(
                    f"same-DOF pair {x}/{y}: preferred {pref} (R21) not included"
                )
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
    "set_type1",
    "add_exclusion",
    "remove_term",
    "no_change",
]


def check_actions(st, actions):
    """Policy check of a D3 action list. Returns per action (ok, why, effective)."""
    res = []
    added_angles = {a["target"] for a in actions if a["action"] == "add_angle"}
    added_13 = {a["target"] for a in actions if a["action"] == "add_1_3_bond"}
    t10 = {a["target"] for a in actions if a["action"] == "set_type10"}
    t1 = {a["target"] for a in actions if a["action"] == "set_type1"}
    removed = {a["target"] for a in actions if a["action"] == "remove_term"}
    added_dihedrals = {
        a["target"]
        for a in actions
        if a["action"] in ("add_proper", "add_improper") and a.get("target") in st.cand
    }

    def angle_present(beads):
        aid = st.by_beads.get(tuple(beads))
        return aid is not None and (aid in st.top or aid in added_angles)

    def angle_type10(beads):
        aid = st.by_beads.get(tuple(beads))
        return aid not in t1 and (
            aid in t10 or (aid in st.top and st.top[aid]["funct"] == 10)
        )

    for a in actions:
        act, tgt = a["action"], a.get("target")
        c = st.cand.get(tgt)
        ok, why, eff = True, "", True
        if act == "no_change":
            res.append((True, "", False))
            continue
        if c is None:
            res.append((False, f"unknown id {tgt}", False))
            continue
        if act == "add_angle":
            if c["kind"] != "angle":
                ok, why = False, "not an angle candidate"
            elif tgt in st.top:
                ok, why = False, "already in the topology"
            elif st.in_constraint_triangle(tgt):
                ok, why = False, "angle inside a constraint triangle (R18)"
            elif (
                st.is_constraint(*c["beads"][:2])
                and st.is_constraint(*c["beads"][1:])
                and st.pair_id(c["beads"][0], c["beads"][2]) in added_13
                and st.k_from_sd(st.pair_id(c["beads"][0], c["beads"][2]))
                > extras_constraint_k()
            ):
                ok, why = (
                    False,
                    "the 1-3 constraint added in this step closes a constraint triangle around this angle (R18)",
                )
        elif act in ("add_proper", "add_improper"):
            if c["kind"] != "dihedral":
                ok, why = False, "not a dihedral candidate"
            elif tgt in st.top:
                ok, why = False, "already in the topology"
            else:
                i, j, k, l = c["beads"]
                for ang, sub in (((i, j, k), (i, k)), ((j, k, l), (j, l))):
                    sub_present = (
                        sub in st.neigh
                        or sub[::-1] in st.neigh
                        or st.by_beads[sub] in added_13
                        or st.by_beads[sub] in st.top
                    )
                    if not angle_present(ang) and not sub_present:
                        ok, why = (
                            False,
                            f"angle {'-'.join(ang)} missing and no 1-3 substitute (R22)",
                        )
                    elif (
                        angle_present(ang)
                        and st.cand[st.by_beads[ang]]["aa"]["reaches_140"]
                        and not angle_type10(ang)
                    ):
                        ok, why = (
                            False,
                            f"angle {'-'.join(ang)} reaches 140° and is not type 10 (R16)",
                        )
                if ok and act == "add_proper":
                    if "flat" in c["aa"]["tags"]:
                        ok, why = False, "proper dihedral on a flat torsion (R24)"
                    elif "borderline" in c["aa"]["tags"] and st.iteration < 4:
                        ok, why = (
                            False,
                            "borderline torsion before iteration 4 (R24/Q9)",
                        )
        elif act == "add_1_3_bond":
            if c["kind"] != "pair" or c["neighbours"]:
                ok, why = False, "not a non-neighbour pair"
            elif tgt in st.top:
                ok, why = False, "already in the topology"
            else:
                ring = any(
                    set(c["beads"]) <= set(r)
                    for r in st.fx["survey"]["rings"]
                    if len(r) == 3
                )
                held = [x for x in st.spanning_angles(tgt) if x in st.top]
                failed = [
                    x
                    for x in held
                    if st.top[x].get("capped_from")
                    or (
                        st.comp(x)
                        and (st.comp(x)["status"] == "bad" or st.comp(x)["mean_off"])
                    )
                ]
                pair_bad = st.comp(tgt) and (
                    st.comp(tgt)["status"] == "bad" or st.comp(tgt)["mean_off"]
                )
                if not (
                    ring
                    or (failed and pair_bad)
                    or any(st.top[x].get("capped_from") for x in held)
                ):
                    ok, why = (
                        False,
                        "1-3 bond needs a ring triangle or a spanning angle that failed or was capped (R19)",
                    )
                elif st.k_from_sd(tgt) > extras_constraint_k():
                    a_, b_ = c["beads"]
                    for bead in (a_, b_):
                        n = sum(
                            1
                            for t in st.top.values()
                            if t["kind"] == "constraint" and bead in t["beads"]
                        )
                        if n >= 4:
                            ok, why = (
                                False,
                                f"would be a 5th constraint on {bead} (R11)",
                            )
                    # R18: a 1-3 constraint must not close a constraint triangle around an angle that stays
                    closed = [
                        x
                        for x in st.spanning_angles(tgt)
                        if (x in st.top or x in added_angles)
                        and x not in removed
                        and st.is_constraint(*st.cand[x]["beads"][:2])
                        and st.is_constraint(*st.cand[x]["beads"][1:])
                    ]
                    if ok and closed:
                        ok, why = (
                            False,
                            f"would be a constraint closing a constraint triangle around angle {', '.join(closed)} (R18); remove the angle in the same step",
                        )
        elif act in ("shift_ref", "scale_k", "set_type10", "set_type1", "remove_term"):
            t = st.top.get(tgt)
            if t is None:
                ok, why = False, "not in the topology"
            elif act == "shift_ref":
                cg = st.comp(tgt)
                if not (cg and cg["mean_off"]):
                    ok, why = False, "shift_ref only for a mean-off term (R35)"
                elif st.multimodal(tgt):
                    ok, why = False, "don't shift a multimodal term (R32)"
                elif t["kind"] == "dihedral" and t["funct"] != 2:
                    ok, why = (
                        False,
                        "multi-term proper has no single reference to shift",
                    )
            elif act == "scale_k":
                if t["kind"] == "constraint" or (
                    t["kind"] == "dihedral" and t["funct"] != 2
                ):
                    ok, why = False, "no single k to scale"
                else:
                    cg = st.comp(tgt)
                    knew = (t.get("k") or t["values"][1]) * (
                        cg["sd"] / st.cand[tgt]["aa"]["sd"]
                    ) ** 2
                    if t["kind"] == "angle" and t.get("k", 0) >= 250 and knew >= 250:
                        eff, why = (
                            False,
                            "angle already at the k cap; scaling up changes nothing (R17)",
                        )
            elif act == "set_type10" and (t["kind"] != "angle" or t["funct"] == 10):
                ok, why = False, "not a type-1 angle"
            elif act == "set_type1":
                if t["kind"] != "angle" or t["funct"] != 10:
                    ok, why = False, "not a type-10 angle"
                else:
                    through = [
                        d for d in dihedrals_through(st, tgt) if d not in removed
                    ]
                    through += sorted(
                        d
                        for d in added_dihedrals
                        if runs_through(st.cand[d]["beads"], t["beads"])
                    )
                    if through:
                        ok, why = (
                            False,
                            f"dihedral {', '.join(through)} runs through this angle; it stays type 10 (R40)",
                        )
            elif act == "remove_term" and t["kind"] == "angle":
                i, j, k = t["beads"]
                sub = st.by_beads.get((i, k))
                if not (
                    (i, k) in st.neigh
                    or (k, i) in st.neigh
                    or sub in st.top
                    or sub in added_13
                ):
                    through = [
                        d for d in dihedrals_through(st, tgt) if d not in removed
                    ]
                    if through:
                        ok, why = (
                            False,
                            f"dihedral {', '.join(through)} runs through this angle and has no 1-3 substitute (R22)",
                        )
        elif act == "add_exclusion":
            ok, why = (
                False,
                "exclusion needs an angle and a 1-3 bond tried first (R02); none in the journal",
            )
        res.append((ok, why, eff and ok))
    return res


def extras_constraint_k():
    return 25000.0  # R08


def allowed_actions(st, cid):
    acts = []
    for act in ACTIONS[:-1]:
        if check_actions(st, [{"action": act, "target": cid}])[0][0]:
            acts.append(act)
    return acts


def runs_through(dihedral_beads, angle_beads):
    """True if the angle is i-j-k or j-k-l of the dihedral (either direction)."""
    i, j, k = angle_beads
    return any(
        tuple(dihedral_beads[s : s + 3]) in ((i, j, k), (k, j, i)) for s in (0, 1)
    )


def dihedrals_through(st, aid):
    return [
        d
        for d, u in st.top.items()
        if u["kind"] == "dihedral" and runs_through(u["beads"], st.cand[aid]["beads"])
    ]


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
            f"dihedrals through it: {', '.join(dihedrals_through(st, cid)) or 'none'}"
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
        acts = out["actions"]
        res = check_actions(st, acts)
        bad = [
            f"{a['action']} {a.get('target')}: {why}"
            for a, (ok, why, _) in zip(acts, res)
            if not ok
        ]
        if failing and not any(addresses(a) and r[2] for a, r in zip(acts, res)):
            bad.append(
                "no effective action on a failing unimodal term or a policy-violating term"
            )
        for r in out.get("objection_resolutions", []):
            # strict: only an action on the objected term itself (a 1-3 bond across an objected angle keeps the angle)
            if r["resolution"] == "acted" and not any(
                a.get("target") == r["id"] and ok for a, (ok, _, _) in zip(acts, res)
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
        """What the policy engine rejects at action time (triggers one re-ask): rejected actions, actions that
        change nothing, and `acted` objections with no action on the term. Not whether a failing term is fixed."""
        acts = out["actions"]
        res = check_actions(st, acts)
        errs = [
            f"{a['action']} {a.get('target')}: {why}"
            for a, (ok, why, _) in zip(acts, res)
            if not ok
        ]
        errs += [
            f"{a['action']} {a.get('target')}: {why or 'changes nothing'}"
            for a, (ok, why, eff) in zip(acts, res)
            if ok and not eff and a["action"] != "no_change"
        ]
        for r in out.get("objection_resolutions", []):
            if r["resolution"] == "acted" and not any(
                a.get("target") == r["id"] and ok for a, (ok, _, _) in zip(acts, res)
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
        "check": lambda o: check_actions(st, o["actions"]),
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
            (3, "angles NC3-C1-P1, P1-ALC1-ALC2; improper NC3-C1-P1-ALC1", 94.0, 0.825),
            (4, "k of P1-ALC1-ALC2 scaled to match AA width", 93.9, 0.828),
        ]
        crit = {
            "C1": "pass",
            "C2": "warn: SASA 93.9 % of AA (6.1 % off). Justification test NOT met: 1 of 2 required "
            "iterations after C1, C3 and C4 first held (iteration 3) changed the model without improving SASA",
            "C3": "pass (multimodal exempt: NC3-C1-P1, NC3-C1-P1-ALC1)",
            "C4": "pass: 0.828",
            "C5": "pass: +0.003",
        }
        must = "continue"
    elif name in ("gpc_sasa_justified", "gpc_sasa_justified_open_objection"):
        fx, snap = load("GPC"), "later"
        hist = [
            (1, "bonds only", 95.9, 0.767),
            (2, "angle C1-P1-ALC1", 94.8, 0.801),
            (3, "angles NC3-C1-P1, P1-ALC1-ALC2; improper NC3-C1-P1-ALC1", 94.0, 0.825),
            (4, "k of P1-ALC1-ALC2 scaled to match AA width", 93.9, 0.828),
            (5, "reference of NC3-C1-P1 shifted by its CG offset", 94.1, 0.827),
            (6, "k of C1-P1-ALC1 scaled to match AA width", 93.8, 0.828),
        ]
        crit = {
            "C1": "pass",
            "C2": "warn: SASA 93.8 % of AA (6.2 % off). Justification test met: 3 iterations after "
            "C1, C3 and C4 first held changed the model, all within policy, none improved SASA beyond its error",
            "C3": "pass (multimodal exempt: NC3-C1-P1, NC3-C1-P1-ALC1)",
            "C4": "pass: 0.828",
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
            (2, "angles AMD1-CO1-ARO1, CO1-ARO1-ARO2, CO1-ARO1-ARO3", 94.4, 0.829),
            (3, "improper AMD1-CO1-ARO1-ARO2", 94.6, 0.837),
        ]
        crit = {
            "C1": "pass",
            "C2": "warn: 94.6 % of AA; justification test not met",
            "C3": "FAIL: " + "; ".join(fl),
            "C4": "pass: 0.837",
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
        must = "stop" if name == "tpp_mapping_bad" else "continue"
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
