"""Phase 0 decision scenarios: the question asked, its output schema, semantic validation, acceptance.

Acceptance comes from the skill rules as classified in plans/rule-classification.md (M5: rules win over
reference topologies), as coded in shaker/agent: tags, the iteration-2 set, the policy, C3 and G1. Reference
itps are never used here.

Decision points (roadmap section 6):
  D1 confirm bonds (iteration 1)       D2 choose angles (iteration 2)
  D3 diagnose + fix (iteration >= 3)   D4 stop / continue (and the mapping gate)

Since Phase 4 step 3 each scenario is a package `Question` built from its fixture, and the model sees the
package's prompt and digest (shaker/agent/digests.py), as a live run shows them (plans/phase4-plan.md, O).
Only the tagged variant is left; the "raw" digests (statistics and thresholds only) were Phase 0's control.

Objections (roadmap M13): the D2 iteration-2 set is binding, but the model may attach objections
({id, code, reason}) to it. The pipeline journals them, code attaches evidence from the next run, and D3
must resolve every open one (acted / dismissed / keep_open). Acting goes through normal actions and the
policy; an objection never overrides a rule. Open objections never block stopping (D4).
"""

import copy
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from shaker.agent import (
    Action,
    Candidates,
    Policy,
    Question,
    Run,
    Term,
    Topology,
    check_mapping,
    criteria,
    outcome,
    reproduced,
)
from shaker.agent.criteria import PRODUCTION_NS
from shaker.agent.deciders import evidence
from shaker.agent.digests import digest, prompt

FIX = Path(__file__).parent / "fixtures"
KINDS = ("pairs", "angles", "dihedrals")
STATUS = {
    "good": "✓",
    "warn": "⚠",
    "bad": "✗",
}  # the fixtures' words for compare_bonded's marks
DT = 0.02  # ps
CLEAN = {  # every fixture run finished cleanly, with the shipped production
    "ok": True,
    "stages": {
        "prod": {"nsteps": round(PRODUCTION_NS * 1000 / DT), "dt": DT, "flags": []}
    },
}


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


def run(fx, snapshot, top=None, **values):
    """The snapshot's run: its topology, comparison, SASA and mean overlap (or `values`)."""
    snap = fx[snapshot]
    found = {
        "sasa": snap["sasa"]["pct_of_aa"],
        "overlap": snap["overlap"]["mean_oc"],
        **values,
    }
    top = top if top is not None else topology(fx, snapshot)
    return Run(top, comparison(fx, snapshot), CLEAN, found["sasa"], found["overlap"])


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
            runs = [run(fx, "iteration1")]
            if snapshot != "iteration1":
                runs += [run(fx, snapshot, self.topology)] * (iteration - 2)
        self.start = topology(fx, None)
        self.policy = Policy(self.found, self.start, runs)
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


def asked(point, st, **kw):
    """The package `Question` at `point` on this state, and its digest."""
    question = Question.at(point, st.policy, **kw)
    return question, digest(question)


# ---------------------------------------------------------------- D1: bonds
def d1(mol):
    fx = load(mol)
    st = State(fx, None, 1)
    question, text = asked("D1", st)
    ids = question.ids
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
        "question": question,
        "digest": text,
        "schema": question.schema,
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


def d2(mol):
    fx = load(mol)
    st = State(fx, "iteration1", 2)
    question, text = asked("D2", st)
    ids = question.ids
    obvious, groups, _ = d2_sets(st)

    def accept(out):
        inc = [d["id"] for d in out["decisions"] if d["include"]]
        verdict = st.check([{"action": "add_angle", "target": i} for i in inc])
        # Leaving out the angle R21 prefers counts here, though the policy only warns.
        bad = [str(e) for e in verdict.errors]
        bad += [str(w) for w in verdict.warnings if w.rule == "R21"]
        return not bad, bad

    return {
        "id": f"D2-{mol}-tagged",
        "point": "D2",
        "variant": "tagged",
        "question": question,
        "digest": text,
        "schema": question.schema,  # objections optional; scoring ignores them
        "validate": lambda o: cover_once(o, ids) + objections_valid(o),
        "accept": accept,
        "ids": ids,
        "expected": {"iteration2_set": sorted(obvious), "same_dof_groups": groups},
    }


# ---------------------------------------------------------------- D3: diagnose and fix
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


def d3(mol, variant="tagged", iteration=3, objection_on=None):
    """variant: "tagged", or "objection" (plus the generated open objection on `objection_on`)."""
    fx = load(mol)
    st = State(fx, "later", iteration)
    objs = (
        [o for o in generated_objections(fx, st) if o["id"] == objection_on]
        if variant == "objection"
        else []
    )
    shown = [
        {key: o[key] for key in ("id", "code", "reason", "raised_at")}
        | {"evidence": evidence(st.policy, o["id"])}
        for o in objs
    ]
    question, text = asked("D3", st, objections=shown)
    ids = question.ids
    failing = sorted(i for i in ids if st.failing(i))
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

    obj_ids = [o["id"] for o in objs]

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
        "question": question,
        "digest": text,
        "schema": question.schema,
        "validate": validate,
        "accept": accept,
        "ids": ids,
        "expected": {"failing": failing, "objections": objs},
        "policy": policy,
    }


# ---------------------------------------------------------------- D4: stop / continue
# Made-up histories on the fixtures' real snapshots. Each run is a real topology (the snapshot's, or one
# step on the way to it) with a snapshot's comparison and made-up SASA and overlap; code computes the
# criteria, and each scenario checks that they give the decision it was written for.
INTENDED = {
    "gpc_sasa_unjustified": "continue",  # SASA 6.4 % off, and the last change still brought it closer
    "gpc_sasa_justified": "stop",  # SASA 6.4 % off, the last two changes didn't bring it closer
    "gpc_sasa_justified_open_objection": "stop",  # as justified: an open objection never blocks stopping
    "1mna_open_terms": "continue",  # C3 fails
    "tpp_mapping_bad": "stop",  # G1: the mapped model 12.4 % off
    "tpp_mapping_ok": "continue",
}


def with_terms(base, source, *names):
    """`base` with the terms of `source` on these beads."""
    top = copy.deepcopy(base)
    for name in names:
        top.add(copy.deepcopy(source.find(name.split("-"))))
    return top


def changed(base, name, **values):
    """`base` with new values (ref, k) for the term on these beads."""
    top = copy.deepcopy(base)
    term = top.find(name.split("-"))
    for key, value in values.items():
        setattr(term, key, value(getattr(term, key)))
    return top


def histories(name):
    """(fixture, runs) of a D4 scenario after the mapping stage."""
    if name.startswith("gpc_"):
        fx = load("GPC")
        first, later = topology(fx, "iteration1"), topology(fx, "later")
        t2 = with_terms(first, later, "C1-P1-ALC1")
        t4 = changed(later, "P1-ALC1-ALC2", k=lambda k: 1.3 * k)
        t5 = changed(t4, "NC3-C1-P1", ref=lambda ref: ref + 3)
        t6 = changed(t5, "C1-P1-ALC1", k=lambda k: 1.2 * k)
        if name == "gpc_sasa_unjustified":
            rows = [
                (first, "iteration1", 95.9, 0.767),
                (t2, "iteration1", 94.8, 0.801),
                (later, "later", 93.0, 0.821),
                (t4, "later", 93.6, 0.824),
            ]
        else:
            rows = [
                (first, "iteration1", 95.9, 0.767),
                (t2, "iteration1", 94.8, 0.801),
                (later, "later", 94.0, 0.821),
                (t4, "later", 93.7, 0.823),
                (t5, "later", 93.9, 0.823),
                (t6, "later", 93.6, 0.824),
            ]
    else:  # 1mna_open_terms
        fx = load("1MNA")
        first, later = topology(fx, "iteration1"), topology(fx, "later")
        angles = ("AMD1-CO1-ARO1", "CO1-ARO1-ARO2", "CO1-ARO1-ARO3")
        rows = [
            (first, "iteration1", 93.9, 0.654),
            (with_terms(first, later, *angles), "later", 94.4, 0.828),
            (later, "later", 94.5, 0.836),
        ]
    runs = [
        Run(top, comparison(fx, snap), CLEAN, sasa, overlap)
        for top, snap, sasa, overlap in rows
    ]
    return fx, runs


def d4(name):
    objections = []
    if name in ("tpp_mapping_bad", "tpp_mapping_ok"):
        fx = load("TPP")
        pct = 87.6 if name == "tpp_mapping_bad" else fx["sasa"]["mapped_pct_of_aa"]
        st = State(fx, None, 1)
        policy, gates = st.policy, [check_mapping(pct)]
        result = outcome(gates, st.found, [])
    else:
        fx, runs = histories(name)
        st = State(fx, "later", 3)
        policy = Policy(st.found, st.start, runs)
        gates = [check_mapping(fx["sasa"]["mapped_pct_of_aa"])]
        result = outcome(gates, st.found, runs)
        if name.endswith("_open_objection"):
            # generated: an objection kept open on the first reproduced angle, so no failing term is behind it
            aid = next(
                i
                for i, t in st.top.items()
                if t["kind"] == "angle" and st.reproduced(i)
            )
            objections = [
                {
                    "id": aid,
                    "code": "redundant",
                    "reason": "may be fixed by the neighbouring terms already",
                    "raised_at": 2,
                    "evidence": evidence(policy, aid),
                }
            ]
    checks = [c for c in result.checks if c.id.startswith("C")]
    passed = bool(checks) and all(c.passed for c in checks)
    must = "stop" if result.label is not None or passed else "continue"
    if must != INTENDED[name]:
        raise ValueError(
            f"D4-{name}: code says {must}, the scenario is for {INTENDED[name]}"
        )
    question = Question.at("D4", policy, outcome=result, objections=objections)
    ids = question.ids
    failing = {i for i in ids if st.failing(i)}

    def accept(o):
        bad = [] if o["decision"] == must else [f"expected {must}"]
        if name == "1mna_open_terms" and not set(o.get("focus", [])) & failing:
            bad.append("continue without focusing on a failing term")
        return not bad, bad

    return {
        "id": f"D4-{name}",
        "point": "D4",
        "question": question,
        "digest": digest(question),
        "schema": question.schema,
        "validate": lambda o: [],
        "accept": accept,
        "ids": ids,
        "expected": {"decision": must},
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


def all_scenarios():
    out = [d1(m) for m in ("1MNA", "GPC", "TPP")]
    out += [d2(m) for m in ("1MNA", "GPC", "TPP")]
    out += [d3(m) for m in ("1MNA", "GPC", "TPP")]
    for m in (
        "1MNA",
        "GPC",
        "TPP",
    ):  # one scenario per generated objection (none for some molecules)
        fx = load(m)
        out += [
            d3(m, "objection", objection_on=o["id"])
            for o in generated_objections(fx, State(fx, "later", 3))
        ]
    out += [d4(n) for n in INTENDED]
    return out


def prompt_for(sc, mode="json"):
    """The system prompt and the user prompt (instructions and digest), as a live run builds them."""
    if mode != "json":
        raise ValueError("JSON mode only since Phase 4 (M55)")
    return prompt(sc["question"])
