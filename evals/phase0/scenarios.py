"""Phase 0 decision scenarios: the question asked, its output schema, semantic validation, acceptance.

Acceptance comes from the skill rules as classified in plans/rule-classification.md (M5: rules win over
reference topologies), as coded in shaker/agent: tags, the iteration-2 set, the policy, C3 and G1. Reference
itps are never used here.

Decision points (roadmap section 6):
  D1 confirm bonds (iteration 1)       D2 choose angles (iteration 2)
  D3 diagnose + fix (iteration >= 3)

Since Phase 4 step 3 each scenario is a package `Question` built from its fixture, and the model sees the
package's prompt and digest (shaker/agent/digests.py), as a live run shows them (plans/phase4-plan.md, O).
Only the tagged variant is left; the "raw" digests (statistics and thresholds only) were Phase 0's control.

Since 2026-12-22 a model is asked at D3 only (roadmap M62): the D1 and D2 scenarios check the RulesDecider, which
answers both, and the D4 and objection scenarios are gone. Their results stay in results/.
"""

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
    criteria,
)
from shaker.agent.criteria import PRODUCTION_NS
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


# ---------------------------------------------------------------- D1: bonds
def d1(mol):
    fx = load(mol)
    st = State(fx, None, 1)
    question = Question.at("D1", st.policy)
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
        "schema": question.schema,
        "validate": lambda o: cover_once(o, ids),
        "accept": accept,
        "ids": ids,
    }


# ---------------------------------------------------------------- D2: angles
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
    question = Question.at("D2", st.policy)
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
        "schema": question.schema,
        "validate": lambda o: cover_once(o, ids),
        "accept": accept,
        "ids": ids,
        "expected": {"iteration2_set": sorted(obvious), "same_dof_groups": groups},
    }


# ---------------------------------------------------------------- D3: diagnose and fix
def d3(mol, iteration=3):
    fx = load(mol)
    st = State(fx, "later", iteration)
    question = Question.at("D3", st.policy)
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
        return not bad, bad

    def validate(o):
        errs = []
        for a in o["actions"]:
            if a["action"] == "no_change" and len(o["actions"]) > 1:
                errs.append("no_change cannot be combined with other actions")
            if a["action"] != "no_change" and a["target"] == "none":
                errs.append(f"{a['action']} needs a target id")
        return errs

    def policy(out):
        """What the policy engine rejects at action time (triggers one re-ask): its errors, actions that
        change nothing among them. Not whether a failing term is fixed."""
        acts = [a for a in out["actions"] if a["action"] != "no_change"]
        return [str(e) for e in st.check(acts).errors]

    return {
        "id": f"D3-{mol}-tagged",
        "point": "D3",
        "variant": "tagged",
        "question": question,
        "digest": digest(question),
        "schema": question.schema,
        "validate": validate,
        "accept": accept,
        "ids": ids,
        "expected": {"failing": failing},
        "policy": policy,
    }


# ---------------------------------------------------------------- shared helpers
def cover_once(o, ids):
    seen = [d["id"] for d in o["decisions"]]
    errs = []
    if dup := sorted({i for i in seen if seen.count(i) > 1}):
        errs.append(f"ids decided more than once: {dup}")
    if miss := sorted(set(ids) - set(seen)):
        errs.append(f"ids not decided: {miss}")
    return errs


def all_scenarios():
    return [d(m) for d in (d1, d2, d3) for m in ("1MNA", "GPC", "TPP")]


def prompt_for(sc, mode="json"):
    """The system prompt and the user prompt (instructions and digest) of a D3 scenario, as a live run builds them."""
    if mode != "json":
        raise ValueError("JSON mode only since Phase 4 (M55)")
    return prompt(sc["question"])
