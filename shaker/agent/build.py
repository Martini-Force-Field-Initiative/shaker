"""
The numbers of the topology. The model says which term to change and why; the
values always come from the AA distributions or from the last comparison, so
no action carries a number.

Nothing here decides whether a change is allowed: that is `policy.py`, which
checks a step before and after `apply_step`.

Rule IDs (R.., S.., X..) are the rows of plans/rule-classification.md.
"""

import copy
from dataclasses import dataclass, replace

from ..estimator import _estimate_bonded_from_dict
from .topology import Change, Exclusion, Term

# The estimator's defaults, needed again when a force constant is scaled.
CONSTRAINT_K = 25000.0  # R08 (kJ/mol/nm²)
ANGLE_CAP = 250.0  # R17 (kJ/mol/rad²)
IMPROPER_CAP = 250.0
TYPE10_MAX_REF = 150.0  # a type-10 angle is never centred closer to 180° than this

# The term each action adds, and the rule it is added by.
ADDED = {
    "add_bond": ("bond", "S03"),
    "add_1_3_bond": ("bond", "R19"),
    "add_angle": ("angle", "S08"),
    "add_proper": ("proper", "R24"),
    "add_improper": ("improper", "R23"),
}
CHANGED = ("shift_ref", "scale_k", "set_type10")
ACTIONS = (*ADDED, *CHANGED, "remove_term", "add_exclusion")


@dataclass
class Action:
    """One change: what to do, the ID of the candidate it acts on, and why."""

    action: str
    target: str
    reason: str = ""


def estimate(candidates, candidate, kind, dihedral=None, sites=(), repair=False):
    """
    A new `Term` with the estimator's values (R07, R08, R16, R17, R23).

    A "bond" comes back as a constraint if its k is above 25 000, unless it
    ends in a virtual site (X04).

    Parameters
    ----------
    candidates : Candidates
    candidate : Candidate
        Where the term goes.
    kind : {"bond", "angle", "proper", "improper"}
    dihedral : Candidate, optional
        A dihedral that runs through the angle. The angle is then type 10 if
        at least 1 % of its AA distribution is at ≥ 140°.
    sites : iterable of str, optional
        The virtual sites of the topology.
    repair : bool, optional
        Make the angle type 10 whatever its AA distribution.
    """
    beads = list(candidate.beads)
    key = {
        "bond": "dist_tgts",
        "angle": "ang_tgts",
        "proper": "harm_dihed_tgts",
        "improper": "imp_dihed_tgts",
    }[kind]
    targets = {key: [beads]}
    if dihedral is not None:
        targets["imp_dihed_tgts"] = [list(dihedral.beads)]
    if repair:
        targets["res_bend_fraction"] = 0.0
    record = _estimate_bonded_from_dict(
        candidates.measured,
        **targets,
        outfile=None,
        as_terms=True,
        virtual_sites=sites,
    )[0]
    if repair:  # the estimator's note gives the AA distribution as the reason
        record["notes"] = [
            n for n in record["notes"] if not n.startswith("angle type set")
        ]
    return Term(**record)


def shift_ref(term, record):
    """
    The term with its reference moved against the CG-AA offset of its mean,
    same k (R35). `record` is its line of the last `compare_bonded`.
    """
    if term.kind in ("bond", "constraint"):
        ref = term.ref - record["delta"] / 10  # Å → nm
    elif term.kind == "angle":
        highest = TYPE10_MAX_REF if term.funct == 10 else 180.0
        ref = min(term.ref - record["delta"], highest)
    else:
        ref = (term.ref - record["delta"] + 180) % 360 - 180
    return replace(term, ref=ref)


def scale_k(term, record, sites=()):
    """
    The term with k · (σ_CG/σ_AA)² (R36), same reference. Caps and the
    constraint threshold apply as in the estimator (R08, R17, X04).
    """
    aa_sd = max(record["ref_sd"], 1e-6)  # 0 if it all falls in one bin
    k = term.k * (record["sd"] / aa_sd) ** 2
    if term.kind == "bond" and k > CONSTRAINT_K and not set(term.beads) & set(sites):
        note = f"turned into constraint because k={k:.1f}"
        return replace(term, kind="constraint", k=None, notes=[*term.notes, note])
    cap = {"bond": CONSTRAINT_K, "angle": ANGLE_CAP, "improper": IMPROPER_CAP}
    if k <= cap[term.kind]:
        return replace(term, k=k, capped_from=None)
    return replace(term, k=cap[term.kind], capped_from=k)


def set_angle_types(topology, candidates, iteration):
    """
    Give every angle the function type its dihedrals call for, in place.

    - Type 10 once a dihedral runs through it and at least 1 % of its AA
      distribution is at ≥ 140° (R16).
    - Type 1 again when no dihedral does any more (R40).

    Either switch estimates the angle again from the AA data, so an earlier
    shift or scaling of it is lost, and its comment says so. A type 10 set as a
    repair stays while a dihedral runs through the angle.
    """
    for n, term in enumerate(topology.terms):
        if term.kind != "angle":
            continue
        candidate = candidates.find(term.beads)
        if candidate is None:
            raise ValueError(f"{'-'.join(term.beads)} has no AA data: measure it first")
        through = topology.dihedrals_through(term.beads)
        if through and term.funct == 1 and "reaches_140" in candidate.tags:
            dihedral = candidates.find(through[0].beads)
            new = estimate(candidates, candidate, "angle", dihedral)
            rule, why = "R16", f"type 10, {dihedral.name} runs through it"
        elif not through and term.funct == 10:
            new = estimate(candidates, candidate, "angle")
            rule, why = "R40", "type 1, no dihedral runs through it any more"
        else:
            continue
        if any(c.rule in ("R35", "R36") for c in term.changes):
            why += "; estimated again from AA, earlier shifts and scalings are lost"
        new.changes = [*term.changes, Change(iteration, rule, why)]
        topology.terms[n] = new


def apply_step(actions, candidates, topology, comparison, iteration, stage=None):
    """
    A copy of the topology with all the actions applied: removals first, then
    changes, new terms and exclusions, and last the angle types.

    Parameters
    ----------
    actions : list of Action
    candidates : Candidates
    topology : Topology
        Not modified.
    comparison : list of dict or None
        `compare_bonded` of AA and the last CG run, for all candidates. Needed
        by `shift_ref` and `scale_k`.
    iteration : int
        The iteration the result is for, written next to each change.
    stage : int, optional
        The stage whose rules the step followed (`Policy`), by default the
        iteration's. The angles of stage 2 are the iteration-2 set (S07).
    """
    new = copy.deepcopy(topology)
    sites = [s.bead for s in new.sites]
    records = {r["term"]: r for r in comparison or ()}
    order = ("remove_term", *CHANGED, *ADDED, "add_exclusion")
    for a in sorted(actions, key=lambda a: order.index(a.action)):
        candidate = candidates[a.target]
        if a.action == "remove_term":
            new.remove(candidate.beads)
        elif a.action == "add_exclusion":
            change = Change(iteration, "R02", a.reason)
            new.add(Exclusion(candidate.beads, [change]))
        elif a.action in ADDED:
            kind, rule = ADDED[a.action]
            if a.action == "add_angle" and (stage or iteration) == 2:
                rule = "S07"
            term = estimate(candidates, candidate, kind, sites=sites)
            term.changes = [Change(iteration, rule, a.reason)]
            new.add(term)
        else:
            old = new.find(candidate.beads)
            if a.action == "shift_ref":
                term, rule = shift_ref(old, records[candidate.name]), "R35"
                digits = 3 if len(old.beads) == 2 else 2
                what = f"reference {old.ref:.{digits}f} -> {term.ref:.{digits}f}"
            elif a.action == "scale_k":
                term, rule = scale_k(old, records[candidate.name], sites), "R36"
                k = "constraint" if term.k is None else f"{term.k:.1f}"
                what = f"k {old.k:.1f} -> {k}"
            else:
                through = candidates.find(new.dihedrals_through(old.beads)[0].beads)
                term = estimate(candidates, candidate, "angle", through, repair=True)
                rule, what = "R16", "type 10 as a repair"
            reason = "; ".join(x for x in (what, a.reason) if x)
            term.changes = [*old.changes, Change(iteration, rule, reason)]
            new.terms[new.terms.index(old)] = term
    set_angle_types(new, candidates, iteration)
    return new
