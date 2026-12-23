"""
What a language model sees at D3, the one decision it takes (M62;
plans/phase4-plan.md, decision O).

`prompt(question)` gives the system prompt and the user prompt: the
decision's instructions (``prompts/``) and a digest of the `Question`. Code
writes every line of a digest from the question's policy: the candidates, the
topology so far and the runs. The model picks candidates by ID. Tags, how C3
judges each term and the actions the policy allows are shown, so the model
doesn't apply the thresholds itself (in Phase 0, tags were worth 20–40 points
of accuracy). A digest names beads and terms, never a file or a path.

Rule IDs (R.., S.., X..) are the rows of plans/rule-classification.md.
"""

import hashlib
import math
from itertools import pairwise
from pathlib import Path

from .criteria import criteria, judge
from .deciders import _targets, rejection, rejections, stuck
from .policy import MAX_ITERATIONS, _changes, _said

PROMPTS = Path(__file__).parent / "prompts"
STAGES = {
    3: (
        "every kind of term where the runs show a need, skip-bead (R28) and multimodal "
        "(R32) terms included; propers only on torsions with sharp minima (R24)"
    ),
    4: "as stage 3, and propers on borderline torsions too, with a reason (R24)",
}
MARKS = {"pass": "✓", "pass_justified": "✓*", "fail": "✗", "unknown": "?"}


def prompt(question):
    """The system prompt and the user prompt (instructions, then the digest)."""
    system = (PROMPTS / "system.md").read_text()
    instructions = (PROMPTS / "D3.md").read_text().strip()
    return system.strip(), f"{instructions}\n\n---\n\n{digest(question)}"


def prompts_sha256():
    """One hash of the system prompt and D3's instructions, as run records keep it."""
    sha = hashlib.sha256()
    for name in ("system", "D3"):
        sha.update((PROMPTS / f"{name}.md").read_bytes())
    return sha.hexdigest()


def digest(question):
    """What the model is shown about the molecule at D3."""
    if question.point != "D3":
        raise ValueError(f"A model isn't asked at {question.point}: the rules are")
    policy, found = question.policy, question.policy.candidates
    records = _records(policy)
    last = policy.kept[-1]
    checks = criteria(found, policy.kept)
    c3 = checks[2]
    failing = set(c3.terms) if c3.status == "fail" else set()
    s08 = {c.id for c in _targets(policy, records)[1]} if records else set()
    rows = []
    for c in found:
        record, term = records.get(c.name), policy.topology.find(c.beads)
        if record is None and term is None:
            continue
        status = "-"
        if record is not None and math.isfinite(record["oc"]):
            judged, why = judge(found, c, record, last.topology)
            status = {
                "failing": "FAILING",
                "exempt": f"exempt: {why}",
                "margin": "near the limit",
            }.get(judged, "-")
        tags = [_tag(policy, c, t) for t in c.tags]
        tags += ["optional_fix"] if c.id in s08 else []  # S08
        rows.append(
            (
                c.id,
                c.kind,
                c.name,
                _term(term, policy, c.beads),
                _pm(c.aa, _digits(c)),
                *_cg(record, _digits(c)),
                status,
                ", ".join(tags) or "-",
                ", ".join(policy.allowed(c.id)) or "-",
            )
        )
    head = ("id", "kind", "beads", "term", "AA", "CG", "OC", "CG mean off?")
    head += ("C3", "tags", "actions the policy allows")
    warnings = policy.check([]).warnings
    parts = [
        _header(policy),
        _situation(question, policy),
        _constructions(policy),
        _topology(policy),
        "Policy warnings on the current topology:\n"
        + "\n".join(f"- {w}" for w in warnings)
        if warnings
        else "",
        (
            "Comparison with the mapped AA reference (pairs in Å, angles and dihedrals in °; "
            f"CG: iteration {_number(policy, last)}):\n" + _table(head, rows)
        )
        if records
        else "The last run has no comparison with AA.\n" + _table(head, rows),
        _stuck(policy, records, failing),
        _results(policy, last, checks),
        _history(policy),
        _failing_ocs(policy, failing),
    ]
    return "\n\n".join(part for part in parts if part)


# ---------------------------------------------------------------- sections


def _header(policy):
    n, stage = policy.iteration, policy.stage
    text = (
        f"Molecule {policy.topology.resname}, iteration {n} of {MAX_ITERATIONS}: the step "
        f"for the next run. Stage {stage}: {STAGES.get(stage, STAGES[4])}."
    )
    if stage > n:
        text += (
            f" Nothing was left at iteration {n}'s own stage, so stage {stage}'s "
            "changes are allowed now (M44, M45)."
        )
    return text


def _situation(q, policy):
    """What is special about this step: a repair, a step after going back, the last question."""
    lines = []
    if policy.repairing:
        lines.append(
            "The last run was unstable (it crashed or had LINCS warnings). The default "
            "step is a repair alone: type 10 (set_type10) where the policy allows it."
        )
    undone = [n for n, run in enumerate(policy.runs, 1) if run.undone is not None]
    if undone:
        to = policy.runs[undone[-1] - 1].undone
        lines.append(
            f"After an unstable run that no repair fixed, the pipeline went back to "
            f"iteration {to}'s itp (M48): iterations {', '.join(map(str, undone))} are "
            "undone. They count towards the limit of iterations, but the rules no longer "
            "read them, and the step starts from the itp gone back to. No step may build "
            "an undone itp again (S16): a single change of an undone run isn't made "
            "again, and several come back one at a time."
        )
    if q.nothing_left:
        lines.append(
            "The rules have no change left to make, and a criterion still fails (M50). "
            "The run ends `not_acceptable` unless you propose a step the policy accepts; "
            "`no_change` ends it now."
        )
    return "\n\n".join(lines)


def _constructions(policy):
    """The rigid units, dummies and constraint triangles: built or fixed by code."""
    topology, found = policy.topology, policy.candidates
    lines = []
    for unit in topology.units:
        text = (
            f"- Rigid unit {'-'.join(unit['beads'])} ({unit.get('status', 'rigid')}): "
            f"a {unit.get('kind', 'frame')} on {'-'.join(unit.get('frame', ()))} held by "
            f"constraints, with {', '.join(unit.get('sites', ())) or 'no other bead'} as "
            "virtual sites."
        )
        if unit.get("worst_max") is not None and unit.get("sites"):
            text += (
                f" Its virtual sites are at most {unit['worst_max']:.2f} Å from their "
                "AA positions."
            )
        text += (
            " The terms inside it are fixed by the construction: no action changes them, "
            "and they don't count in C3 (X10)"
        )
        text += (
            "; the hinge's improper keeps it flat, and it does count."
            if unit.get("kind") == "hinge"
            else "."
        )
        lines.append(text)
    for dummy, frame in (found.survey.get("dummies") or {}).items():
        lines.append(
            f"- Dummy {dummy}: a virtual site placed from {'-'.join(frame)}, with no "
            "interactions of its own (X08)."
        )
    linked = {tuple(link["dummies"]) for link in found.survey.get("dummy_links") or ()}
    for pair in sorted(linked):
        lines.append(
            f"- Two rigid fragments joined only through their dummies {'-'.join(pair)} "
            "(X08): the dummy bond, one linking angle per fragment, and the torsion "
            "with its two angles once its minima allow it (R24). The beads of the two "
            "fragments are excluded from each other (R03)."
        )
    triangle = [
        c.id
        for c in found
        if c.kind == "angle" and topology.is_constraint_triangle(c.beads)
    ]
    if triangle:
        lines.append(
            "- Angles inside a triangle of three constraints are fixed by it: no angle "
            f"term goes there (R18), and they don't count in C3 (M40): {', '.join(triangle)}."
        )
    if not lines:
        return ""
    return "Constructions (built or fixed by code; not a decision):\n" + "\n".join(
        lines
    )


# What made each change, in the words of the actions and the Constructions
# section: a model doesn't know the rule IDs that `Change` records. A rule not
# here is shown by its ID.
CHANGES = {
    "S03": "add_bond",
    "S07": "add_angle",
    "S08": "add_angle",
    "R19": "add_1_3_bond",
    "R24": "add_proper",
    "R23": "add_improper",
    "R35": "shift_ref",
    "R36": "scale_k",
    "R16": "type 10",
    "R40": "type 1",
    "R02": "add_exclusion",
    "X02": "rigid unit",
    "X03": "rigid unit",
    "X08": "joins the fragments",
}


def _change(change):
    return CHANGES.get(change.rule, change.rule)


def _topology(policy):
    topology, found = policy.topology, policy.candidates
    if not topology.terms:
        return "Current topology: no bonded terms yet."
    # the "added" column only when some term records where it came from
    rows, origins = [], any(t.changes for t in topology.terms)
    for t in topology.terms:
        c = found.find(t.beads)
        row = (c.id if c else "-", t.kind, "-".join(t.beads), t.funct, *_values(t))
        if origins:
            added = "-"
            if t.changes:
                first, final = t.changes[0], t.changes[-1]
                added = f"iteration {first.iteration} ({_change(first)})"
                if final is not first:
                    added += (
                        f"; changed at iteration {final.iteration} ({_change(final)})"
                    )
            row += (added,)
        rows.append(row)
    head = ("id", "term", "beads", "type", "reference", "k")
    head += ("added",) if origins else ()
    text = "Current topology:\n" + _table(head, rows)
    if topology.sites:
        text += "\nVirtual sites: " + "; ".join(
            f"{s.bead} from {'-'.join(s.frame)}" for s in topology.sites
        )
    if topology.exclusions:
        text += "\nExclusions: " + ", ".join(
            "-".join(e.beads) for e in topology.exclusions
        )
    return text


def _stuck(policy, records, failing):
    """The failing terms the fix order can't act on, and their alternatives (S11)."""
    if not records or not failing:
        return ""
    found, lines = policy.candidates, []
    for c in stuck(policy):
        r = records[c.name]
        why = rejection(policy, c, short=True)
        lines.append(f"- {c.id} {c.name} ({r['status']} OC {r['oc']:.2f}): {why}")
        for name, why in rejections(policy, c, short=True).items():
            a = found.find(name.split("-"))
            lines.append(f"  - alternative {a.id + ' ' if a else ''}{name}: {why}")
    if not lines:
        return ""
    return (
        "Failing terms with no allowed action of their own, and up to 3 alternatives for "
        "each (S11). Code wrote the reasons:\n" + "\n".join(lines)
    )


def _results(policy, last, checks):
    n = _number(policy, last)
    stable = {True: "stable", False: "UNSTABLE", None: "unknown"}[last.stable]
    sasa = "-" if last.sasa is None else f"{last.sasa:.1f} % of AA"
    overlap = "-" if last.overlap is None else f"{last.overlap:.3f}"
    return (
        f"Run of iteration {n}: {stable}; SASA {sasa}; mean overlap of all bead pairs "
        f"{overlap}.\nCriteria (computed by code):\n"
        + "\n".join(f"- {c}" for c in checks)
    )


def _history(policy):
    """One line per iteration: its change, stability, SASA, overlap and C1–C5."""
    found, runs, rows = policy.candidates, policy.runs, []
    for i, run in enumerate(runs):
        if i == 0:
            two = sum(len(t.beads) == 2 for t in run.topology.terms)
            change = f"{two} bonds and constraints"
        else:
            base = _base(found, runs, i)
            said = [
                _said(change, id)
                for id, changes in _changes(found, base.topology, run.topology)
                for change in sorted(changes)
            ]
            change = "; ".join(said) or "no change to a candidate's term"
        marks = []
        for check in criteria(found, runs[: i + 1]):
            mark = MARKS.get(check.status, "?")
            if check.id == "C3" and check.status == "fail":
                mark += f"({len(check.terms)})"
            marks.append(f"{check.id}{mark}")
        stable = {True: "yes", False: "no", None: "-"}[run.stable]
        sasa = "-" if run.sasa is None else f"{run.sasa:.1f}"
        overlap = "-" if run.overlap is None else f"{run.overlap:.3f}"
        note = "" if run.undone is None else f"undone (went back to {run.undone})"
        rows.append(
            (i + 1, change, stable, sasa, overlap, " ".join(marks), note or "-")
        )
    head = (
        "iteration",
        "change",
        "stable",
        "SASA % AA",
        "mean overlap",
        "C1–C5",
        "note",
    )
    return (
        "History (C3 ✗(n): n failing terms; ✓*: SASA within 10 % counted as justified):\n"
        + _table(head, rows)
    )


def _failing_ocs(policy, failing):
    if not failing:
        return ""
    found, lines = policy.candidates, []
    for c, name in sorted(
        ((found.find(name.split("-")), name) for name in failing),
        key=lambda pair: pair[0].id,
    ):
        ocs = []
        for run in policy.runs:
            record = next((r for r in run.comparison or () if r["term"] == name), None)
            ocs.append("-" if record is None else f"{record['oc']:.2f}")
        lines.append(f"- {c.id} {name}: {' '.join(ocs)}")
    return "OC of each failing term in each iteration, in order:\n" + "\n".join(lines)


# ---------------------------------------------------------------- helpers


def _table(head, rows):
    lines = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    lines += ["| " + " | ".join(str(x) for x in row) + " |" for row in rows]
    return "\n".join(lines)


def _pm(aa, digits):
    return f"{aa['mean']:.{digits}f} ± {aa['sd']:.{digits}f}"


def _digits(c):
    return 2 if c.kind == "pair" else 1


def _records(policy):
    return {r["term"]: r for r in policy.comparison or ()}


def _cg(record, digits):
    """CG mean ± sd, OC with its mark, mean off; dashes without a record."""
    if record is None:
        return "-", "-", "-"
    return (
        _pm(record, digits),
        f"{record['oc']:.2f} {record['status']}",
        "yes" if record["mean_off"] else "no",
    )


def _number(policy, run):
    return next(n for n, r in enumerate(policy.runs, 1) if r is run)


def _term(term, policy, beads):
    """The term's kind and type; a type-10 angle names the dihedrals through it."""
    topology = policy.topology
    if term is None:
        return "(unit)" if topology.is_inside_unit(beads) else "-"
    text = f"{term.kind} type {term.funct}"
    if term.kind == "angle" and term.funct == 10:
        through = [
            _id(policy.candidates, t.beads)
            for t in topology.dihedrals_through(term.beads)
        ]
        text += f", through {', '.join(through)}" if through else ""
    return text


def _tag(policy, c, tag):
    """
    A D3 tag, spelled as in D2, and "link" (a term through a dummy) as what
    it does; a skip-bead angle also names the chain angles it spans (R30),
    leaving out those a rigid unit or a constraint triangle fixes.
    """
    if tag != "skip_bead":
        return {"near-linear": "near_linear", "link": "joins_fragments"}.get(tag, tag)
    text, topology = _skips(policy.candidates, c), policy.topology
    if c.kind == "angle":
        spans = [
            x.id
            for x in policy.candidates.spanned(c)
            if not topology.is_inside_unit(x.beads)
            and not topology.is_constraint_triangle(x.beads)
        ]
        text += f" (spans {','.join(spans)})" if spans else ""
    return text


def _skips(found, c):
    """
    A skip-bead term's tag (R28): the beads it skips, "skips B" for A-C-D. Not
    "skip_bead", which a model could read as an instruction.
    """
    near = found.survey["neighbours"]
    skipped = [
        m
        for x, y in pairwise(c.beads)
        if y not in near[x]
        for m in near[x]
        if m in near[y] and m not in c.beads
    ]
    return f"skips {','.join(dict.fromkeys(skipped))}" if skipped else "skips a bead"


def _id(found, beads):
    """A term's candidate ID, or its beads when it has none."""
    c = found.find(beads)
    return c.id if c is not None else "-".join(beads)


def _values(t):
    """A term's reference and k, as the table shows them."""
    if t.kind == "proper":
        f = t.fourier or []
        if len(f) == 1:
            return (
                f"phase {f[0]['phase']:.0f}°, multiplicity {f[0]['mult']}",
                f"{f[0]['k']:.1f}",
            )
        return f"{len(f)} Fourier terms", "-"
    unit = " nm" if t.kind in ("bond", "constraint") else "°"
    digits = 3 if t.kind in ("bond", "constraint") else 1
    ref = f"{t.ref:.{digits}f}{unit}"
    if t.kind == "constraint":
        return ref, "-"
    k = f"{t.k:.0f}"
    if t.capped_from:
        k += f" (capped from {t.capped_from:.0f})"
    return ref, k


def _base(found, runs, i):
    """
    The run that run `i`'s step started from: the one before it, unless that
    one was undone, then the run gone back to (M48). After two go-backs to
    the same run, whichever topology the step changed least.
    """
    before = runs[i - 1]
    if before.undone is None:
        return before
    to = runs[before.undone - 1]
    if runs[i].undone != before.undone:
        return to
    return min(
        (before, to),
        key=lambda run: len(_changes(found, run.topology, runs[i].topology)),
    )
