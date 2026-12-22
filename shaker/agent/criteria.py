"""
Can the parameterization go on, does a run pass, and how does it end?

- Gates (G1–G3) stop before simulation time is spent on inputs that can't
  give a model.
- Criteria (C1–C5) judge one finished iteration.
- `outcome` gives the label: "accepted", "accepted_with_caveats",
  "not_acceptable", "needs_mapping" or "needs_review"; None while something
  isn't met yet and iterations and changes to make remain.

Everything is computed from stored data; the model never asserts it. Missing
data makes a check "unknown", never "pass". The "failed" label (a technical
failure after retries) needs the journal and is left to the orchestrator.
Oscillation is a policy rule (S16, M42), not a label.

Roadmap section 6b. Rule IDs are the rows of plans/rule-classification.md.
"""

import math
from dataclasses import dataclass, field
from pathlib import Path

import MDAnalysis as md
import numpy as np

from ..plot import _OC_WARN, _SASA_OK, _SASA_WARN
from .policy import MAX_ITERATIONS, Run
from .tags import is_off

SASA_OK, SASA_LIMIT = 100 * _SASA_OK, 100 * _SASA_WARN  # % from AA (S02, C2)
SASA_GAIN = 0.5  # points of % AA: a change that gains less didn't improve SASA (M33)
OC_LIMIT, OC_MARGIN = _OC_WARN, 0.67  # C3; a pass below the margin is a caveat (M33)
OVERLAP_FLOOR, OVERLAP_MARGIN = 0.50, 0.51  # C4 (M3, M33)
PLATEAU = 0.01  # C5
MAX_LINK = 10.0  # G3 (Å): neighbouring beads further apart are split by the box
REPLICATES = {"dev": 3, "production": 1}  # reruns of the final itp (M10)


def _production_ns():
    """Length of the shipped production run (ns), from its MDP."""
    mdp = Path(__file__).parents[1] / "data" / "mdps" / "prod.mdp"
    values = {}
    for line in mdp.read_text().splitlines():
        key, _, value = line.split(";")[0].partition("=")
        values[key.strip()] = value.strip()
    return int(values["nsteps"]) * float(values["dt"]) / 1000


PRODUCTION_NS = _production_ns()  # P15: only full production runs count


@dataclass
class Check:
    """
    One gate or criterion. `status` is "pass", "pass_justified" (C2 only),
    "fail" or "unknown". `terms` are the ones that fail it. A caveat makes
    the label "accepted_with_caveats"; a note only goes in the report.
    """

    id: str
    status: str
    message: str = ""
    terms: list = field(default_factory=list)
    caveats: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    @property
    def passed(self):
        return self.status in ("pass", "pass_justified")

    def __str__(self):
        return f"{self.id} {self.status}: {self.message}"


@dataclass
class Outcome:
    """The label (None: go on), why, and what the report has to say."""

    label: str | None
    message: str
    checks: list[Check]
    caveats: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)


def _sasa_text(sasa, what="SASA"):
    return f"{what} {sasa:.1f} % of AA"


# ------------------------------------------------------------------------ gates


def check_mapping(sasa, force_mapping=False):
    """
    G1 (S02): the mapped model's SASA, % of AA. Beyond 10 % a better mapping
    is needed, unless the user asked to go on (`force_mapping`, M11).
    """
    if sasa is None:
        return Check("G1", "unknown", "no SASA of the CG beads")
    text, off = _sasa_text(sasa, "mapped SASA"), abs(sasa - 100)
    if off <= SASA_OK:
        return Check("G1", "pass", text)
    if off <= SASA_LIMIT:
        return Check("G1", "pass", text, notes=[f"{text}: within 10 %, not 5 %"])
    if force_mapping:
        caveat = f"{text}: beyond 10 %, continued at the user's request"
        return Check("G1", "pass", text, caveats=[caveat])
    return Check("G1", "fail", f"{text}: beyond 10 %, a better mapping is needed")


def check_units(survey, units):
    """
    G2 (X01, X07): the rigid units and dummies can be built. Each dummy's
    frame must be one fragment, a 3-bead ring or a rigid unit, of at most 4
    beads, and no bead can be in two frames. A borderline unit is a caveat.

    A unit without a buildable frame stops `start_topology` (X02).

    units : what `rigid_units` returned, or None if it wasn't run.
    """
    if units is None:
        return Check("G2", "unknown", "rigid_units wasn't run")
    counted = [u for u in units if u["status"] != "flexible"]
    fragments = [set(r) for r in survey["rings"] if len(r) == 3]
    fragments += [set(u["beads"]) for u in counted]
    problems, owner = [], {}
    for dummy, frame in survey["dummies"].items():
        if len(frame) > 4:
            problems.append(f"{dummy}: a frame of {len(frame)} beads, at most 4 (O12)")
        elif set(frame) not in fragments:
            problems.append(
                f"{dummy}: its frame {'-'.join(frame) or '(none)'} isn't one "
                "fragment, a 3-bead ring or a rigid unit (O11)"
            )
        for bead in frame:
            if bead in owner:
                problems.append(f"{bead} is in the frames of {owner[bead]} and {dummy}")
            owner[bead] = dummy
    if problems:
        return Check("G2", "fail", "; ".join(problems))
    caveats = [
        f"rigid unit {'-'.join(u['beads'])} is borderline: largest pair sd "
        f"{u['max_sd']:.2f} Å"
        for u in counted
        if u["status"] == "borderline"
    ]
    message = f"{len(counted)} rigid units, {len(survey['dummies'])} dummies"
    return Check("G2", "pass", message, caveats=caveats)


def check_inputs(structure, mapping, resname, universe, survey):
    """
    G3: every mapped atom is in the AA structure, and the molecules are whole
    in the mapped trajectory (no neighbouring beads more than 10 Å apart).

    structure : the AA structure (path).
    universe : the mapped trajectory (`cg_mapped.gro/.xtc`), or None.
    """
    if universe is None:
        return Check("G3", "unknown", "no mapped trajectory")
    residues = md.Universe(str(structure)).select_atoms(f"resname {resname}").residues
    if len(residues) == 0:
        return Check("G3", "fail", f"no residue named {resname} in {structure}")
    names = set(residues[0].atoms.names)
    missing = [
        f"{bead}: {', '.join(absent)}"
        for bead, info in mapping[resname].items()
        if (absent := [a for a in info["atoms"] if a not in names])
    ]
    if missing:
        message = f"mapped atoms not in the AA structure ({'; '.join(missing)})"
        return Check("G3", "fail", message)

    pairs = [tuple(link["beads"]) for link in survey["links"]]
    first, second = [], []
    for residue in universe.select_atoms(f"resname {resname}").residues:
        index = {atom.name: atom.ix for atom in residue.atoms}
        first += [index[a] for a, _ in pairs]
        second += [index[b] for _, b in pairs]
    if not first or len(universe.trajectory) == 0:
        return Check("G3", "unknown", "no neighbouring beads in the mapped trajectory")
    longest = np.zeros(len(first))
    for _ in universe.trajectory:
        xyz = universe.atoms.positions
        longest = np.maximum(longest, np.linalg.norm(xyz[first] - xyz[second], axis=1))
    worst = {}
    for k, distance in enumerate(longest):
        pair = "-".join(pairs[k % len(pairs)])
        worst[pair] = max(worst.get(pair, 0.0), distance)
    split = [f"{pair} up to {d:.0f} Å" for pair, d in worst.items() if d > MAX_LINK]
    if split:
        message = (
            f"molecules split by the box in the mapped trajectory ({', '.join(split)}); "
            "make them whole first"
        )
        return Check("G3", "fail", message, terms=list(worst))
    return Check("G3", "pass", "inputs complete, molecules whole")


# --------------------------------------------------------------------- criteria


def criteria(candidates, runs, changes_left=True):
    """
    C1–C5 for the last run, in order.

    candidates : Candidates
        Everything the comparisons cover.
    runs : list of Run
        Every iteration so far, in order. C2 and C5 leave out the runs that
        the orchestrator went back past (M48), unless it is the last run.
    changes_left : bool
        False when no allowed change is left to make after the last run: then
        C5 holds, as running the same itp again would only repeat it (M38),
        and SASA within 10 % counts as justified once C1, C3 and C4 have held
        (M41).
    """
    runs = [run for run in runs[:-1] if run.undone is None] + list(runs[-1:])
    i = len(runs) - 1
    return [
        _stability(runs[i]),
        _sasa(candidates, runs, i, changes_left),
        _terms(candidates, runs[i]),
        _overlap(runs[i]),
        _plateau(runs, i, changes_left),
    ]


def _stability(run):
    """C1: every stage finished, no LINCS warnings, no crash files."""
    if run.result is None:
        return Check("C1", "unknown", "no runSim result")
    problems = [
        f"{stage}: {', '.join(r['flags'])}"
        for stage, r in run.result["stages"].items()
        if r.get("flags")
    ]
    if problems:
        return Check("C1", "fail", "; ".join(problems))
    production = run.result["stages"].get("prod") or {}
    if None in (production.get("nsteps"), production.get("dt")):
        return Check("C1", "unknown", "no production stage")
    ns = production["nsteps"] * production["dt"] / 1000
    if ns < PRODUCTION_NS and not math.isclose(ns, PRODUCTION_NS):
        message = (
            f"a production of {ns:g} ns, shorter than the shipped "
            f"{PRODUCTION_NS:g} ns (P15)"
        )
        return Check("C1", "unknown", message)
    return Check("C1", "pass", "every stage finished cleanly")


def _sasa(candidates, runs, i, changes_left=True):
    """
    C2: SASA within 5 % of AA; within 10 % only if no change improves it any
    more (M1), once C1, C3 and C4 have held: either no allowed change is left
    to make (M41), or there were at least two changes to the model since they
    first held and neither of the last two brought SASA more than 0.5 points
    of % AA closer to AA than the iteration before it (M33).

    Every change is taken to have passed the policy, as the orchestrator only
    applies steps that do.
    """
    sasa = runs[i].sasa
    if sasa is None:
        return Check("C2", "unknown", "no SASA of the CG run")
    text, off = _sasa_text(sasa), abs(sasa - 100)
    if off <= SASA_OK:
        return Check("C2", "pass", text)
    if off > SASA_LIMIT:
        return Check("C2", "fail", f"{text}: beyond 10 %")

    held = [
        j
        for j in range(i + 1)
        if all(
            check.passed
            for check in (
                _stability(runs[j]),
                _terms(candidates, runs[j]),
                _overlap(runs[j]),
            )
        )
    ]
    if not held:
        message = f"{text}: within 10 % only counts once C1, C3 and C4 hold"
        return Check("C2", "fail", message)
    if not changes_left:
        caveat = f"{text}: within 10 %, not 5 %; no allowed change is left to make"
        return Check("C2", "pass_justified", text, caveats=[caveat])
    changes = [
        j for j in range(held[0] + 1, i + 1) if runs[j].topology != runs[j - 1].topology
    ]
    if len(changes) < 2:
        message = (
            f"{text}: within 10 % needs two changes after C1, C3 and C4 first held "
            f"(iteration {held[0] + 1}); there were {len(changes)}"
        )
        return Check("C2", "fail", message)
    gains = {}
    for j in changes[-2:]:
        before, after = runs[j - 1].sasa, runs[j].sasa
        if before is None or after is None:
            missing = j if before is None else j + 1
            return Check("C2", "unknown", f"no SASA of iteration {missing}")
        gains[j + 1] = abs(before - 100) - abs(after - 100)
    better = {n: g for n, g in gains.items() if g > SASA_GAIN}
    if better:
        n, gain = next(iter(better.items()))
        message = f"{text}: iteration {n} brought it {gain:.1f} points closer; go on"
        return Check("C2", "fail", message)
    iterations = " and ".join(map(str, gains))
    caveat = (
        f"{text}: within 10 %, not 5 %; the last two changes (iterations "
        f"{iterations}) didn't bring it closer"
    )
    return Check("C2", "pass_justified", text, caveats=[caveat])


def _exempt(candidates, candidate, topology):
    """Why a term doesn't count in C3, or None; the first reason that applies."""
    if "multimodal" in candidate.tags and candidate.kind != "dihedral":
        return "multimodal (R33)"
    term = topology.find(candidate.beads)
    if "alternative" in candidate.tags and term is None:
        return "an alternative to a failing term (S11), with no term yet"
    if topology.is_inside_unit(candidate.beads) and not (
        term is not None and term.kind == "improper"
    ):
        return "inside a rigid unit (X10)"
    if candidate.kind == "angle" and topology.is_constraint_triangle(candidate.beads):
        return "inside a constraint triangle (R18)"
    if (angle := candidates.near_linear_angle(candidate)) is not None:
        return f"its angle {angle.name} is near-linear (R33)"
    return None


def judge(candidates, candidate, record, topology):
    """
    How C3 judges one term in a run, as (status, why):

    - "failing": ✗ or `mean-off`; a multimodal term by its OC only, as the
      mean of a multimodal term isn't a target (R32, M49);
    - "exempt": it would fail, but doesn't count; `why` says what exempts it;
    - "margin": it passes below OC 0.67, a caveat;
    - "pass"; `why` names an exemption if one applies all the same.

    record : its `compare_bonded` record in the run, with a finite OC.
    topology : the run's.
    """
    why = _exempt(candidates, candidate, topology)
    oc_only = "multimodal" in candidate.tags or candidates.near_linear_angle(candidate)
    off = record["status"] == "✗" if oc_only else is_off(record)
    if why is not None:
        return ("exempt" if off else "pass"), why
    if off:
        return "failing", None
    if round(record["oc"], 2) < OC_MARGIN:
        return "margin", "within 0.02 of the limit"
    return "pass", None


def _terms(candidates, run):
    """
    C3: every term ✓ or ⚠ (OC ≥ 0.65) and not `mean-off`; a multimodal
    dihedral by its OC only (M49). Exempt, and a caveat if they fail:
    multimodal angles and distances (✗ only), dihedrals with a near-linear
    angle of their own (✗ only, M49), terms inside a built rigid unit except
    a hinge's improper (M32), angles inside a triangle of three constraints
    (M40), and alternatives measured for S11 while the topology has no term
    on them (M47). A pass below OC 0.67 is a caveat.
    """
    if run.comparison is None:
        return Check("C3", "unknown", "no comparison with AA")
    records = {r["term"]: r for r in run.comparison}
    failing, missing, caveats = [], [], []
    for c in candidates:
        record = records.get(c.name)
        if record is None or not np.isfinite(record["oc"]):
            missing.append(c.name)
            continue
        status, why = judge(candidates, c, record, run.topology)
        label = f"{c.name} OC {record['oc']:.2f}"
        label += " mean-off" if record["mean_off"] else ""
        if status == "failing":
            failing.append(c.name)
        elif status == "exempt":
            caveats.append(f"{label}: exempt, {why}")
        elif status == "margin":
            caveats.append(f"{label}: {why}")
    if failing:
        terms = "term" if len(failing) == 1 else "terms"
        message = f"{len(failing)} {terms} ✗ or mean-off: {', '.join(failing)}"
        return Check("C3", "fail", message, terms=failing, caveats=caveats)
    if missing:
        message = f"no comparison for {', '.join(missing)}"
        return Check("C3", "unknown", message, terms=missing)
    return Check("C3", "pass", "every term judged ✓ or ⚠", caveats=caveats)


def _overlap(run):
    """C4: mean OC of the overlap matrix ≥ 0.50; a caveat below 0.51."""
    if run.overlap is None:
        return Check("C4", "unknown", "no overlap matrix")
    text = f"mean overlap {run.overlap:.3f}"
    if run.overlap < OVERLAP_FLOOR:
        return Check("C4", "fail", f"{text}, below {OVERLAP_FLOOR:.2f}")
    if run.overlap < OVERLAP_MARGIN:
        return Check("C4", "pass", text, caveats=[f"{text}: within 0.01 of the floor"])
    return Check("C4", "pass", text)


def _plateau(runs, i, changes_left=True):
    """
    C5: the mean overlap improved by less than 0.01 over the iteration before,
    or no change is left to make (M38). It never overrides another criterion:
    `outcome` needs all five (S12).
    """
    if not changes_left:
        return Check("C5", "pass", "no change left to make")
    if i == 0:
        return Check("C5", "unknown", "no earlier iteration to compare with")
    before, after = runs[i - 1].overlap, runs[i].overlap
    if before is None or after is None:
        return Check("C5", "unknown", "no mean overlap for this or the last iteration")
    gain = after - before
    if gain < PLATEAU:
        return Check("C5", "pass", f"mean overlap {gain:+.3f}")
    return Check("C5", "fail", f"mean overlap {gain:+.3f}: still improving")


# ---------------------------------------------------------------------- outcome


def outcome(
    gates, candidates, runs, replicates=(), profile="production", changes_left=True
):
    """
    The label after the last run.

    gates : list of Check
        G1–G3.
    candidates : Candidates
    runs : list of Run
        Every iteration so far, in order.
    replicates : list of dict
        `runSim` results of reruns of the last itp on separate cores, once
        C1–C5 pass. C1 has to hold in all of them (M10).
    profile : {"production", "dev"}
        1 or 3 reruns.
    changes_left : bool
        False when no allowed change is left to make after the last run. C5
        then holds (M38), SASA within 10 % counts as justified (M41), and a
        criterion that still fails ends the run with "not_acceptable" at
        once, as at the iteration limit (M39). The
        orchestrator checks this with the policy, not on the decider's word:
        no action allowed on a failing term or its alternatives, and each
        alternative measured and rejected (S11).

    Returns
    -------
    Outcome
        Its label is None while something isn't met, including the reruns,
        and iterations and changes to make remain.
    """
    failed = [g for g in gates if not g.passed]
    mapping = [g for g in failed if g.id == "G1" and g.status == "fail"]
    if mapping:
        return Outcome("needs_mapping", mapping[0].message, gates)
    if failed:
        return Outcome("needs_review", "; ".join(map(str, failed)), gates)
    if not runs:
        return Outcome(None, "no run yet", gates)

    checks = criteria(candidates, runs, changes_left)
    caveats = [c for check in (*gates, *checks) for c in check.caveats]
    notes = [n for check in (*gates, *checks) for n in check.notes]
    if all(check.passed for check in checks):
        reruns = [_stability(Run(runs[-1].topology, result=r)) for r in replicates]
        unstable = [r for r in reruns if r.status == "fail"]
        needed = REPLICATES[profile]
        if unstable:
            message = f"a rerun of the final itp: {unstable[0].message}"
            checks[0] = Check("C1", "fail", message)
        elif sum(r.passed for r in reruns) < needed:
            times = "once" if needed == 1 else f"{needed} times"
            message = f"C1–C5 pass: rerun the final itp {times} (M10)"
            return Outcome(None, message, checks, caveats, notes)
        else:
            if profile == "production":
                notes.append("production profile: C1 checked in one rerun only (M10)")
            label = "accepted_with_caveats" if caveats else "accepted"
            return Outcome(label, "C1–C5 pass", checks, caveats, notes)

    open_checks = [check for check in checks if not check.passed]
    message = "; ".join(map(str, open_checks))
    if len(runs) >= MAX_ITERATIONS:
        message = (
            f"the limit of {MAX_ITERATIONS} iterations is reached (S10); {message}"
        )
        return Outcome("not_acceptable", message, checks, caveats, notes)
    if not changes_left:
        message = f"no allowed change is left to make (M39); {message}"
        return Outcome("not_acceptable", message, checks, caveats, notes)
    return Outcome(None, message, checks, caveats, notes)


# ------------------------------------------------------------- the itp to use


def itp_to_use(candidates, runs):
    """
    The iteration (from 1) whose itp to use when a run ends without being
    accepted (U): the last stable one, unless an earlier stable one is
    clearly better; None if no run was stable. Stable: no crash or LINCS
    warnings in its own run or its reruns, and not gone back past (M48).

    Clearly better than the last stable run, by the margins the criteria use
    (M33, C5), so that noise doesn't decide:

    - its SASA is in the same band (within 5 %, within 10 %, beyond) or a
      better one, and C4 doesn't go from pass to fail;
    - and it fixes more of the last stable run's failing terms than it breaks
      (fixed: OC ≥ 0.67 and not off; broken: failing in it, not in the last
      stable run), or, with the same failing terms, its SASA is in a better
      band or its mean overlap is at least 0.01 higher.

    Of several, the fewest failing terms, then the highest mean overlap, then
    the later one.
    """
    stable = [n for n, r in enumerate(runs, 1) if r.stable and r.undone is None]
    if not stable:
        return None
    last = _standing(candidates, runs[stable[-1] - 1])
    better = []
    for n in stable[:-1]:
        found = _standing(candidates, runs[n - 1])
        if _clearly_better(found, last):
            better.append((len(found["failing"]), -found["overlap"], -n))
    return -min(better)[2] if better else stable[-1]


def _band(sasa):
    """0 within 5 % of AA, 1 within 10 %, 2 beyond (C2)."""
    off = abs(sasa - 100)
    return 0 if off <= SASA_OK else 1 if off <= SASA_LIMIT else 2


def _standing(candidates, run):
    """What `itp_to_use` compares, or None when a run lacks the data."""
    c3 = _terms(candidates, run)
    if c3.status == "unknown" or None in (run.sasa, run.overlap):
        return None
    return {
        "failing": set(c3.terms) if c3.status == "fail" else set(),
        "records": {r["term"]: r for r in run.comparison},
        "band": _band(run.sasa),
        "overlap": run.overlap,
    }


def _clearly_better(found, last):
    """Whether one run is clearly better than the last stable one (U)."""
    if found is None or last is None or found["band"] > last["band"]:
        return False
    if last["overlap"] >= OVERLAP_FLOOR > found["overlap"]:
        return False
    if found["failing"] == last["failing"]:
        gain = round(found["overlap"] - last["overlap"], 3)
        return found["band"] < last["band"] or gain >= PLATEAU
    fixed = [
        name
        for name in last["failing"] - found["failing"]
        if (r := found["records"].get(name)) is not None
        and np.isfinite(r["oc"])
        and round(r["oc"], 2) >= OC_MARGIN
        and not is_off(r)
    ]
    return len(fixed) > len(found["failing"] - last["failing"])
