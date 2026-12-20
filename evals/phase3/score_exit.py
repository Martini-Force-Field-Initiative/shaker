"""
Phase 3 step 6: the exit's scores per 7b, from each molecule's summary.json.

Usage: score_exit.py OUT [MOL ...]   print the tables as markdown (default: the six of J)

Per molecule (roadmap 7b): the label; C1 in the reruns of the final itp; SASA %
of AA, C3 and mean OC of the last run; iterations, wall time, decisions and
re-asks (the RulesDecider makes no model calls). Then each molecule's
iterations, the terms still failing with why the rules didn't act on them
(S11), and the caveats. The reference itps' metrics are context only (M4).
"""

import json
import sys
from pathlib import Path

MOLECULES = ("1MNA", "GPC", "TPP", "LTRP", "NAPH", "2T")


def _check(summary, id):
    return next((c for c in summary["checks"] if c["id"] == id), None)


def _reruns(summary):
    """'3/3' per set of reruns, in order: a set that crashed is followed by another."""
    sets = [
        f"{sum(bool(r['ok']) for r in s['runs'])}/{len(s['runs'])}"
        for s in summary["reruns"]
    ]
    return ", then ".join(sets) or "none"


def _c3(summary):
    c3 = _check(summary, "C3")
    if c3 is None:
        return "–"
    text = c3["status"]
    if c3["status"] == "fail":
        n = len(c3["terms"])
        text += f": {n} term{'' if n == 1 else 's'}"
    if c3["caveats"]:
        text += f" ({len(c3['caveats'])} caveats)"
    return text


def _number(x, digits):
    return "–" if x is None else f"{x:.{digits}f}"


def _time(seconds):
    minutes = round(seconds / 60)
    return f"{minutes // 60}:{minutes % 60:02d}"


def table(summaries):
    header = (
        "| molecule | label | C1 in the reruns | SASA % AA (C2) | C3 | mean OC | "
        "iterations | wall time (h:mm) | decisions (re-asks) |"
    )
    rows = [header, "|---|---|---|---|---|---|---|---|---|"]
    for mol, s in summaries.items():
        if s is None:
            rows.append(f"| {mol} | not finished | | | | | | | |")
            continue
        last = s["history"][-1] if s["history"] else {}
        c2 = _check(s, "C2")
        rows.append(
            f"| {mol} | `{s['label']}` | {_reruns(s)} | "
            f"{_number(last.get('sasa_pct'), 1)} ({c2['status'] if c2 else '–'}) | "
            f"{_c3(s)} | {_number(last.get('overlap_mean_oc'), 3)} | "
            f"{s['iterations']} | {_time(s['wall_s'])} | "
            f"{s['decisions']} ({s['re_asks']}) |"
        )
    return "\n".join(rows)


def details(mol, s):
    lines = [f"### {mol}", "", f"{s['message']}", ""]
    lines += [
        "| iteration | made by | actions | stable | SASA % AA | mean OC | C3 failing |",
        "|---|---|---|---|---|---|---|",
    ]
    for h in s["history"]:
        failing = ", ".join(h["c3_failing"]) or h["c3"]
        lines.append(
            f"| {h['iteration']} | {h['made_by'] or '–'} | {h['actions']} | "
            f"{h['stable']} | {_number(h['sasa_pct'], 1)} | "
            f"{_number(h['overlap_mean_oc'], 3)} | {failing} |"
        )
    if s["unfixable"]:
        lines += ["", "Still failing, and why the rules didn't act (S11):"]
        for u in s["unfixable"]:
            lines.append(f"- {u['term']}: {u.get('own', '–')}")
            lines += [f"  - {a}: {why}" for a, why in u["alternatives"].items()]
    if s["caveats"]:
        lines += ["", "Caveats:"] + [f"- {c}" for c in s["caveats"]]
    lines += ["", f"itp: `{s['itp']}`"]
    use = s.get("itp_to_use", s.get("last_stable_itp"))  # M51; M48 before it
    if use and use != s["itp"]:
        lines.append(f"itp to use: `{use}`")
    if s["last_passing_itp"]:
        lines.append(f"last passing itp: `{s['last_passing_itp']}`")
    return "\n".join(lines)


def main(out, molecules=MOLECULES):
    summaries = {}
    for mol in molecules:
        path = Path(out) / mol / "summary.json"
        summaries[mol] = json.loads(path.read_text()) if path.exists() else None
    print(table(summaries))
    for mol, s in summaries.items():
        if s is not None:
            print()
            print(details(mol, s))


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2:] or MOLECULES)
