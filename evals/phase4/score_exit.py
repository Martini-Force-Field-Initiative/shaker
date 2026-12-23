"""
Phase 4's exit scores (phase4-plan.md, T; roadmap 7b): each model's runs against the RulesDecider's.

Usage: score_exit.py OUT [--models M ...] [--molecules MOL ...] [--details]
  OUT holds one folder per model (gpt-oss, qwen4, opus), each with one folder per molecule, as run_batch.sh
  writes them. Prints markdown.

- **T's criterion,** per model, on every molecule: no label below the baseline's, no run ends `failed`, and no
  model text in the summary outside the fields that are the model's (P5: the objections of runs before M62). Labels
  rank `accepted` > `accepted_with_caveats` > `not_acceptable` > `needs_*` and `failed`. A label that differs from the
  baseline's is flagged for a repeat of both runs (P11).
- **The scores:** Phase 3's columns (evals/phase3/score_exit.py), and model calls, tokens and model time, the
  slowest decision and the largest call (prompt and reply, Q), re-asks, steps refused twice of which only a part
  was applied (M60), steps that mix kinds and D3 steps with no action on a failing term (N), M50's questions and the
  iterations after the rules ran out, the itp to use (U).
- **The baseline** (T): the RulesDecider on the current code, the Phase 3 exit for GPC, NAPH, LTRP and 2T and step
  8's runs for 1MNA and TPP.
"""

import argparse
import json
from pathlib import Path

W = Path("/local/pcardona/shaker_agent_work")
MOLECULES = ("1MNA", "GPC", "TPP", "LTRP", "NAPH", "2T")
MODELS = ("gpt-oss", "qwen4", "opus")
BASELINE = {
    **{mol: W / "phase3/exit" / mol for mol in ("GPC", "NAPH", "LTRP", "2T")},
    **{mol: W / "phase3/step8/dev" / mol for mol in ("1MNA", "TPP")},
}
RANK = {
    "accepted": 3,
    "accepted_with_caveats": 2,
    "not_acceptable": 1,
}  # needs_* and failed: 0
MODEL_FIELDS = (
    "objections",
)  # the summary's fields that are the decider's own text (P5), in runs before M62
SHORTEST = 20  # model text shorter than this isn't looked for: it could match by chance


def load(folder):
    """A run's summary, state and journal; None if it hasn't finished."""
    folder = Path(folder)
    if not (folder / "summary.json").is_file():
        return None
    lines = (folder / "journal.jsonl").read_text().splitlines()
    calls = [json.loads(f.read_text()) for f in sorted(folder.glob("llm/*.json"))]
    return {
        "summary": json.loads((folder / "summary.json").read_text()),
        "state": json.loads((folder / "state.json").read_text()),
        "events": [json.loads(line) for line in lines],
        # what the model was shown: text it copies from there is code's, not its own
        "prompts": [c["system"] + c["user"] for c in calls],
    }


def verdict(label, baseline):
    """'same', 'better' or 'worse' than the baseline's label; 'failed' for a run that failed."""
    if label == "failed":
        return "failed"
    ours, theirs = RANK.get(label, 0), RANK.get(baseline, 0)
    return "same" if ours == theirs else "better" if ours > theirs else "worse"


def _strings(value):
    if isinstance(value, str):
        yield value
    elif isinstance(value, dict):
        for v in value.values():
            yield from _strings(v)
    elif isinstance(value, list):
        for v in value:
            yield from _strings(v)


def model_text(answer):
    """The free text of an answer: reasons, diagnosis, rationale, focus."""
    keys = ("reason", "diagnosis", "rationale", "focus")
    found = []

    def walk(value):
        if isinstance(value, dict):
            for key, v in value.items():
                if key in keys and isinstance(v, str):
                    found.append(v)
                else:
                    walk(v)
        elif isinstance(value, list):
            for v in value:
                walk(v)

    walk(answer)
    return found


def model_text_in_summary(run):
    """
    The model's own text found in the summary outside MODEL_FIELDS (P5), or []. Text the model copied from its
    prompt is code's, and isn't counted.
    """
    summary = run["summary"]
    texts = {
        t.strip()
        for e in run["events"]
        if e["event"] == "decision" and e.get("answer")
        for t in model_text(e["answer"])
        if len(t.strip()) >= SHORTEST
    }
    texts = {t for t in texts if not any(t in p for p in run["prompts"])}
    fields = [
        s for k, v in summary.items() if k not in MODEL_FIELDS for s in _strings(v)
    ]
    return sorted(t for t in texts if any(t in s for s in fields))


def measures(run):
    """What T's score adds to Phase 3's, from the state and the journal."""
    st, events = run["state"], run["events"]
    decisions = [e for e in events if e["event"] == "decision"]
    calls = [e["model"] for e in decisions if e.get("model")]
    d3 = [s for s in st["steps"] if s["point"] == "D3"]
    folders = [r["folder"] for r in st["runs"]]
    use = run["summary"].get("itp_to_use")
    return {
        "slowest_s": max((c["latency_s"] for c in calls), default=None),
        "largest": max((c["max_context"] for c in calls), default=None),
        "context_full": any(c.get("context_full") for c in calls),
        "split": sum(bool(s.get("dropped")) for s in d3),
        "mixed": sum(len(s.get("kinds", [])) > 1 for s in d3),
        "off_failing": sum(s.get("on_failing") is False for s in d3),
        "m50_questions": sum(
            bool(e.get("nothing_left")) for e in decisions if e["attempt"] == 1
        ),
        "after_rules": sum(bool(s.get("nothing_left")) for s in st["steps"]),
        "use": next(
            (i + 1 for i, f in enumerate(folders) if use and use.startswith(f"{f}/")),
            None,
        ),
        "refused": [e for e in decisions if e["problems"]],
        "model_text": model_text_in_summary(run),
    }


def score(out, models=MODELS, molecules=MOLECULES, baseline=None):
    """{model: {mol: run or None}} with each run's measures and verdict, and the baseline's runs."""
    baseline = {
        mol: load(folder)
        for mol, folder in (baseline or BASELINE).items()
        if mol in molecules
    }
    runs = {}
    for model in models:
        runs[model] = {}
        for mol in molecules:
            run = load(Path(out) / model / mol)
            if run is not None:
                run["measures"] = measures(run)
                base = baseline.get(mol)
                run["verdict"] = verdict(
                    run["summary"]["label"], base["summary"]["label"] if base else None
                )
            runs[model][mol] = run
    return runs, baseline


def holds(model_runs):
    """T's criterion for one model: True, False, or None while a run is missing."""
    found = list(model_runs.values())
    if any(
        r is not None
        and (r["verdict"] in ("worse", "failed") or r["measures"]["model_text"])
        for r in found
    ):
        return False
    return None if any(r is None for r in found) else True


def _number(x, digits):
    return "–" if x is None else f"{x:.{digits}f}"


def _time(seconds):
    minutes = round(seconds / 60)
    return f"{minutes // 60}:{minutes % 60:02d}"


def _check(summary, id):
    return next((c for c in summary["checks"] if c["id"] == id), None)


def _c3(summary):
    c3 = _check(summary, "C3")
    if c3 is None:
        return "–"
    text = c3["status"]
    if c3["status"] == "fail":
        text += f": {len(c3['terms'])}"
    return text


MARK = {"same": "=", "better": "↑", "worse": "↓", "failed": "✗"}


def criterion_table(runs, baseline, molecules):
    rows = [
        "| | " + " | ".join(molecules) + " | T holds |",
        "|---|" + "---|" * (len(molecules) + 1),
    ]
    rows.append(
        "| RulesDecider (baseline) | "
        + " | ".join(
            f"`{baseline[m]['summary']['label']}`" if baseline.get(m) else "–"
            for m in molecules
        )
        + " | |"
    )
    for model, by_mol in runs.items():
        cells = []
        for mol in molecules:
            run = by_mol[mol]
            if run is None:
                cells.append("not finished")
                continue
            cell = f"`{run['summary']['label']}` {MARK[run['verdict']]}"
            if run["verdict"] not in ("same",):
                cell += " (repeat, P11)" if run["verdict"] != "failed" else ""
            cells.append(cell)
        verdict_text = {True: "yes", False: "no", None: "not yet"}[holds(by_mol)]
        rows.append(f"| {model} | " + " | ".join(cells) + f" | {verdict_text} |")
    return "\n".join(rows)


def score_table(model, by_mol):
    header = (
        "| molecule | label | SASA % AA (C2) | C3 failing | mean OC | iterations | wall time | decisions "
        "(re-asks) | requests | tokens in / out | model time (s) | slowest decision (s) | largest call | "
        "split steps | mixed steps | steps off failing | M50 questions (iterations after) | itp to use |"
    )
    rows = [f"### {model}", "", header, "|---" * 18 + "|"]
    for mol, run in by_mol.items():
        if run is None:
            rows.append(f"| {mol} | not finished |" + " |" * 16)
            continue
        s, m = run["summary"], run["measures"]
        last = s["history"][-1] if s["history"] else {}
        c2 = _check(s, "C2")
        totals = s.get("model") or {}
        largest = _number(m["largest"], 0) + (
            " (window full)" if m["context_full"] else ""
        )
        rows.append(
            f"| {mol} | `{s['label']}` | {_number(last.get('sasa_pct'), 1)} ({c2['status'] if c2 else '–'}) | "
            f"{_c3(s)} | {_number(last.get('overlap_mean_oc'), 3)} | {s['iterations']} | {_time(s['wall_s'])} | "
            f"{s['decisions']} ({s['re_asks']}) | {totals.get('requests', '–')} | "
            f"{totals.get('prompt_tokens', '–')} / {totals.get('completion_tokens', '–')} | "
            f"{_number(totals.get('latency_s'), 0)} | {_number(m['slowest_s'], 0)} | {largest} | "
            f"{m['split']} | {m['mixed']} | {m['off_failing']} | {m['m50_questions']} ({m['after_rules']}) | "
            f"{m['use'] or '–'} |"
        )
    return "\n".join(rows)


def details(model, mol, run):
    s, m = run["summary"], run["measures"]
    lines = [f"#### {model}, {mol}", "", s["message"], ""]
    lines += [
        "| iteration | made by | actions | kinds | on a failing term | stable | SASA % AA | mean OC | C3 failing |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    steps = run["state"]["steps"]
    for h in s["history"]:
        step = steps[h["iteration"] - 1] if h["iteration"] <= len(steps) else {}
        made = (h["made_by"] or "–") + (" (M50)" if step.get("nothing_left") else "")
        acts = (
            ", ".join(f"{a['action']} {a['target']}" for a in step.get("actions", []))
            or "–"
        )
        if step.get("dropped"):  # M60
            acts += f" (refused and left out: {', '.join(step['dropped'])})"
        on = {True: "yes", False: "no", None: "–"}[step.get("on_failing")]
        lines.append(
            f"| {h['iteration']} | {made} | {acts} | {', '.join(step.get('kinds', [])) or '–'} | {on} | "
            f"{h['stable']} | {_number(h['sasa_pct'], 1)} | {_number(h['overlap_mean_oc'], 3)} | "
            f"{', '.join(h['c3_failing']) or h['c3']} |"
        )
    if m["refused"]:
        lines += ["", "Refused answers:"]
        for e in m["refused"]:
            lines.append(
                f"- {e['point']} at iteration {e['iteration']}, attempt {e['attempt']}: {e['problems'][0]}"
            )
    ended = [e for e in run["events"] if e["event"] == "no_change"]
    if ended:
        lines += [
            "",
            f"M50: the model answered no_change at iteration {ended[-1]['iteration']}.",
        ]
    if m["model_text"]:
        lines += ["", "Model text in the summary (P5):"] + [
            f"- {t}" for t in m["model_text"]
        ]
    lines += ["", f"itp: `{s['itp']}`"]
    if s.get("itp_to_use") and s["itp_to_use"] != s["itp"]:
        lines.append(f"itp to use: `{s['itp_to_use']}`")
    return "\n".join(lines)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("out")
    parser.add_argument("--models", nargs="+", default=list(MODELS))
    parser.add_argument("--molecules", nargs="+", default=list(MOLECULES))
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args(argv)
    runs, baseline = score(args.out, args.models, args.molecules)
    print("## T's criterion\n")
    print(criterion_table(runs, baseline, args.molecules))
    print("\n= same label as the baseline, ↑ better, ↓ worse, ✗ failed.\n\n## Scores\n")
    for model, by_mol in runs.items():
        print(score_table(model, by_mol))
        print()
    if args.details:
        print("## Runs\n")
        for model, by_mol in runs.items():
            for mol, run in by_mol.items():
                if run is not None:
                    print(details(model, mol, run))
                    print()


if __name__ == "__main__":
    main()
