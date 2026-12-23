"""Phase 0 runner: model x interaction mode x scenario x seed -> validity, acceptance, retries, latency.

"seed" is the repeat index (0..n-1). It is passed to the model as the sampling seed (Ollama honours it, so
runs are reproducible per repeat); claude-code/<model> has no seed, so those repeats are independent.

Only the D3 scenarios are asked (roadmap M62); --summarize still reads results with the others.

D3 policy re-ask: after a valid D3 answer, code runs the scenario's policy check (rejected actions, actions that
change nothing). If it finds anything, the model gets one re-ask with the reasons, as in the pipeline. Both answers are scored: `accepted_first` (comparable with runs
before the re-ask existed) and `accepted` (final). `attempts` counts all model calls, re-ask included.

Usage:
  python run_eval.py --models ollama_chat/gpt-oss:120b --n 10 [--only D3-TPP] [--out DIR] [--timeout S]
  python run_eval.py --models claude-code/claude-opus-5-5 --allow-cloud --claude-cli PATH --n 10
  python run_eval.py --summarize DIR

Results: <out>/results.jsonl (one record per call) and <out>/summary.md.
"""

import argparse
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import scenarios
from llm import decide

DEFAULT_OUT = Path("/local/pcardona/shaker_agent_work/evals_logs/phase0")


def run(args):
    out = Path(args.out or DEFAULT_OUT / time.strftime("%Y%m%d_%H%M%S"))
    out.mkdir(parents=True, exist_ok=True)
    scs = [
        s
        for s in scenarios.all_scenarios()
        if s["point"] == "D3"  # what a model is asked (M62)
        and (not args.only or any(s["id"].startswith(o) for o in args.only))
    ]
    (out / "config.json").write_text(
        json.dumps({**vars(args), "scenarios": [s["id"] for s in scs]}, indent=1)
    )
    done = set()
    if (out / "results.jsonl").exists():  # resume: skip calls already recorded
        with open(out / "results.jsonl") as fh:
            for line in fh:
                r = json.loads(line)
                done.add((r["model"], r["mode"], r["scenario"], r["seed"]))
    total = len(args.models) * len(args.modes) * len(scs) * args.n
    k = 0
    with open(out / "results.jsonl", "a") as f:
        for model in args.models:  # model outermost: one model load at a time
            for mode in args.modes:
                for sc in scs:
                    system, user = scenarios.prompt_for(sc, mode)
                    for seed in range(args.n):
                        k += 1
                        if (model, mode, sc["id"], seed) in done:
                            continue
                        call = {
                            "semantic": sc["validate"],
                            "mode": mode,
                            "seed": seed,
                            "num_ctx": args.num_ctx,
                            "reasoning_effort": args.reasoning_effort,
                            "api_base": args.api_base,
                            "allow_cloud": args.allow_cloud,
                            "claude_cli": args.claude_cli,
                            "timeout": args.timeout,
                        }
                        rec = first = decide(model, system, user, sc["schema"], **call)
                        score = lambda r, sc=sc: (
                            sc["accept"](r["output"])
                            if r["valid"]
                            else (False, ["no valid output"])
                        )
                        acc_first, why_first = score(first)
                        perr = (
                            sc["policy"](first["output"])
                            if first["valid"] and "policy" in sc
                            else []
                        )
                        if perr:
                            again = (
                                "Reply with the corrected JSON only."
                                if mode == "json"
                                else "Call submit_decision with the corrected answer."
                            )
                            second = decide(
                                model,
                                system,
                                user,
                                sc["schema"],
                                prior=[
                                    {
                                        "role": "assistant",
                                        "content": json.dumps(first["output"]),
                                    },
                                    {
                                        "role": "user",
                                        "content": "Code rejected part of your answer:\n"
                                        + "\n".join(f"- {e}" for e in perr)
                                        + "\nGive your whole answer again, following the rules above. "
                                        + again,
                                    },
                                ],
                                **call,
                            )
                            rec = {
                                **{
                                    x: first[x] + second[x]
                                    for x in (
                                        "attempts",
                                        "http_retries",
                                        "latency_s",
                                        "prompt_tokens",
                                        "completion_tokens",
                                        "errors",
                                        "raw",
                                    )
                                },
                                "truncation_suspected": first["truncation_suspected"]
                                or second["truncation_suspected"],
                                # an invalid re-ask falls back to the first answer
                                "output": second["output"]
                                if second["valid"]
                                else first["output"],
                                "valid": True,
                            }
                        acc, why = score(rec)
                        row = {
                            "model": model,
                            "mode": mode,
                            "scenario": sc["id"],
                            "point": sc["point"],
                            "variant": sc.get("variant", "tagged"),
                            "seed": seed,
                            "accepted": acc,
                            "why": why,
                            "accepted_first": acc_first,
                            "why_first": why_first,
                            "policy_reasks": int(bool(perr)),
                            "policy_errors": perr,
                            "output_first": first["output"] if perr else None,
                            "reask_valid": second["valid"] if perr else None,
                            "valid": rec["valid"],
                            "valid_first": first["valid"] and first["attempts"] == 1,
                            **{
                                x: rec[x]
                                for x in (
                                    "attempts",
                                    "errors",
                                    "http_retries",
                                    "latency_s",
                                    "prompt_tokens",
                                    "completion_tokens",
                                    "truncation_suspected",
                                    "output",
                                    "raw",
                                )
                            },
                        }
                        f.write(json.dumps(row) + "\n")
                        f.flush()
                        print(
                            f"[{k}/{total}] {model.split('/')[-1]:14} {mode:4} {sc['id']:24} s{seed} "
                            f"valid={rec['valid']} acc={acc} att={rec['attempts']} "
                            f"{f'reask(acc1={acc_first}) ' if perr else ''}{rec['latency_s']:.1f}s "
                            f"{'; '.join(why)[:110] if not acc else ''}",
                            flush=True,
                        )
    summarize(out)


def summarize(out):
    out = Path(out)
    with open(out / "results.jsonl") as fh:
        rows = [json.loads(l) for l in fh]
    agg = defaultdict(list)
    for r in rows:
        agg[(r["model"], r["mode"], r["scenario"])].append(r)
    lines = [
        "| model | mode | scenario | n | valid 1st | valid | accepted 1st | accepted | policy re-asks | mean attempts | mean s | trunc |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    tot = defaultdict(list)
    for (m, mode, sc), rs in sorted(agg.items()):
        n = len(rs)
        pc = lambda key, rs=rs, n=n: f"{100 * sum(r[key] for r in rs) / n:.0f}%"
        lines.append(
            f"| {m.split('/')[-1]} | {mode} | {sc} | {n} | {pc('valid_first')} | {pc('valid')} | "
            f"{100 * sum(r.get('accepted_first', r['accepted']) for r in rs) / n:.0f}% | "
            f"{pc('accepted')} | {sum(r.get('policy_reasks', 0) for r in rs)} | {sum(r['attempts'] for r in rs) / n:.2f} | "
            f"{sum(r['latency_s'] for r in rs) / n:.1f} | {sum(r['truncation_suspected'] for r in rs)} |"
        )
        tot[(m, mode)].extend(rs)
    lines += [
        "",
        "| model | mode | calls | valid 1st | valid | accepted 1st | accepted | policy re-asks | accepted D1 | D2 tagged | D2 raw | D3 tagged | D3 raw | D3 obj | D4 | mean s |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for (m, mode), rs in sorted(tot.items()):
        n = len(rs)

        def sub(pred, rs=rs):
            s = [r for r in rs if pred(r)]
            return f"{100 * sum(r['accepted'] for r in s) / len(s):.0f}%" if s else "-"

        lines.append(
            f"| {m.split('/')[-1]} | {mode} | {n} | {100 * sum(r['valid_first'] for r in rs) / n:.0f}% | "
            f"{100 * sum(r['valid'] for r in rs) / n:.0f}% | "
            f"{100 * sum(r.get('accepted_first', r['accepted']) for r in rs) / n:.0f}% | "
            f"{100 * sum(r['accepted'] for r in rs) / n:.0f}% | {sum(r.get('policy_reasks', 0) for r in rs)} | "
            f"{sub(lambda r: r['point'] == 'D1')} | {sub(lambda r: r['point'] == 'D2' and r['variant'] == 'tagged')} | "
            f"{sub(lambda r: r['point'] == 'D2' and r['variant'] == 'raw')} | "
            f"{sub(lambda r: r['point'] == 'D3' and r['variant'] == 'tagged')} | "
            f"{sub(lambda r: r['point'] == 'D3' and r['variant'] == 'raw')} | "
            f"{sub(lambda r: r['point'] == 'D3' and r['variant'] == 'objection')} | {sub(lambda r: r['point'] == 'D4')} | "
            f"{sum(r['latency_s'] for r in rs) / n:.1f} |"
        )
    (out / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--models", nargs="+", default=["ollama_chat/gpt-oss:120b"])
    p.add_argument(
        "--modes",
        nargs="+",
        default=["json"],
        choices=["json"],
        help="json only since Phase 4 (M55); results recorded earlier may have tool",
    )
    p.add_argument("--n", type=int, default=10)
    p.add_argument("--only", nargs="*")
    p.add_argument("--out")
    p.add_argument("--num-ctx", type=int, default=32768)
    p.add_argument("--reasoning-effort")
    p.add_argument(
        "--api-base", help="Ollama URL (local only), e.g. http://127.0.0.1:11435"
    )
    p.add_argument(
        "--allow-cloud",
        action="store_true",
        help="permit claude-code/<model> (sends prompts to Anthropic)",
    )
    p.add_argument(
        "--claude-cli", help="path to claude for claude-code/<model> (else CLAUDE_CLI)"
    )
    p.add_argument(
        "--timeout", type=float, default=600, help="seconds per request once sent"
    )
    p.add_argument("--summarize")
    a = p.parse_args()
    summarize(a.summarize) if a.summarize else run(a)
