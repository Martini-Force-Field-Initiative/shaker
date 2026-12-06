"""Phase 0 runner: model x interaction mode x scenario x seed -> validity, acceptance, retries, latency.

Usage:
  python run_eval.py --models ollama_chat/gpt-oss:120b --modes json tool --n 10 [--only D2] [--out DIR]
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
        if not args.only or any(s["id"].startswith(o) for o in args.only)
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
                        rec = decide(
                            model,
                            system,
                            user,
                            sc["schema"],
                            semantic=sc["validate"],
                            mode=mode,
                            seed=seed,
                            num_ctx=args.num_ctx,
                            reasoning_effort=args.reasoning_effort,
                            api_base=args.api_base,
                            allow_cloud=args.allow_cloud,
                        )
                        acc, why = (
                            sc["accept"](rec["output"])
                            if rec["valid"]
                            else (False, ["no valid output"])
                        )
                        row = {
                            "model": model,
                            "mode": mode,
                            "scenario": sc["id"],
                            "point": sc["point"],
                            "variant": sc.get("variant", "tagged"),
                            "seed": seed,
                            "accepted": acc,
                            "why": why,
                            "valid": rec["valid"],
                            "valid_first": rec["valid"] and rec["attempts"] == 1,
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
                            f"valid={rec['valid']} acc={acc} att={rec['attempts']} {rec['latency_s']:.1f}s "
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
        "| model | mode | scenario | n | valid 1st | valid | accepted | mean attempts | mean s | trunc |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    tot = defaultdict(list)
    for (m, mode, sc), rs in sorted(agg.items()):
        n = len(rs)
        pc = lambda key, rs=rs, n=n: f"{100 * sum(r[key] for r in rs) / n:.0f}%"
        lines.append(
            f"| {m.split('/')[-1]} | {mode} | {sc} | {n} | {pc('valid_first')} | {pc('valid')} | "
            f"{pc('accepted')} | {sum(r['attempts'] for r in rs) / n:.2f} | "
            f"{sum(r['latency_s'] for r in rs) / n:.1f} | {sum(r['truncation_suspected'] for r in rs)} |"
        )
        tot[(m, mode)].extend(rs)
    lines += [
        "",
        "| model | mode | calls | valid 1st | valid | accepted | accepted D1 | D2 tagged | D2 raw | D3 tagged | D3 raw | D4 | mean s |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for (m, mode), rs in sorted(tot.items()):
        n = len(rs)

        def sub(pred, rs=rs):
            s = [r for r in rs if pred(r)]
            return f"{100 * sum(r['accepted'] for r in s) / len(s):.0f}%" if s else "-"

        lines.append(
            f"| {m.split('/')[-1]} | {mode} | {n} | {100 * sum(r['valid_first'] for r in rs) / n:.0f}% | "
            f"{100 * sum(r['valid'] for r in rs) / n:.0f}% | {100 * sum(r['accepted'] for r in rs) / n:.0f}% | "
            f"{sub(lambda r: r['point'] == 'D1')} | {sub(lambda r: r['point'] == 'D2' and r['variant'] == 'tagged')} | "
            f"{sub(lambda r: r['point'] == 'D2' and r['variant'] == 'raw')} | "
            f"{sub(lambda r: r['point'] == 'D3' and r['variant'] == 'tagged')} | "
            f"{sub(lambda r: r['point'] == 'D3' and r['variant'] == 'raw')} | {sub(lambda r: r['point'] == 'D4')} | "
            f"{sum(r['latency_s'] for r in rs) / n:.1f} |"
        )
    (out / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--models", nargs="+", default=["ollama_chat/gpt-oss:120b"])
    p.add_argument(
        "--modes", nargs="+", default=["json", "tool"], choices=["json", "tool"]
    )
    p.add_argument("--n", type=int, default=10)
    p.add_argument("--only", nargs="*")
    p.add_argument("--out")
    p.add_argument("--num-ctx", type=int, default=16384)
    p.add_argument("--reasoning-effort")
    p.add_argument(
        "--api-base", help="Ollama URL (local only), e.g. http://127.0.0.1:11435"
    )
    p.add_argument(
        "--allow-cloud",
        action="store_true",
        help="permit claude-code/<model> (sends prompts to Anthropic)",
    )
    p.add_argument("--summarize")
    a = p.parse_args()
    summarize(a.summarize) if a.summarize else run(a)
