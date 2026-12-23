"""
Phase 4's model runs (phase4-plan.md, steps 6-8): one molecule's parameterization with a model's `LLMDecider`, on the
inputs and cores of Phase 3's exit (evals/phase3/run_exit.py), and the batch's warm-up and unload of a local model.

Usage:
  run_model.py run MODEL MOL OUT [--profile P] [--cores FIRST] [--seed N] [--variant NAME ...] [--claude-cli PATH]
      create OUT/MOL (it must not exist) and run it
  run_model.py resume MODEL MOL OUT [--claude-cli PATH]
      reopen OUT/MOL with the same model, and its variants from the journal; also after a run that stopped with no
      label (the model's endpoint down, a simulation's technical failure; M61)
  run_model.py warm MODEL | unload MODEL
      load a local model on the system Ollama with its num_ctx and keep-alive / unload it

MODEL is gpt-oss, qwen4 or opus. The settings are Q's and S's:
- gpt-oss:120b and qwen4:35b-a3b-bf16 on the system Ollama (:11434): num_ctx 32768 and 49152, timeouts 120 s and
  420 s, keep-alive 30 min, the seed recorded (0 unless given), one call at a time per model across processes (the
  lock folder below).
- claude-opus-5-5 through headless Claude Code on the subscription (R, our Phase 4 runs only), timeout 120 s, with
  consent (allow_cloud); the path to claude from --claude-cli or CLAUDE_CLI. A usage limit stops the run; resume it.
The model, its settings and versions go into state.json and the journal (the orchestrator's `decider` record).
"""

import argparse
import importlib.util
import json
import sys
import time
from pathlib import Path
from urllib.request import Request, urlopen

import shaker
from shaker.agent import Orchestrator, Parameterization, Stopped
from shaker.agent.deciders import LLMDecider
from shaker.agent.llm import OLLAMA_DEFAULT, ModelClient

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import variants
from claude_code import ClaudeCode

SPEC = importlib.util.spec_from_file_location(
    "run_exit", HERE.parent / "phase3" / "run_exit.py"
)
run_exit = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(run_exit)

LOCKS = run_exit.W / "phase4" / "locks"
KEEP_ALIVE = "30m"
MODELS = {
    "gpt-oss": {"model": "ollama_chat/gpt-oss:120b", "timeout": 120, "num_ctx": 32768},
    "qwen4": {
        "model": "ollama_chat/qwen4:35b-a3b-bf16",
        "timeout": 420,
        "num_ctx": 49152,
    },
    "opus": {"model": "claude-code/claude-opus-5-5", "timeout": 120},
}


def client(name, seed=0, claude_cli=None):
    """The model's client, with Q's and S's settings."""
    m = MODELS[name]
    if m["model"].startswith("claude-code/"):
        return ModelClient(
            m["model"],
            allow_cloud=True,  # R: our runs' consent, Opus only
            timeout=m["timeout"],
            complete=ClaudeCode(cli=claude_cli),
        )
    return ModelClient(
        m["model"],
        timeout=m["timeout"],
        num_ctx=m["num_ctx"],
        keep_alive=KEEP_ALIVE,
        seed=seed,
        lock_dir=LOCKS,
    )


def other_model(parameterization, name):
    """Why a resume can't go on with this model (it must be the run's), or None."""
    deciders = parameterization.state.get("deciders") or [{}]
    found, wanted = deciders[-1].get("model"), MODELS[name]["model"]
    return (
        None
        if found == wanted
        else f"{parameterization.path} ran with {found}, not {wanted}"
    )


def ollama(name, keep_alive):
    """One request to the system Ollama that loads the model with its num_ctx (or unloads it, keep_alive 0)."""
    m = MODELS[name]
    if "num_ctx" not in m:
        sys.exit(f"{name} isn't a local model")
    body = {"model": m["model"].split("/", 1)[1], "keep_alive": keep_alive}
    if keep_alive != 0:
        body["options"] = {"num_ctx": m["num_ctx"]}
    request = Request(
        f"{OLLAMA_DEFAULT}/api/generate",
        data=json.dumps(body).encode(),
        headers={"Content-Type": "application/json"},
    )
    start = time.monotonic()
    with urlopen(request, timeout=900) as response:
        response.read()
    return time.monotonic() - start


def main(args):
    if args.command in ("warm", "unload"):
        took = ollama(args.model, KEEP_ALIVE if args.command == "warm" else 0)
        print(
            f"[{time.strftime('%H:%M:%S')}] {args.command} {args.model}: {took:.1f} s"
        )
        return
    folder = Path(args.out).resolve() / args.mol
    t0 = time.time()
    print(f"[{time.strftime('%H:%M:%S')}] {args.command} {args.model} {folder}")
    if args.command == "resume":
        parameterization = Parameterization.open(folder)
        if why := other_model(parameterization, args.model):
            parameterization.close()
            sys.exit(why)
        events = parameterization.journal()
        names = next((e["names"] for e in events if e["event"] == "variants"), [])
        seed = next(
            (e.get("seed") for e in reversed(events) if e["event"] == "decider"), 0
        )
        decider = LLMDecider(client(args.model, seed, args.claude_cli))
    else:
        names = args.variant
        # the client first: a missing path to claude stops the run before its folder exists
        decider = LLMDecider(client(args.model, args.seed, args.claude_cli))
        structure, trajectory, mapping = run_exit.inputs(args.mol)
        cores = run_exit.CORES[args.mol]
        if args.cores is not None:
            cores = (args.cores, cores[1])
        parameterization = Parameterization.create(
            folder,
            structure,
            trajectory,
            next(iter(mapping)),
            mapping,
            profile=args.profile,
            cores=cores,
            gmx_loc=run_exit.GMX,
        )
        if names:
            parameterization.log(
                "variants", names=names, source="evals/phase4/variants.py"
            )
    variants.use(names)
    print(f"variants: {', '.join(names) or 'none'}")
    with parameterization:
        try:
            summary = Orchestrator(parameterization, decider).run()
        except Stopped as stop:
            sys.exit(f"[{time.strftime('%H:%M:%S')}] stopped: {stop}")
    print(f"\n[{time.strftime('%H:%M:%S')}] done in {time.time() - t0:.0f} s")
    print(f"label: {summary['label']}\nmessage: {summary['message']}")
    for key in ("iterations", "itp", "itp_to_use", "decisions", "re_asks", "model"):
        print(f"{key}: {json.dumps(summary[key])}")
    for row in summary["history"]:
        print(" ", json.dumps(row))
    print("reruns:", json.dumps(summary["reruns"]))


def parse(argv):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("warm", "unload"):
        commands.add_parser(name).add_argument("model", choices=MODELS)
    for name in ("run", "resume"):
        sub = commands.add_parser(name)
        sub.add_argument("model", choices=MODELS)
        sub.add_argument("mol", choices=run_exit.CORES)
        sub.add_argument("out")
        sub.add_argument(
            "--claude-cli", help="the path to claude, for opus (else CLAUDE_CLI)"
        )
        if name == "run":
            sub.add_argument("--profile", choices=("smoke", "dev"), default="dev")
            sub.add_argument(
                "--cores", type=int, help="the first CPU, if not the exit's"
            )
            sub.add_argument("--seed", type=int, default=0, help="local models only")
            sub.add_argument(
                "--variant", action="append", default=[], choices=variants.VARIANTS
            )
    return parser.parse_args(argv)


if __name__ == "__main__":
    shaker.set_options(show=False, progress=False, verbose=False)
    main(parse(sys.argv[1:]))
