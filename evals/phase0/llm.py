"""Phase 0's decision call, through the package's client (shaker/agent/llm.py, since Phase 4 step 2).

`decide` keeps Phase 0's arguments and record keys for run_eval.py. JSON mode only: the tool mode was dropped in
Phase 4 (json mode, roadmap M55). `claude-code/<model>` goes through headless Claude Code
(evals/phase4/claude_code.py), which needs allow_cloud and the path to claude (`claude_cli` or CLAUDE_CLI).
Until 2026-12-20 this file had its own copy of the client; results recorded before then keep its record format
(`raw` as {content, tool_calls}).
"""

import sys
from pathlib import Path

from shaker.agent.llm import ModelClient

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "phase4"))
from claude_code import (  # noqa: F401 - UsageLimit for callers
    ClaudeCode,
    UsageLimit,
)


def decide(
    model,
    system,
    user,
    schema,
    semantic=None,
    mode="json",
    seed=None,
    num_ctx=32768,
    max_reasks=2,
    max_http_retries=2,
    api_base=None,
    reasoning_effort=None,
    timeout=600,
    allow_cloud=False,
    prior=None,
    claude_cli=None,
    keep_alive="30m",
    lock_dir=None,
):
    """One decision: the record of `ModelClient.ask`."""
    if mode != "json":
        raise ValueError(
            "the tool mode was dropped in Phase 4 (json mode, roadmap M55)"
        )
    complete = ClaudeCode(cli=claude_cli) if model.startswith("claude-code/") else None
    client = ModelClient(
        model,
        api_base=api_base,
        allow_cloud=allow_cloud,
        timeout=timeout,
        num_ctx=num_ctx,
        keep_alive=keep_alive,
        seed=None if complete else seed,  # Claude Code has no seed
        reasoning_effort=reasoning_effort,
        max_reasks=max_reasks,
        retries=max_http_retries,
        lock_dir=lock_dir,
        complete=complete,
    )
    return client.ask(system, user, schema, check=semantic, prior=prior or ())
