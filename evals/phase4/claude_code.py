"""Headless Claude Code as a backend of the package's client, for our Phase 4 runs only (phase4-plan.md R).

Our Phase 4 runs (the exit and the Phase 0 rerun) reach Opus through Claude Code on the subscription. Users reach
it through the Anthropic API (`ModelClient("anthropic/claude-opus-5-5", allow_cloud=True)`), so the package
doesn't ship this file. After Phase 4 our runs move to the API too, and this file is retired.

    from claude_code import ClaudeCode, UsageLimit
    client = ModelClient("claude-code/claude-opus-5-5", allow_cloud=True, timeout=120,
                         complete=ClaudeCode(cli="/path/to/claude"))

Each call is isolated as in Phase 0: our system prompt, no tools, no settings, MCP servers or saved session, run
in a neutral folder (no CLAUDE.md, no git repository). Re-ask turns are folded into the one prompt. Claude Code
checks the answer against the schema (`--json-schema`, `structured_output`), and `ModelClient` checks it again.

The path to `claude` is an option (`cli`, else the CLAUDE_CLI environment variable), never looked up in an editor's
extension folder. The subscription's usage limit raises `UsageLimit`, a BaseException that no retry loop catches:
the run stops, and is resumed later from state.json.
"""

import json
import os
import subprocess
from pathlib import Path

from shaker.agent.llm import Reply

# the calls run here: no CLAUDE.md, no git repository
NEUTRAL = Path("/local/pcardona/shaker_agent_work/tmp/claude_cli_eval")


class UsageLimit(BaseException):
    """The subscription's usage or rate limit: stop the whole run, resume it later."""


class ClaudeCode:
    """
    The backend: ``ClaudeCode(cli)(client, messages, schema) -> Reply``.

    cli : path to the `claude` executable (else CLAUDE_CLI).
    cwd : the neutral folder the calls run in.
    effort : Claude Code's `--effort`; else the client's `reasoning_effort`, if set.
    """

    def __init__(self, cli=None, cwd=NEUTRAL, effort=None):
        self.cli = cli or os.environ.get("CLAUDE_CLI")
        if not self.cli:
            raise ValueError(
                "give the path to claude: ClaudeCode(cli=...) or CLAUDE_CLI"
            )
        self.cwd, self.effort = Path(cwd), effort

    def __call__(self, client, messages, schema):
        system, turns = messages[0]["content"], messages[1:]
        if len(turns) == 1:
            prompt = turns[0]["content"]
        else:
            prompt = "\n\n".join(f"[{m['role']}]\n{m['content']}" for m in turns)
        cmd = [
            self.cli,
            "-p",
            prompt,
            "--model",
            client.model.split("/", 1)[1],
            "--system-prompt",
            system,
            "--tools",
            "",
            "--json-schema",
            json.dumps(schema),
            "--output-format",
            "json",
            "--no-session-persistence",
            "--setting-sources",
            "",
            "--strict-mcp-config",
        ]
        effort = self.effort or client.reasoning_effort
        if effort:
            cmd += ["--effort", effort]
        self.cwd.mkdir(parents=True, exist_ok=True)
        done = subprocess.run(
            cmd,
            cwd=self.cwd,
            capture_output=True,
            text=True,
            timeout=client.timeout,
            check=False,
        )
        if not done.stdout.strip():
            raise RuntimeError(
                f"claude exited {done.returncode}: {done.stderr.strip()[:200]}"
            )
        d = json.loads(done.stdout)
        if d.get("is_error") and (
            d.get("api_error_status") == 429 or "limit" in str(d.get("result")).lower()
        ):
            raise UsageLimit(str(d.get("result"))[:300])
        if d.get("is_error"):
            raise RuntimeError(
                f"claude: {d.get('subtype')} {str(d.get('result'))[:200]}"
            )
        so = d.get("structured_output")
        u = d.get("usage", {})
        prompt_tokens = (
            (u.get("input_tokens") or 0)
            + (u.get("cache_creation_input_tokens") or 0)
            + (u.get("cache_read_input_tokens") or 0)
        )
        return Reply(
            json.dumps(so) if so is not None else (d.get("result") or ""),
            prompt_tokens,
            u.get("output_tokens") or 0,
        )
