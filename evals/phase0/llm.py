"""One decision call through LiteLLM, in one of two interaction modes, with validation and re-ask.

mode "json": response_format json_schema (Ollama `format`)
mode "tool": one tool `submit_decision` whose parameters are the schema

Requirements carried over from the earlier probes (roadmap section 3, "Lessons from efa4910"):
retry Ollama 5xx parser errors; validation errors list the expected fields; a reply without a tool call
is re-asked, not raised; usage accounting and a prompt-truncation check (P3).
"""

import glob
import json
import os
import re
import subprocess
import time
from types import SimpleNamespace

import jsonschema
import litellm

litellm.suppress_debug_info = True
LOCAL_BASES = ("http://localhost", "http://127.0.0.1")


def _consent_ok(model, api_base, allow_cloud=False):
    """Phase 0 runs local models only. Cloud providers and non-loopback endpoints need consent (Phase 4).
    `claude-code/<model>` (headless Claude Code on the user's subscription) needs allow_cloud=True."""
    if model.startswith("claude-code/"):
        return allow_cloud
    local = model.startswith(("ollama/", "ollama_chat/")) and ":cloud" not in model
    return local and (api_base is None or api_base.startswith(LOCAL_BASES))


CLAUDE_CLI_GLOB = os.path.expanduser(
    "~/.vscode-server/extensions/anthropic.claude-code-*-linux-x64/resources/native-binary/claude"
)
CLAUDE_CLI_CWD = "/local/pcardona/shaker_agent_work/tmp/claude_cli_eval"  # neutral dir: no CLAUDE.md, no git repo


class UsageLimit(BaseException):
    """Subscription usage/rate limit: stop the whole run (BaseException so no retry loop records it as a failure).
    Rerunning later resumes from the last recorded call."""


def _claude_cli(model, messages, schema, effort=None, timeout=600):
    """One headless Claude Code call (`claude -p`, the user's subscription): custom system prompt, no tools, no
    settings/MCP/session files, output validated against the schema by Claude Code. Re-ask turns are folded into
    the single prompt. Returns a LiteLLM-like response object."""
    cli = os.environ.get("CLAUDE_CLI") or max(glob.glob(CLAUDE_CLI_GLOB))
    system = messages[0]["content"]
    turns = messages[1:]
    if len(turns) == 1:
        prompt = turns[0]["content"]
    else:
        prompt = "\n\n".join(f"[{m['role']}]\n{m['content']}" for m in turns)
    cmd = [
        cli,
        "-p",
        prompt,
        "--model",
        model.split("/", 1)[1],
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
    if effort:
        cmd += ["--effort", effort]
    os.makedirs(CLAUDE_CLI_CWD, exist_ok=True)
    p = subprocess.run(
        cmd,
        cwd=CLAUDE_CLI_CWD,
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )
    d = json.loads(p.stdout)
    if d.get("is_error") and (
        d.get("api_error_status") == 429 or "limit" in str(d.get("result")).lower()
    ):
        raise UsageLimit(str(d.get("result"))[:300])
    if d.get("is_error"):
        raise RuntimeError(
            f"claude cli: {d.get('subtype')} {str(d.get('result'))[:200]}"
        )
    so = d.get("structured_output")
    content = json.dumps(so) if so is not None else (d.get("result") or "")
    u = d.get("usage", {})
    prompt_toks = (
        (u.get("input_tokens") or 0)
        + (u.get("cache_creation_input_tokens") or 0)
        + (u.get("cache_read_input_tokens") or 0)
    )
    return SimpleNamespace(
        usage=SimpleNamespace(
            prompt_tokens=prompt_toks, completion_tokens=u.get("output_tokens") or 0
        ),
        choices=[
            SimpleNamespace(message=SimpleNamespace(content=content, tool_calls=None))
        ],
    )


def _expected_fields(schema):
    props = schema.get("properties", {})
    out = []
    for k, v in props.items():
        if (
            v.get("type") == "array"
            and isinstance(v.get("items"), dict)
            and "properties" in v["items"]
        ):
            out.append(
                f'"{k}": [{{{", ".join(chr(34) + p + chr(34) for p in v["items"]["properties"])}}}, ...]'
            )
        else:
            out.append(f'"{k}"')
    return "{" + ", ".join(out) + "}"


def _parse_json(text):
    text = (text or "").strip()
    m = re.search(r"```(?:json)?\s*(.*?)```", text, re.DOTALL)
    if m:
        text = m.group(1).strip()
    if not text.startswith(("{", "[")):
        i = text.find("{")
        text = text[i:] if i >= 0 else text
    return json.loads(text)


def decide(
    model,
    system,
    user,
    schema,
    semantic=None,
    mode="json",
    seed=None,
    num_ctx=16384,
    max_reasks=2,
    max_http_retries=2,
    api_base=None,
    reasoning_effort=None,
    timeout=600,
    allow_cloud=False,
    prior=None,
):
    """Returns a record: output (or None), valid, attempts, errors per attempt, latency, tokens, truncation flag.
    `prior`: earlier turns appended after the user prompt (e.g. the first answer and a policy re-ask)."""
    if not _consent_ok(model, api_base, allow_cloud):
        raise PermissionError(
            f"{model} is not a local model; cloud use needs explicit consent (Phase 4)"
        )
    messages = [
        {"role": "system", "content": system},
        {"role": "user", "content": user},
        *(prior or []),
    ]
    kw = {"model": model, "num_ctx": num_ctx, "timeout": timeout}
    if api_base:
        kw["api_base"] = api_base
    if seed is not None:
        kw["seed"] = seed
    if reasoning_effort:
        kw["reasoning_effort"] = reasoning_effort
    tool = {
        "type": "function",
        "function": {
            "name": "submit_decision",
            "description": "Submit your decision.",
            "parameters": schema,
        },
    }
    if mode == "json":
        kw["response_format"] = {
            "type": "json_schema",
            "json_schema": {"name": "decision", "schema": schema},
        }
    else:
        kw["tools"] = [tool]
    rec = {
        "attempts": 0,
        "errors": [],
        "http_retries": 0,
        "latency_s": 0.0,
        "prompt_tokens": 0,
        "completion_tokens": 0,
        "truncation_suspected": False,
        "output": None,
        "valid": False,
        "raw": [],
    }
    est_tokens = sum(len(m["content"]) for m in messages) / 4.0
    for _ in range(max_reasks + 1):
        rec["attempts"] += 1
        resp = None
        for h in range(max_http_retries + 1):
            t0 = time.time()
            try:
                if model.startswith("claude-code/"):
                    if mode != "json":
                        raise ValueError("claude-code backend supports json mode only")
                    resp = _claude_cli(
                        model, messages, schema, reasoning_effort, timeout
                    )
                else:
                    resp = litellm.completion(messages=messages, **kw)
                rec["latency_s"] += time.time() - t0
                break
            # Deliberate catch-all: retry any transient backend failure (e.g. Ollama
            # tool-call parser errors come back as HTTP 500). UsageLimit derives
            # from BaseException, so it still propagates.
            except Exception as e:  # noqa: BLE001
                rec["latency_s"] += time.time() - t0
                if h == max_http_retries:
                    rec["errors"].append(f"http: {type(e).__name__}: {str(e)[:200]}")
                    return rec
                rec["http_retries"] += 1
                time.sleep(2 * (h + 1))
        u = getattr(resp, "usage", None)
        if u:
            rec["prompt_tokens"] += u.prompt_tokens or 0
            rec["completion_tokens"] += u.completion_tokens or 0
            if u.prompt_tokens and u.prompt_tokens < 0.5 * est_tokens:
                rec["truncation_suspected"] = True
        msg = resp.choices[0].message
        content = msg.content or ""
        calls = getattr(msg, "tool_calls", None) or []
        rec["raw"].append(
            {
                "content": content[:4000],
                "tool_calls": [c.function.arguments[:4000] for c in calls],
            }
        )
        err = None
        try:
            if mode == "tool":
                if not calls:
                    raise ValueError(
                        "no tool call: you must call submit_decision with your decision"
                    )
                out = calls[0].function.arguments
                out = json.loads(out) if isinstance(out, str) else out
            else:
                out = _parse_json(content)
            if not isinstance(out, dict):
                raise ValueError(  # noqa: TRY004 - invalid model output, not a type bug
                    f"expected a JSON object {_expected_fields(schema)}, got {type(out).__name__}"
                )
            jsonschema.validate(out, schema)
            sem = semantic(out) if semantic else []
            if sem:
                raise ValueError("; ".join(sem))
            rec["output"], rec["valid"] = out, True
            return rec
        except jsonschema.ValidationError as e:
            path = "/".join(str(p) for p in e.absolute_path) or "(top level)"
            err = f"schema error at {path}: {e.message[:300]}. Expected fields: {_expected_fields(schema)}"
        except (ValueError, json.JSONDecodeError) as e:
            err = f"{str(e)[:300]}. Expected fields: {_expected_fields(schema)}"
        rec["errors"].append(err)
        if mode == "tool" and calls:
            messages.append(
                {
                    "role": "assistant",
                    "content": content,
                    "tool_calls": [
                        {
                            "id": c.id,
                            "type": "function",
                            "function": {
                                "name": c.function.name,
                                "arguments": c.function.arguments,
                            },
                        }
                        for c in calls
                    ],
                }
            )
            messages.append(
                {
                    "role": "tool",
                    "tool_call_id": calls[0].id,
                    "content": f"Rejected: {err}. Call submit_decision again.",
                }
            )
        else:
            messages.append({"role": "assistant", "content": content})
            messages.append(
                {
                    "role": "user",
                    "content": f"Your answer was rejected: {err}. Answer again with the corrected JSON only.",
                }
            )
    return rec
