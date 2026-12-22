"""
The agent's language-model client (plans/phase4-plan.md, decisions P–S).

`ModelClient.ask` sends one decision's prompt and returns a record of the call:
the answer, a JSON object checked against the decision's schema, or why there
is none. Whatever the backend, the client takes the JSON out of the reply and
validates it itself. A provider's JSON-schema mode (Ollama's ``format``, a cloud
API's structured output) only makes a valid first answer likelier (R).

- **Re-asks:** an answer that isn't JSON, breaks the schema or fails the
  caller's coverage check is asked again, with the reasons and the expected
  fields, up to `max_reasks` times (P). The policy's re-ask is the
  orchestrator's.
- **Endpoint errors:** a 5xx or a timeout is retried a few times, a rate limit
  or an overloaded service after longer waits. Then the call fails (``failure``
  "endpoint"): a technical failure, not the model's.
- **Ollama:** `num_ctx` is always sent, because Ollama silently cuts a prompt
  longer than its window (P3), and a prompt counted much shorter than it was
  sent fails the call (``failure`` "truncated"). `keep_alive` keeps the model
  loaded between a molecule's decisions. With `lock_dir`, processes that share
  a local model send one call at a time, and the timeout counts from the send
  (Q).
- **Consent:** a model `is_local` refuses needs `allow_cloud` (R).
- **Records:** the endpoint is recorded without a user, password or query
  string, which can hold credentials (`public_endpoint`); requests use it
  whole.

LiteLLM and jsonschema come with the ``agent`` extra and are imported on the
first call.
"""

import contextlib
import fcntl
import ipaddress
import json
import os
import re
import time
from dataclasses import dataclass
from importlib import metadata
from pathlib import Path
from urllib.parse import urlparse
from urllib.request import urlopen

OLLAMA = ("ollama/", "ollama_chat/")
OLLAMA_DEFAULT = "http://localhost:11434"  # LiteLLM's, after OLLAMA_API_BASE
# the request itself is wrong: sending it again won't help
NO_RETRY = (400, 401, 403, 404)
BUSY = (429, 503, 529)  # a rate limit, an unavailable or an overloaded service
TRUNCATED = 0.5  # a prompt counted below half the tokens expected was cut (P3)
FULL = 0.98  # a request that used this much of num_ctx filled the window
EXTRA = "the language-model client needs the agent extra: pip install 'martini-shaker[agent]'"


@dataclass
class Reply:
    """What a backend returns for one request."""

    content: str
    prompt_tokens: int = 0
    completion_tokens: int = 0
    thinking: str = ""  # the reasoning before the reply, when the endpoint returns it


def is_local(model, api_base=None):
    """
    Whether calls to `model` stay on this machine.

    An Ollama model is local unless its tag is a cloud one (``:cloud``,
    ``-cloud``) or its endpoint isn't a loopback address: `api_base`, else
    ``OLLAMA_API_BASE``, else Ollama's default, as LiteLLM picks it. Any other
    model is local only behind an explicit loopback `api_base`.

    >>> is_local("ollama_chat/gpt-oss:120b")
    True
    >>> is_local("ollama_chat/gpt-oss:120b-cloud")
    False
    >>> is_local("anthropic/claude-opus-5-5")
    False
    """
    if model.startswith(OLLAMA):
        tag = model.split("/", 1)[1].rpartition(":")[2]
        if tag == "cloud" or tag.endswith("-cloud"):
            return False
        return _loopback(
            api_base or os.environ.get("OLLAMA_API_BASE") or OLLAMA_DEFAULT
        )
    return api_base is not None and _loopback(api_base)


def _loopback(url):
    host = urlparse(url).hostname
    if host is None:
        return False
    if host == "localhost":
        return True
    try:
        return ipaddress.ip_address(host).is_loopback
    except ValueError:  # a host name other than localhost
        return False


class ModelClient:
    """
    One language model, and how to call it.

    Parameters
    ----------
    model : str
        LiteLLM's name for it, e.g. ``"ollama_chat/gpt-oss:120b"`` or
        ``"anthropic/claude-opus-5-5"``.
    api_base : str, optional
        The endpoint, if not the provider's default.
    allow_cloud : bool
        Consent to send prompts off this machine (R), needed for any model
        `is_local` refuses.
    timeout : float
        Seconds a request may take once sent (S: 120 for gpt-oss and Opus, 420
        for qwen4).
    num_ctx : int
        Ollama only: the context window in tokens, prompt and reply together.
        Always sent (P3). Q: 32768 for gpt-oss, 49152 for qwen4.
    keep_alive : str, optional
        Ollama only: how long the model stays loaded after a call (Q). None
        leaves it to the server.
    seed, reasoning_effort : optional
        Passed on when set.
    max_reasks : int
        Re-asks for an answer that isn't valid (P).
    retries : int
        Further tries after an endpoint error or a timeout.
    busy_waits : tuple of float
        Seconds to wait before each further try after a rate limit or an
        overloaded service.
    lock_dir : str or Path, optional
        Processes calling the same local model through this folder take turns
        (a file lock per model and endpoint, Q).
    complete : callable, optional
        The backend, ``complete(client, messages, schema) -> Reply``; LiteLLM
        by default. Our Phase 4 runs pass headless Claude Code here
        (``evals/phase4/claude_code.py``).
    """

    def __init__(
        self,
        model,
        *,
        api_base=None,
        allow_cloud=False,
        timeout=120,
        num_ctx=32768,
        keep_alive="30m",
        seed=None,
        reasoning_effort=None,
        max_reasks=2,
        retries=2,
        busy_waits=(30, 60, 120, 240),
        lock_dir=None,
        complete=None,
    ):
        if not allow_cloud and not is_local(model, api_base):
            raise PermissionError(
                f"{model} would send prompts off this machine: that needs allow_cloud=True"
            )
        self.model, self.api_base, self.allow_cloud = model, api_base, allow_cloud
        self.timeout, self.num_ctx, self.keep_alive = timeout, num_ctx, keep_alive
        self.seed, self.reasoning_effort = seed, reasoning_effort
        self.max_reasks, self.retries, self.busy_waits = max_reasks, retries, busy_waits
        self.lock_dir = Path(lock_dir) if lock_dir else None
        self.complete = complete
        self.ollama = model.startswith(OLLAMA)

    @property
    def endpoint(self):
        """Where requests go: the endpoint, or the provider for its default."""
        if self.api_base:
            return self.api_base
        if self.ollama:
            return os.environ.get("OLLAMA_API_BASE") or OLLAMA_DEFAULT
        return self.model.split("/", 1)[0]

    @property
    def public_endpoint(self):
        """The endpoint as records keep it: no user, password, query or fragment."""
        parts = urlparse(self.endpoint)
        if not parts.netloc:  # a provider's name, e.g. "anthropic"
            return self.endpoint
        host = parts.hostname or ""
        host = f"[{host}]" if ":" in host else host  # IPv6
        host += f":{parts.port}" if parts.port else ""
        return parts._replace(netloc=host, query="", fragment="").geturl()

    @property
    def lock_path(self):
        """The file the processes sharing this local model lock, or None."""
        if self.lock_dir is None or not self.ollama:
            return None
        name = f"{self.public_endpoint}_{self.model}"
        name = re.sub(r"[^A-Za-z0-9._-]+", "_", name)
        return self.lock_dir / f"{name}.lock"

    def ask(self, system, user, schema, check=None, prior=(), reasks=None):
        """
        One decision: the answer, or why there is none.

        Parameters
        ----------
        system, user : str
            The prompts.
        schema : dict
            The JSON schema of the answer.
        check : callable, optional
            ``check(answer) -> [problem, ...]``: the decision's coverage checks.
            An answer with problems is re-asked with them.
        prior : sequence of dict
            Turns after the user prompt, e.g. an earlier answer and the
            policy's reasons for refusing it.
        reasks : int, optional
            The re-asks this call may use, if fewer than `max_reasks` are
            left for the decision (P).

        Returns
        -------
        dict
            Plain data, as written to ``llm/``: ``output`` (the answer, or
            None), ``valid``, ``failure`` (None, "invalid", "endpoint" or
            "truncated"), ``attempts``, ``errors``, ``http_retries``,
            ``latency_s`` (from send to reply), ``wait_s`` (for the lock, or
            after an error), ``prompt_tokens``, ``completion_tokens``,
            ``max_context`` (the largest prompt plus reply of one request),
            ``context_full`` (a request filled ``num_ctx``, Ollama only),
            ``truncation_suspected``, ``raw`` (each reply's text) and
            ``thinking`` (each reply's reasoning, "" when the endpoint returns
            none; it takes most of ``completion_tokens``).
        """
        jsonschema = _import("jsonschema")
        if self.complete is None:
            _import("litellm")  # missing, it raises here, not as an endpoint error
        messages = [
            {"role": "system", "content": system},
            {"role": "user", "content": user},
            *prior,
        ]
        rec = {
            "model": self.model,
            "endpoint": self.public_endpoint,
            "seed": self.seed,
            "num_ctx": self.num_ctx if self.ollama else None,
            "output": None,
            "valid": False,
            "failure": None,
            "attempts": 0,
            "errors": [],
            "http_retries": 0,
            "latency_s": 0.0,
            "wait_s": 0.0,
            "prompt_tokens": 0,
            "completion_tokens": 0,
            "max_context": 0,
            "context_full": False,
            "truncation_suspected": False,
            "raw": [],
            "thinking": [],
        }
        for _ in range((self.max_reasks if reasks is None else reasks) + 1):
            rec["attempts"] += 1
            expected = sum(len(m["content"]) for m in messages) / 4
            reply = self._send(messages, schema, rec)
            if reply is None:
                rec["failure"] = "endpoint"
                return rec
            used = reply.prompt_tokens + reply.completion_tokens
            rec["prompt_tokens"] += reply.prompt_tokens
            rec["completion_tokens"] += reply.completion_tokens
            rec["max_context"] = max(rec["max_context"], used)
            rec["raw"].append(reply.content)
            rec["thinking"].append(reply.thinking)
            if self.ollama and used >= FULL * self.num_ctx:
                rec["context_full"] = True
            if (
                self.ollama
                and reply.prompt_tokens
                and reply.prompt_tokens < TRUNCATED * expected
            ):
                rec["truncation_suspected"] = True
                rec["failure"] = "truncated"
                rec["errors"].append(
                    f"truncated: the prompt counted {reply.prompt_tokens} tokens, about "
                    f"{expected:.0f} were sent; raise num_ctx ({self.num_ctx})"
                )
                return rec
            try:
                answer = _parse_json(reply.content)
                if not isinstance(answer, dict):
                    raise ValueError(  # noqa: TRY004 - an invalid answer, not a type bug
                        f"expected a JSON object, got {type(answer).__name__}"
                    )
                jsonschema.validate(answer, schema)
                problems = check(answer) if check else []
                if problems:
                    raise ValueError("; ".join(problems))
            except jsonschema.ValidationError as error:
                path = "/".join(str(p) for p in error.absolute_path) or "(top level)"
                reason = f"schema error at {path}: {error.message[:300]}"
            except ValueError as error:  # json.JSONDecodeError too
                reason = str(error)[:300]
            else:
                rec["output"], rec["valid"] = answer, True
                return rec
            if self.ollama and used >= FULL * self.num_ctx:
                reason += (
                    f" (the reply filled the context window, num_ctx {self.num_ctx})"
                )
            reason += f". Expected fields: {_expected_fields(schema)}"
            rec["errors"].append(reason)
            messages += [
                {"role": "assistant", "content": reply.content},
                {
                    "role": "user",
                    "content": f"Your answer was rejected: {reason}. "
                    "Answer again with the corrected JSON only.",
                },
            ]
        rec["failure"] = "invalid"
        return rec

    def describe(self):
        """
        The settings and versions a parameterization records for its decider
        (plans/phase4-plan.md, "Files"): plain data, no secrets.
        """
        found = {
            "model": self.model,
            "endpoint": self.public_endpoint,
            "local": is_local(self.model, self.api_base),
            "allow_cloud": self.allow_cloud,
            "num_ctx": self.num_ctx if self.ollama else None,
            "timeout": self.timeout,
            "keep_alive": self.keep_alive if self.ollama else None,
            "seed": self.seed,
            "reasoning_effort": self.reasoning_effort,
            "max_reasks": self.max_reasks,
            "backend": "litellm"
            if self.complete is None
            else getattr(self.complete, "__name__", type(self.complete).__name__),
            "litellm": _version("litellm-core") or _version("litellm"),
            "ollama": None,
        }
        if self.ollama and self.complete is None:
            found["ollama"] = _ollama_version(self.endpoint)
        return found

    def _send(self, messages, schema, rec):
        """One request, retried after endpoint errors; None if none got through."""
        busy, tries = iter(self.busy_waits), 0
        while True:
            try:
                with self._turn(rec):
                    start = time.monotonic()
                    try:
                        return self._complete(messages, schema)
                    finally:
                        rec["latency_s"] += time.monotonic() - start
            # Deliberate catch-all: any backend failure is retried or recorded.
            # A subscription's usage limit (evals/phase4) is a BaseException and
            # stops the run instead.
            except Exception as error:  # noqa: BLE001
                status = getattr(error, "status_code", None)
                text = str(error).replace(self.endpoint, self.public_endpoint)
                rec["errors"].append(f"endpoint: {type(error).__name__}: {text[:200]}")
                if status in NO_RETRY:
                    return None
                if (
                    status in BUSY
                    or type(error).__name__
                    in ("RateLimitError", "ServiceUnavailableError")
                    or "overloaded" in str(error).lower()
                ):
                    wait = next(busy, None)
                else:
                    tries += 1
                    wait = 2 * tries if tries <= self.retries else None
                if wait is None:
                    return None
                rec["http_retries"] += 1
                rec["wait_s"] += wait
                time.sleep(wait)

    @contextlib.contextmanager
    def _turn(self, rec):
        """Wait for this local model's lock, if there is one."""
        path = self.lock_path
        if path is None:
            yield
            return
        path.parent.mkdir(parents=True, exist_ok=True)
        with open(path, "a") as handle:
            start = time.monotonic()
            fcntl.flock(handle, fcntl.LOCK_EX)
            rec["wait_s"] += time.monotonic() - start
            try:
                yield
            finally:
                fcntl.flock(handle, fcntl.LOCK_UN)

    def _complete(self, messages, schema):
        if self.complete is not None:
            return self.complete(self, messages, schema)
        litellm = _import("litellm")
        litellm.suppress_debug_info = True
        kw = {
            "model": self.model,
            "messages": messages,
            "timeout": self.timeout,
            "response_format": {
                "type": "json_schema",
                "json_schema": {"name": "decision", "schema": schema},
            },
        }
        if self.api_base:
            kw["api_base"] = self.api_base
        if self.ollama:
            kw["num_ctx"] = self.num_ctx
            if self.keep_alive is not None:
                kw["keep_alive"] = self.keep_alive
        if self.seed is not None:
            kw["seed"] = self.seed
        if self.reasoning_effort:
            kw["reasoning_effort"] = self.reasoning_effort
        response = litellm.completion(**kw)
        usage, message = getattr(response, "usage", None), response.choices[0].message
        return Reply(
            message.content or "",
            getattr(usage, "prompt_tokens", 0) or 0,
            getattr(usage, "completion_tokens", 0) or 0,
            getattr(message, "reasoning_content", None) or "",  # Ollama's "thinking"
        )


def _version(distribution):
    try:
        return metadata.version(distribution)
    except metadata.PackageNotFoundError:
        return None


def _ollama_version(endpoint):
    """The Ollama server's version, or None if it doesn't answer at once."""
    try:
        with urlopen(f"{endpoint.rstrip('/')}/api/version", timeout=5) as response:
            return json.loads(response.read()).get("version")
    except (OSError, ValueError):
        return None


def _import(name):
    try:
        return __import__(name)
    except ImportError as error:
        raise ImportError(EXTRA) from error


def _expected_fields(schema):
    """The answer's fields as a re-ask lists them, e.g. ``{"decisions": [{"id", ...}, ...]}``."""
    fields = []
    for key, value in schema.get("properties", {}).items():
        items = value.get("items")
        if (
            value.get("type") == "array"
            and isinstance(items, dict)
            and "properties" in items
        ):
            inner = ", ".join(f'"{p}"' for p in items["properties"])
            fields.append(f'"{key}": [{{{inner}}}, ...]')
        else:
            fields.append(f'"{key}"')
    return "{" + ", ".join(fields) + "}"


def _parse_json(text):
    """The JSON in a reply: bare, in a code fence, or after some text."""
    text = (text or "").strip()
    fenced = re.search(r"```(?:json)?\s*(.*?)```", text, re.DOTALL)
    if fenced:
        text = fenced.group(1).strip()
    if not text.startswith(("{", "[")):
        i = text.find("{")
        text = text[i:] if i >= 0 else text
    return json.loads(text)
