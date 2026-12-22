"""The language-model client (shaker/agent/llm.py), on a fake LiteLLM: no network."""

import json
import subprocess
import sys
import textwrap
import time
import types
from types import SimpleNamespace

import pytest

from shaker.agent import llm
from shaker.agent.llm import ModelClient, Reply, is_local

SCHEMA = {
    "type": "object",
    "properties": {
        "decisions": {
            "type": "array",
            "items": {
                "type": "object",
                "properties": {
                    "id": {"type": "string"},
                    "include": {"type": "boolean"},
                },
                "required": ["id", "include"],
            },
        },
        "note": {"type": "string"},
    },
    "required": ["decisions"],
}
GOOD = '{"decisions": [{"id": "P01", "include": true}]}'


class FakeError(Exception):
    def __init__(self, message="", status_code=None):
        super().__init__(message)
        self.status_code = status_code


class RateLimitError(FakeError):
    pass


class Timeout(FakeError):
    pass


def response(content, prompt=1000, completion=50):
    return SimpleNamespace(
        choices=[SimpleNamespace(message=SimpleNamespace(content=content))],
        usage=SimpleNamespace(prompt_tokens=prompt, completion_tokens=completion),
    )


@pytest.fixture
def fake(monkeypatch):
    """A LiteLLM whose `completion` plays queued replies and errors, and no sleeping."""
    pytest.importorskip("jsonschema")
    module = types.ModuleType("litellm")
    module.queue, module.calls, module.sleeps = [], [], []

    def completion(**kw):
        module.calls.append(kw)
        item = module.queue.pop(0)
        if isinstance(item, Exception):
            raise item
        return item if isinstance(item, SimpleNamespace) else response(item)

    module.completion = completion
    monkeypatch.setitem(sys.modules, "litellm", module)
    monkeypatch.setattr(llm.time, "sleep", module.sleeps.append)
    monkeypatch.delenv("OLLAMA_API_BASE", raising=False)
    return module


def client(**kw):
    return ModelClient("ollama_chat/gpt-oss:120b", **kw)


def ask(c, **kw):
    return c.ask("system", "user", SCHEMA, **kw)


class TestAnswer:
    def test_valid_first_answer(self, fake):
        fake.queue = [GOOD]
        rec = ask(client(seed=3))
        assert rec["valid"] and rec["failure"] is None and rec["attempts"] == 1
        assert rec["output"] == {"decisions": [{"id": "P01", "include": True}]}
        assert (rec["prompt_tokens"], rec["completion_tokens"]) == (1000, 50)
        assert rec["max_context"] == 1050 and not rec["context_full"]
        kw = fake.calls[0]
        assert kw["model"] == "ollama_chat/gpt-oss:120b"
        assert kw["timeout"] == 120 and kw["num_ctx"] == 32768 and kw["seed"] == 3
        assert kw["keep_alive"] == "30m"
        assert kw["response_format"]["json_schema"]["schema"] == SCHEMA
        assert "api_base" not in kw and "reasoning_effort" not in kw
        assert [m["role"] for m in kw["messages"]] == ["system", "user"]

    def test_the_thinking_is_kept(self, fake):
        # LiteLLM gives Ollama's "thinking" as reasoning_content; each attempt's
        # is kept next to its reply, "" when the endpoint returns none
        thought = response("not json")
        thought.choices[0].message.reasoning_content = "first I look at A01"
        fake.queue = [thought, GOOD]
        rec = ask(client())
        assert rec["valid"] and rec["attempts"] == 2
        assert rec["raw"] == ["not json", GOOD]
        assert rec["thinking"] == ["first I look at A01", ""]

    def test_json_in_a_fence_or_after_text(self, fake):
        fake.queue = [f"```json\n{GOOD}\n```", f"Here it is: {GOOD}"]
        assert ask(client())["valid"]
        assert ask(client())["valid"]

    def test_prior_turns_follow_the_prompt(self, fake):
        fake.queue = [GOOD]
        prior = [
            {"role": "assistant", "content": "{}"},
            {"role": "user", "content": "Code rejected part of your answer"},
        ]
        ask(client(), prior=prior)
        assert fake.calls[0]["messages"][2:] == prior

    def test_keep_alive_none_is_left_to_the_server(self, fake):
        fake.queue = [GOOD]
        ask(client(keep_alive=None))
        assert "keep_alive" not in fake.calls[0]


class TestReask:
    def test_invalid_json_is_reasked_with_the_fields(self, fake):
        fake.queue = ["not json", GOOD]
        rec = ask(client())
        assert rec["valid"] and rec["attempts"] == 2 and len(rec["errors"]) == 1
        again = fake.calls[1]["messages"]
        assert again[2] == {"role": "assistant", "content": "not json"}
        assert "Expected fields:" in again[3]["content"]
        assert '"decisions": [{"id", "include"}, ...]' in again[3]["content"]

    def test_a_missing_field_three_times_fails(self, fake):
        fake.queue = ['{"note": "x"}'] * 3
        rec = ask(client())
        assert not rec["valid"] and rec["failure"] == "invalid"
        assert rec["attempts"] == 3 and rec["output"] is None
        assert all("schema error" in e for e in rec["errors"])
        assert "'decisions' is a required property" in rec["errors"][0]

    def test_not_an_object(self, fake):
        fake.queue = ["[1, 2]", GOOD]
        rec = ask(client())
        assert rec["valid"] and "expected a JSON object, got list" in rec["errors"][0]

    def test_coverage_problems_are_reasked(self, fake):
        fake.queue = [
            GOOD,
            '{"decisions": [{"id": "P01", "include": true}, {"id": "P02", "include": false}]}',
        ]

        def check(answer):
            ids = {d["id"] for d in answer["decisions"]}
            return [] if "P02" in ids else ["P02 has no decision"]

        rec = ask(client(), check=check)
        assert rec["valid"] and rec["attempts"] == 2
        assert "P02 has no decision" in fake.calls[1]["messages"][3]["content"]

    def test_a_full_context_is_named(self, fake):
        fake.queue = [response('{"decisions": [', prompt=4000, completion=12300)] * 3
        rec = ask(client(num_ctx=16384))
        assert rec["failure"] == "invalid" and rec["context_full"]
        assert "filled the context window, num_ctx 16384" in rec["errors"][0]


class TestEndpoint:
    def test_a_5xx_is_retried(self, fake):
        fake.queue = [FakeError("parser error", 500), GOOD]
        rec = ask(client())
        assert rec["valid"] and rec["http_retries"] == 1 and fake.sleeps == [2]
        assert rec["errors"][0].startswith("endpoint: FakeError")

    def test_timeouts_end_in_an_endpoint_failure(self, fake):
        fake.queue = [Timeout("timed out")] * 3
        rec = ask(client(retries=2))
        assert not rec["valid"] and rec["failure"] == "endpoint"
        assert rec["http_retries"] == 2 and fake.sleeps == [2, 4]
        assert len(fake.calls) == 3 and rec["attempts"] == 1

    def test_a_rate_limit_waits_longer(self, fake):
        fake.queue = [RateLimitError("slow down", 429), FakeError("overloaded"), GOOD]
        rec = ask(client(busy_waits=(30, 60)))
        assert rec["valid"] and fake.sleeps == [30, 60] and rec["wait_s"] == 90

    def test_a_rate_limit_that_stays_fails(self, fake):
        fake.queue = [RateLimitError("slow down", 429)] * 3
        rec = ask(client(busy_waits=(30, 60)))
        assert rec["failure"] == "endpoint" and fake.sleeps == [30, 60]

    @pytest.mark.parametrize("status", [400, 401, 404])
    def test_a_wrong_request_is_not_retried(self, fake, status):
        fake.queue = [FakeError("no such model", status)]
        rec = ask(client())
        assert rec["failure"] == "endpoint" and len(fake.calls) == 1 and not fake.sleeps

    def test_a_base_exception_stops_the_run(self, fake):
        class UsageLimit(BaseException):
            pass

        def complete(c, messages, schema):
            raise UsageLimit("limit")

        c = ModelClient(
            "claude-code/claude-opus-5-5", allow_cloud=True, complete=complete
        )
        with pytest.raises(UsageLimit):
            ask(c)


class TestRecordedEndpoint:
    @pytest.mark.parametrize(
        "base, recorded",
        [
            ("http://localhost:11434", "http://localhost:11434"),
            ("https://pablo:s3cret@gpu-box.example.org", "https://gpu-box.example.org"),
            (
                "https://llm.example.org:8443/v1?api_key=sk-x#top",
                "https://llm.example.org:8443/v1",
            ),
            ("http://user:pw@[::1]:11434", "http://[::1]:11434"),
        ],
    )
    def test_without_credentials(self, base, recorded):
        c = client(api_base=base, allow_cloud=True)
        assert c.public_endpoint == recorded and c.endpoint == base

    def test_a_provider_name_is_kept(self):
        c = ModelClient("anthropic/claude-opus-5-5", allow_cloud=True)
        assert c.public_endpoint == "anthropic"

    def test_credentials_stay_out_of_the_records(self, fake, tmp_path, monkeypatch):
        base = "https://pablo:s3cret@gpu-box.example.org:8443/v1?api_key=sk-x"
        asked = []
        monkeypatch.setattr(llm, "_ollama_version", lambda e: asked.append(e) or "1")
        fake.queue = [FakeError(f"cannot reach {base}", status_code=500), GOOD]
        c = client(api_base=base, allow_cloud=True, lock_dir=tmp_path)
        rec, described = ask(c), c.describe()
        assert fake.calls[0]["api_base"] == asked[0] == base  # requests use it whole
        public = "https://gpu-box.example.org:8443/v1"
        assert rec["endpoint"] == described["endpoint"] == public
        assert rec["errors"] == [f"endpoint: FakeError: cannot reach {public}"]
        assert c.lock_path.is_file()
        kept = json.dumps([rec, described, [f.name for f in tmp_path.iterdir()]])
        assert not any(secret in kept for secret in ("pablo", "s3cret", "sk-x"))


class TestTruncation:
    def test_a_truncated_prompt_fails_at_once(self, fake):
        fake.queue = [response(GOOD, prompt=100)]
        rec = ask(client(num_ctx=8192), prior=[{"role": "user", "content": "x" * 4000}])
        assert rec["failure"] == "truncated" and rec["truncation_suspected"]
        assert rec["attempts"] == 1 and "raise num_ctx (8192)" in rec["errors"][0]

    def test_only_ollama_is_checked(self, fake):
        fake.queue = [response(GOOD, prompt=1)]
        c = ModelClient("anthropic/claude-opus-5-5", allow_cloud=True)
        rec = c.ask("system", "x" * 4000, SCHEMA)
        assert rec["valid"] and not rec["truncation_suspected"]
        assert "num_ctx" not in fake.calls[0] and "keep_alive" not in fake.calls[0]
        assert rec["num_ctx"] is None and rec["endpoint"] == "anthropic"


class TestConsent:
    def test_local_ollama(self, monkeypatch):
        monkeypatch.delenv("OLLAMA_API_BASE", raising=False)
        assert is_local("ollama_chat/qwen4:35b-a3b-bf16")
        assert is_local("ollama/gpt-oss:120b", "http://127.0.0.1:11434")
        assert is_local("ollama/gpt-oss:120b", "http://[::1]:11434")

    @pytest.mark.parametrize(
        "model", ["ollama_chat/gpt-oss:120b-cloud", "ollama_chat/kimi:cloud"]
    )
    def test_cloud_tags(self, monkeypatch, model):
        monkeypatch.delenv("OLLAMA_API_BASE", raising=False)
        assert not is_local(model)
        with pytest.raises(PermissionError, match="allow_cloud"):
            ModelClient(model)
        assert ModelClient(model, allow_cloud=True).model == model

    @pytest.mark.parametrize(
        "base",
        [
            "http://10.0.0.5:11434",
            "http://localhost.example.org:11434",
            "gpu-box:11434",
        ],
    )
    def test_endpoints_off_the_machine(self, monkeypatch, base):
        monkeypatch.delenv("OLLAMA_API_BASE", raising=False)
        assert not is_local("ollama_chat/gpt-oss:120b", base)

    def test_the_environment_endpoint_counts(self, monkeypatch):
        monkeypatch.setenv("OLLAMA_API_BASE", "http://10.0.0.5:11434")
        assert not is_local("ollama_chat/gpt-oss:120b")
        with pytest.raises(PermissionError):
            ModelClient("ollama_chat/gpt-oss:120b")

    def test_other_providers(self):
        assert not is_local("anthropic/claude-opus-5-5")
        assert not is_local("claude-code/claude-opus-5-5")
        assert is_local("hosted_vllm/my-model", "http://127.0.0.1:8000")
        with pytest.raises(PermissionError):
            ModelClient("anthropic/claude-opus-5-5")


class TestBackend:
    def test_a_backend_replaces_litellm(self, monkeypatch):
        pytest.importorskip("jsonschema")
        monkeypatch.setitem(sys.modules, "litellm", None)
        seen = []

        def complete(c, messages, schema):
            seen.append((c.model, len(messages)))
            return Reply(GOOD, 10, 2)

        c = ModelClient(
            "claude-code/claude-opus-5-5", allow_cloud=True, complete=complete
        )
        rec = ask(c)
        assert rec["valid"] and seen == [("claude-code/claude-opus-5-5", 2)]

    def test_without_the_extra(self, monkeypatch):
        pytest.importorskip("jsonschema")
        monkeypatch.setitem(sys.modules, "litellm", None)
        with pytest.raises(ImportError, match=r"martini-shaker\[agent\]"):
            ask(client())


class TestLock:
    def test_no_lock_without_a_folder_or_for_a_cloud_model(self, tmp_path):
        assert client().lock_path is None
        c = ModelClient(
            "anthropic/claude-opus-5-5", allow_cloud=True, lock_dir=tmp_path
        )
        assert c.lock_path is None

    def test_one_call_at_a_time_across_processes(self, fake, tmp_path):
        c = client(lock_dir=tmp_path / "locks")
        path = c.lock_path
        assert path.parent == tmp_path / "locks"
        path.parent.mkdir()
        holder = subprocess.Popen(
            [
                sys.executable,
                "-c",
                textwrap.dedent(
                    f"""
                    import fcntl, time
                    with open({str(path)!r}, "a") as h:
                        fcntl.flock(h, fcntl.LOCK_EX)
                        print("locked", flush=True)
                        time.sleep(1.0)
                    """
                ),
            ],
            stdout=subprocess.PIPE,
            text=True,
        )
        try:
            assert holder.stdout.readline().strip() == "locked"
            fake.queue = [GOOD]
            start = time.monotonic()
            rec = ask(c)
        finally:
            holder.wait(timeout=10)
        assert rec["valid"]
        assert rec["wait_s"] >= 0.5 and time.monotonic() - start >= 0.5
        assert rec["latency_s"] < 0.5  # the wait isn't counted as the call's
