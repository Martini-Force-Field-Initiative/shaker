"""Phase 4's model runs (evals/phase4/run_model.py): the models' settings, resumes, and the warm-up, without a model."""

import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

import shaker

SPEC = importlib.util.spec_from_file_location(
    "phase4_run_model", Path(__file__).parents[1] / "evals" / "phase4" / "run_model.py"
)
run_model = importlib.util.module_from_spec(SPEC)
with (
    shaker.set_options()
):  # Phase 3's run_exit.py sets Shaker's options on import: keep the session's
    SPEC.loader.exec_module(run_model)


@pytest.fixture(autouse=True)
def no_environment(monkeypatch):
    monkeypatch.delenv("OLLAMA_API_BASE", raising=False)
    monkeypatch.delenv("CLAUDE_CLI", raising=False)


class TestClients:  # Q, R, S
    def test_local_models(self):
        gpt, qwen = run_model.client("gpt-oss"), run_model.client("qwen4", seed=3)
        assert gpt.model == "ollama_chat/gpt-oss:120b"
        assert (gpt.timeout, gpt.num_ctx, gpt.keep_alive, gpt.seed) == (
            120,
            32768,
            "30m",
            0,
        )
        assert qwen.model == "ollama_chat/qwen4:35b-a3b-bf16"
        assert (qwen.timeout, qwen.num_ctx, qwen.seed) == (420, 49152, 3)
        for c in (gpt, qwen):
            assert (
                c.lock_dir == run_model.LOCKS
                and not c.allow_cloud
                and c.complete is None
            )
            assert c.endpoint == "http://localhost:11434"

    def test_opus_through_claude_code(self):
        opus = run_model.client("opus", seed=3, claude_cli="/opt/claude")
        assert opus.model == "claude-code/claude-opus-5-5" and opus.allow_cloud
        assert opus.timeout == 120 and opus.seed is None and opus.lock_path is None
        assert (
            type(opus.complete).__name__ == "ClaudeCode"
            and opus.complete.cli == "/opt/claude"
        )

    def test_opus_needs_the_path_to_claude(self):
        with pytest.raises(ValueError, match="path to claude"):
            run_model.client("opus")


class TestResume:
    def run(self, model):
        state = {"deciders": [{"decider": "llm", "model": model, "from": 1}]}
        return SimpleNamespace(state=state, path=Path("/runs/TPP"))

    def test_with_the_same_model(self):
        assert (
            run_model.other_model(self.run("ollama_chat/qwen4:35b-a3b-bf16"), "qwen4")
            is None
        )

    def test_with_another_model(self):
        why = run_model.other_model(self.run("ollama_chat/gpt-oss:120b"), "qwen4")
        assert (
            why
            == "/runs/TPP ran with ollama_chat/gpt-oss:120b, not ollama_chat/qwen4:35b-a3b-bf16"
        )
        assert run_model.other_model(SimpleNamespace(state={}, path="x"), "opus")


class TestOllama:  # Q: the batch's warm-up and unload
    def test_warm_and_unload(self, monkeypatch):
        sent = []

        class Response:
            def __enter__(self):
                return self

            def __exit__(self, *exc):
                return False

            def read(self):
                return b"{}"

        def urlopen(request, timeout):
            sent.append((request.full_url, json.loads(request.data), timeout))
            return Response()

        monkeypatch.setattr(run_model, "urlopen", urlopen)
        run_model.ollama("qwen4", "30m")
        run_model.ollama("qwen4", 0)
        url = "http://localhost:11434/api/generate"
        assert sent == [
            (
                url,
                {
                    "model": "qwen4:35b-a3b-bf16",
                    "keep_alive": "30m",
                    "options": {"num_ctx": 49152},
                },
                900,
            ),
            (url, {"model": "qwen4:35b-a3b-bf16", "keep_alive": 0}, 900),
        ]
        with pytest.raises(SystemExit, match="isn't a local model"):
            run_model.ollama("opus", "30m")


class TestArguments:
    def test_run(self):
        args = run_model.parse(
            ["run", "qwen4", "TPP", "/out", "--profile", "smoke", "--cores", "40"]
        )
        assert (args.model, args.mol, args.profile, args.cores, args.seed) == (
            "qwen4",
            "TPP",
            "smoke",
            40,
            0,
        )
        assert args.variant == []
        args = run_model.parse(
            ["run", "opus", "GPC", "/out", "--variant", "one_proper_per_step"]
        )
        assert args.profile == "dev" and args.variant == ["one_proper_per_step"]

    def test_unknown_variant_or_model(self):
        for argv in (
            ["run", "qwen4", "TPP", "/out", "--variant", "x"],
            ["warm", "llama"],
        ):
            with pytest.raises(SystemExit):
                run_model.parse(argv)
