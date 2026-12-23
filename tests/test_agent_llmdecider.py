"""The LLMDecider (shaker/agent/deciders.py) and the orchestrator with a model.

The model is a scripted backend: no network, no Ollama. It answers as the
RulesDecider would, unless a reply is scripted for the question asked. The
whole parameterizations use the fake runner of test_agent_orchestrator.
"""

import dataclasses
import hashlib
import json

import pytest
from test_agent_deciders import Chain
from test_agent_orchestrator import (  # noqa: F401 - quick_probes, autouse
    SAME,
    FakeOperations,
    Interrupted,
    chain_cg,
    journal,
    parameterize,
    quick_probes,
    resume,
    state,
    steps,
)

from shaker.agent import RulesDecider, Stopped
from shaker.agent import llm as llm_module
from shaker.agent.deciders import LLMDecider, NoAnswer, Question, ReplayDecider
from shaker.agent.digests import prompt, prompts_sha256
from shaker.agent.llm import ModelClient, Reply

pytest.importorskip("jsonschema")  # the client validates with it

MODEL = "ollama_chat/test-model"
STUCK = ["A-B-C-D"]  # off in every run, nothing left to fix it (M39)


class Refused(Exception):
    """An endpoint's refusal: not retried."""

    status_code = 401


class Backend:
    """
    A model that answers as the rules do. `script`: (match, reply) pairs, each
    used once, in order, for the first question it matches: a point ("D3"),
    or a test on the question. A reply is text, an answer, an exception to
    raise, or a function that changes the rules' answer.
    """

    def __init__(self, script=()):
        self.script = list(script)
        self.calls = []  # the messages of each request
        self.decider = None

    def __call__(self, client, messages, schema):
        self.calls.append(messages)
        question = self.decider.question
        reply = self._scripted(question)
        if isinstance(reply, BaseException):
            raise reply
        if reply is None or callable(reply):
            answer = RulesDecider().decide(question)
            if callable(reply):
                reply(answer)  # in place
            reply = answer
        text = reply if isinstance(reply, str) else json.dumps(reply)
        return Reply(text, sum(len(m["content"]) for m in messages) // 4, 40)

    def _scripted(self, question):
        for i, (match, reply) in enumerate(self.script):
            if match == question.point or (callable(match) and match(question)):
                del self.script[i]
                return reply
        return None


def model(*script):
    """An LLMDecider on a scripted backend, and the backend."""
    backend = Backend(script)
    decider = LLMDecider(ModelClient(MODEL, complete=backend))
    backend.decider = decider
    return decider, backend


@pytest.fixture
def inputs(tmp_path):
    structure, trajectory = tmp_path / "aa.gro", tmp_path / "aa.xtc"
    structure.write_text("structure")
    trajectory.write_bytes(b"trajectory")
    return structure, trajectory


@pytest.fixture(autouse=True)
def no_waiting(monkeypatch):
    monkeypatch.setattr(llm_module.time, "sleep", lambda s: None)
    monkeypatch.delenv("OLLAMA_API_BASE", raising=False)


def d3():
    """A D3 whose rules' step is the angles of A-B-C-D (R22)."""
    return Question.at("D3", Chain().run().run(off=["A-B-C-D"]).policy)


FLAT = "D02"  # B-C-D-E, a flat torsion: a proper on it is refused (R24)


def flat_proper_too(answer):
    """The rules' step and a proper that R24 refuses."""
    answer["actions"].append({"action": "add_proper", "target": FLAT, "reason": "r"})


def flat_proper_only(answer):
    answer["actions"] = []
    flat_proper_too(answer)


def calls(path):
    """The files in llm/, in order, and their contents."""
    files = sorted((path / "llm").glob("*.json"))
    return [f.name for f in files], [json.loads(f.read_text()) for f in files]


def decisions(path):
    return [e for e in journal(path) if e["event"] == "decision"]


class TestLLMDecider:
    def test_an_answer(self):
        decider, backend = model()
        question = d3()
        answer = decider.decide(question)
        assert answer == RulesDecider().decide(question)
        call = decider.last_call
        assert (call["system"], call["user"]) == prompt(question)
        assert call["point"] == "D3" and call["iteration"] == 3
        assert call["prior"] == [] and not call["nothing_left"]
        assert call["schema"] == question.schema
        assert call["record"]["attempts"] == 1 and call["record"]["failure"] is None
        [messages] = backend.calls
        assert [m["role"] for m in messages] == ["system", "user"]

    def test_described(self):
        decider, _ = model()
        described = decider.describe()
        # settings and versions only: a new field is added here on purpose
        assert set(described) == {
            "decider",
            "model",
            "endpoint",
            "local",
            "allow_cloud",
            "num_ctx",
            "timeout",
            "keep_alive",
            "seed",
            "reasoning_effort",
            "max_reasks",
            "backend",
            "litellm",
            "ollama",
            "prompts_sha256",
        }
        assert described["decider"] == "llm" and described["model"] == MODEL
        assert described["prompts_sha256"] == prompts_sha256()
        assert described["backend"] == "Backend" and described["local"]
        assert described["num_ctx"] == 32768 and described["max_reasks"] == 2
        assert described["ollama"] is None  # not asked: the backend isn't Ollama's
        assert RulesDecider().describe() == {"decider": "rules"}

    def test_an_answer_that_isnt_json_is_asked_again(self):
        decider, backend = model(("D3", "I would add the angles."))
        question = d3()
        assert decider.decide(question) == RulesDecider().decide(question)
        assert decider.last_call["record"]["attempts"] == 2
        assert "Your answer was rejected" in backend.calls[1][-1]["content"]

    def test_coverage_is_checked_before_the_answer_is_returned(self):
        def nothing_too(answer):  # the schema doesn't see it
            nothing = {"action": "no_change", "target": "none", "reason": "r"}
            answer["actions"].append(nothing)

        decider, backend = model(("D3", nothing_too))
        question = d3()
        assert decider.decide(question) == RulesDecider().decide(question)
        reasons = backend.calls[1][-1]["content"]
        assert "no_change can't be combined with other actions" in reasons

    def test_no_valid_answer(self):  # P
        decider, _ = model(*[("D3", "?")] * 3)
        with pytest.raises(NoAnswer, match=rf"no answer from {MODEL} \(invalid\)") as e:
            decider.decide(d3())
        assert e.value.failure == "invalid"
        assert decider.last_call["record"]["attempts"] == 3  # 2 re-asks

    def test_no_reply(self):
        decider, backend = model(("D3", Refused("no such model")))
        with pytest.raises(NoAnswer, match="Refused: no such model") as e:
            decider.decide(d3())
        assert e.value.failure == "endpoint" and len(backend.calls) == 1

    def test_a_refused_step_is_asked_again_with_the_reasons(self):  # P
        decider, backend = model()
        question = d3()
        first = decider.decide(question)
        question.rejected = ["R99 a reason", "R98 another"]
        decider.decide(question)
        prior = decider.last_call["prior"]
        assert prior[0] == {"role": "assistant", "content": json.dumps(first)}
        assert prior[1]["content"].startswith(
            "Code rejected part of your answer:\n- R99 a reason\n- R98 another\n"
        )
        assert "refused again unless the step also changes" in prior[1]["content"]
        assert "not among the actions allowed" not in prior[1]["content"]
        assert backend.calls[1][2:] == prior

    def test_the_re_ask_names_the_actions_not_listed(self):  # P
        question = d3()
        abcd = question.policy.candidates.find("ABCD").id

        def the_proper_alone(answer):  # without its angles (R22)
            answer["actions"] = [
                {"action": "add_proper", "target": abcd, "reason": "r"}
            ]

        decider, _ = model(("D3", the_proper_alone))
        decider.decide(question)
        question.rejected = ["R22 a reason"]
        decider.decide(question)
        reasons = decider.last_call["prior"][1]["content"]
        assert reasons.startswith(
            "Code rejected part of your answer:\n- R22 a reason\n"
            f"- not among the actions allowed on their own: add_proper {abcd}. "
        )

    def test_the_re_asks_of_a_decision_share_one_budget(self):  # P
        decider, _ = model(("D3", "?"), ("D3", "?"), ("D3", None), ("D3", "?"))
        question = d3()
        decider.decide(question)  # both re-asks used
        question.rejected = ["R99 a reason"]
        with pytest.raises(NoAnswer):
            decider.decide(question)
        assert decider.last_call["record"]["attempts"] == 1

    def test_a_new_question_isnt_a_re_ask(self):
        decider, _ = model()
        decider.decide(d3())
        question = d3()
        question.rejected = ["R99 a reason"]  # not the question answered
        decider.decide(question)
        assert decider.last_call["prior"] == []


class TestWithTheOrchestrator:
    def test_accepted(self, tmp_path, inputs):
        rules = parameterize(tmp_path / "rules", inputs, FakeOperations())
        decider, backend = model()
        summary = parameterize(tmp_path / "p", inputs, FakeOperations(), decider)
        assert {k: summary[k] for k in SAME} == {k: rules[k] for k in SAME}
        names, contents = calls(tmp_path / "p")
        assert names == ["001_D3_i3_a1.json"]  # the rules take D1 and D2 (M62)
        d1, d2, event = decisions(tmp_path / "p")
        assert "model" not in d1 and "model" not in d2
        data = (tmp_path / "p" / "llm" / names[0]).read_bytes()
        assert event["model"]["file"] == f"llm/{names[0]}"
        assert event["model"]["sha256"] == hashlib.sha256(data).hexdigest()
        assert event["model"]["model"] == MODEL and event["model"]["attempts"] == 1
        assert contents[0]["record"]["output"] == event["answer"]
        assert summary["model"] == {
            "models": [MODEL],
            "requests": 1,
            "prompt_tokens": sum(
                sum(len(m["content"]) for m in c) // 4 for c in backend.calls
            ),
            "completion_tokens": 40,
            "latency_s": summary["model"]["latency_s"],
            "wait_s": 0.0,
        }
        assert rules["model"] is None
        assert state(tmp_path / "p")["deciders"] == [{**decider.describe(), "from": 1}]
        [described] = [e for e in journal(tmp_path / "p") if e["event"] == "decider"]
        assert described["model"] == MODEL and described["iteration"] == 1

    def test_the_thinking_in_plain_text(self, tmp_path, inputs):
        decider, backend = model(("D3", flat_proper_too))

        def thinking(client, messages, schema):  # every reply comes with its thinking
            reply = backend(client, messages, schema)
            return dataclasses.replace(reply, thinking=f"thought {len(backend.calls)}")

        decider.client.complete = thinking
        parameterize(tmp_path / "p", inputs, FakeOperations(), decider)
        folder = tmp_path / "p" / "llm"
        first = (folder / "001_D3_i3_a1.thinking.txt").read_text()
        assert first.startswith(f"{MODEL}: D3 at iteration 3\n")
        assert "=== reply 1 of 1: thinking\nthought 1\n" in first
        assert "=== its answer\n{" in first
        again = (folder / "002_D3_i3_a2.thinking.txt").read_text()  # the re-ask
        assert "=== asked again; code's reasons\nCode rejected part" in again
        assert "thought 2" in again
        # one per call, beside its JSON, which is numbered as before
        texts = sorted(
            f.name.replace(".thinking.txt", ".json") for f in folder.glob("*.txt")
        )
        assert texts == calls(tmp_path / "p")[0]

    def test_no_thinking_no_text_file(self, tmp_path, inputs):
        decider, _ = model()
        parameterize(tmp_path / "p", inputs, FakeOperations(), decider)
        assert calls(tmp_path / "p")[0]
        assert not list((tmp_path / "p" / "llm").glob("*.txt"))

    def test_refused_asked_again_and_refused_again(self, tmp_path, inputs):  # P
        decider, _ = model(*[("D3", flat_proper_only)] * 2)
        summary = parameterize(tmp_path / "p", inputs, FakeOperations(), decider)
        assert summary["label"] == "failed" and "refused twice" in summary["message"]
        assert summary["decisions"] == 4 and summary["re_asks"] == 1
        names, contents = calls(tmp_path / "p")
        assert names == ["001_D3_i3_a1.json", "002_D3_i3_a2.json"]
        assert contents[0]["prior"] == []
        reasons = contents[1]["prior"][1]["content"]
        assert reasons.startswith("Code rejected part of your answer:\n- R24")

    def test_refused_twice_the_part_that_passes(self, tmp_path, inputs):  # M60
        decider, _ = model(*[("D3", flat_proper_too)] * 2)
        summary = parameterize(tmp_path / "p", inputs, FakeOperations(), decider)
        assert summary["label"] == "accepted" and summary["re_asks"] == 1
        assert steps(tmp_path / "p")[-1] == ("D3", 3, ["add_proper D01"])
        assert summary["history"][-1]["dropped"] == [f"add_proper {FLAT}"]

    def test_refused_then_accepted(self, tmp_path, inputs):
        decider, _ = model(("D3", flat_proper_too))
        summary = parameterize(tmp_path / "p", inputs, FakeOperations(), decider)
        assert summary["label"] == "accepted" and summary["re_asks"] == 1
        assert summary["model"]["requests"] == 2
        assert summary["history"][-1]["dropped"] == []

    def test_no_answer(self, tmp_path, inputs):  # P
        decider, _ = model(*[("D3", "?")] * 3)
        summary = parameterize(tmp_path / "p", inputs, FakeOperations(), decider)
        assert summary["label"] == "failed"
        assert f"no answer from {MODEL} (invalid)" in summary["message"]
        event = decisions(tmp_path / "p")[-1]
        assert event["answer"] is None and event["model"]["failure"] == "invalid"
        assert event["model"]["attempts"] == 3
        names, [content] = calls(tmp_path / "p")
        assert names == ["001_D3_i3_a1.json"] and content["record"]["raw"] == ["?"] * 3
        assert ReplayDecider.from_journal(journal(tmp_path / "p")).answers == []

    @pytest.mark.parametrize("first", [(), (("D3", flat_proper_too),)])
    def test_an_outage_stops_the_run(self, tmp_path, inputs, first):  # M61
        whole = parameterize(tmp_path / "whole", inputs, FakeOperations(), model()[0])
        decider, _ = model(*first, ("D3", Refused("the endpoint is down")))
        with pytest.raises(Stopped, match="the endpoint is down.*resume the run"):
            parameterize(tmp_path / "p", inputs, FakeOperations(), decider)
        assert state(tmp_path / "p")["outcome"] is None
        assert not (tmp_path / "p" / "summary.json").exists()
        assert journal(tmp_path / "p")[-1]["event"] == "stopped"
        assert decisions(tmp_path / "p")[-1]["model"]["failure"] == "endpoint"
        again = resume(tmp_path / "p", FakeOperations(), model()[0])
        assert {k: again[k] for k in SAME} == {k: whole[k] for k in SAME}
        assert steps(tmp_path / "p") == steps(tmp_path / "whole")
        assert len(calls(tmp_path / "p")[0]) == len(first) + 2  # both kept

    def test_resumed_in_the_middle_of_a_decision(self, tmp_path, inputs):
        whole = parameterize(tmp_path / "whole", inputs, FakeOperations(), model()[0])
        cut, _ = model(("D3", Interrupted("in the request")))
        with pytest.raises(Interrupted):
            parameterize(tmp_path / "cut", inputs, FakeOperations(), cut)
        assert calls(tmp_path / "cut")[0] == []
        decider, _ = model()
        again = resume(tmp_path / "cut", FakeOperations(), decider)
        assert {k: again[k] for k in SAME} == {k: whole[k] for k in SAME}
        assert steps(tmp_path / "cut") == steps(tmp_path / "whole")
        assert calls(tmp_path / "cut")[0] == calls(tmp_path / "whole")[0]
        assert len(state(tmp_path / "cut")["deciders"]) == 1  # the same model

    def test_a_resume_with_another_decider_is_recorded(self, tmp_path, inputs):
        # two D3 steps: the torsion's angles, then its proper
        borderline = chain_cg(needs={"C-D-E-F": "proper"})
        cut, _ = model((lambda q: q.policy.iteration == 3, Interrupted("killed")))
        with pytest.raises(Interrupted):
            parameterize(tmp_path / "p", inputs, FakeOperations(borderline), cut)
        summary = resume(tmp_path / "p", FakeOperations(borderline), RulesDecider())
        assert summary["label"] == "accepted"
        found = state(tmp_path / "p")
        named = [(d["decider"], d["from"]) for d in found["deciders"]]
        assert named == [("llm", 1), ("rules", len(found["topologies"]))]
        assert summary["model"]["models"] == [MODEL]
        assert summary["model"]["requests"] == 1  # the first D3


class TestNothingLeft:  # M50
    def test_no_change_ends_the_run(self, tmp_path, inputs):
        stuck = chain_cg(always=STUCK)
        rules = parameterize(tmp_path / "rules", inputs, FakeOperations(stuck))
        decider, _ = model()
        summary = parameterize(tmp_path / "p", inputs, FakeOperations(stuck), decider)
        for key in ("label", "message", "iterations", "itp_to_use", "unfixable"):
            assert summary[key] == rules[key]
        assert summary["label"] == "not_acceptable"
        last = decisions(tmp_path / "p")[-1]
        assert last["point"] == "D3" and last["nothing_left"]
        assert (last["iteration"], last["stage"]) == (4, 4)
        assert last["answer"]["actions"][0]["action"] == "no_change"
        [ended] = [e for e in journal(tmp_path / "p") if e["event"] == "no_change"]
        assert ended["iteration"] == 4
        names, contents = calls(tmp_path / "p")
        assert names[-1] == "002_D3_i4_a1.json" and contents[-1]["nothing_left"]
        assert "The rules have no change left to make" in contents[-1]["user"]
        # the rules aren't asked: they would answer no_change
        assert not any(e.get("nothing_left") for e in decisions(tmp_path / "rules"))

    def test_a_step_the_policy_accepts(self, tmp_path, inputs):
        step = {
            "diagnosis": "A-B-C-D stays off; C-D-E may help",
            "actions": [{"action": "add_angle", "target": "A03", "reason": "try"}],
        }
        decider, _ = model((lambda q: q.nothing_left, step))
        operations = FakeOperations(chain_cg(always=STUCK))
        summary = parameterize(tmp_path / "p", inputs, operations, decider)
        assert summary["label"] == "not_acceptable" and summary["iterations"] == 4
        assert steps(tmp_path / "p")[-1] == ("D3", 4, ["add_angle A03"])
        last_step = state(tmp_path / "p")["steps"][-1]
        assert last_step["nothing_left"] and last_step["kinds"] == ["addition"]
        assert last_step["on_failing"] is False  # neither A-B-C-D nor its alternative
        accepted = [e for e in decisions(tmp_path / "p") if e.get("nothing_left")]
        assert [e["iteration"] for e in accepted] == [4, 5]
        assert accepted[0]["warnings"][0].startswith("S06 C-D-E")
        [ended] = [e for e in journal(tmp_path / "p") if e["event"] == "no_change"]
        assert ended["iteration"] == 5
        # the journal replayed: the same run, M50's questions included
        replay = ReplayDecider.from_journal(journal(tmp_path / "p"))
        operations = FakeOperations(chain_cg(always=STUCK))
        again = parameterize(tmp_path / "q", inputs, operations, replay)
        assert {k: again[k] for k in SAME} == {k: summary[k] for k in SAME}
        assert replay.given == len(replay.answers)


class TestMarks:  # N
    def test_an_addition_on_a_failing_term(self, tmp_path, inputs):
        parameterize(tmp_path / "p", inputs, FakeOperations())
        d1, d2, d3_step = state(tmp_path / "p")["steps"]
        assert "kinds" not in d1 and "kinds" not in d2
        assert d3_step["kinds"] == ["addition"] and d3_step["on_failing"] is True

    def test_a_refinement(self, tmp_path, inputs):
        operations = FakeOperations(chain_cg(always=["A-B-C:narrow"]))
        parameterize(tmp_path / "p", inputs, operations)
        scaled = [
            s
            for s in state(tmp_path / "p")["steps"]
            if any(a["action"] == "scale_k" for a in s["actions"])
        ]
        assert scaled
        assert all(s["kinds"] == ["refinement"] and s["on_failing"] for s in scaled)
