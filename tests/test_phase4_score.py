"""Phase 4's exit scores (evals/phase4/score_exit.py), on runs of the fake runner with a scripted model."""

import importlib.util
from pathlib import Path

import pytest
from test_agent_llmdecider import (  # noqa: F401 - the fixtures
    STUCK,
    FakeOperations,
    chain_cg,
    model,
    no_waiting,
    parameterize,
    quick_probes,
)

SPEC = importlib.util.spec_from_file_location(
    "phase4_score", Path(__file__).parents[1] / "evals" / "phase4" / "score_exit.py"
)
score_exit = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(score_exit)


@pytest.fixture
def inputs(tmp_path):
    structure, trajectory = tmp_path / "aa.gro", tmp_path / "aa.xtc"
    structure.write_text("structure")
    trajectory.write_bytes(b"trajectory")
    return structure, trajectory


def runs(tmp_path, inputs, **by_mol):
    """
    Model runs in OUT/gpt-oss/<MOL> and the RulesDecider's in BASE/<MOL>: by_mol maps a molecule to
    (behaviour, the model's script).
    """
    out, base = tmp_path / "out", tmp_path / "base"
    for mol, (behaviour, script) in by_mol.items():
        parameterize(base / mol, inputs, FakeOperations(behaviour))
        decider, _ = model(*script)
        parameterize(out / "gpt-oss" / mol, inputs, FakeOperations(behaviour), decider)
    baseline = {mol: base / mol for mol in by_mol}
    return score_exit.score(out, ["gpt-oss"], list(by_mol), baseline)


M50_STEP = {
    "diagnosis": "A-B-C-D stays off",
    "actions": [
        {"action": "add_angle", "target": "A03", "reason": "C-D-E may hold the chain"}
    ],
}


class TestScore:
    def test_the_rules_answers_score_as_the_baseline(self, tmp_path, inputs):
        found, baseline = runs(
            tmp_path, inputs, A=(chain_cg(), ()), B=(chain_cg(always=STUCK), ())
        )
        a, b = found["gpt-oss"]["A"], found["gpt-oss"]["B"]
        assert (a["verdict"], b["verdict"]) == ("same", "same")
        assert score_exit.holds(found["gpt-oss"]) is True
        assert a["measures"]["model_text"] == [] and b["measures"]["model_text"] == []
        assert (a["measures"]["mixed"], a["measures"]["off_failing"]) == (0, 0)
        assert a["measures"]["use"] == 3 and a["measures"]["largest"] > 0
        assert (b["measures"]["m50_questions"], b["measures"]["after_rules"]) == (1, 0)
        table = score_exit.criterion_table(found, baseline, ["A", "B"])
        assert "| gpt-oss | `accepted` = | `not_acceptable` = | yes |" in table

    def test_a_step_after_the_rules_ran_out(self, tmp_path, inputs):  # M50, N
        script = ((lambda q: q.nothing_left, M50_STEP),)
        found, _ = runs(tmp_path, inputs, B=(chain_cg(always=STUCK), script))
        m = found["gpt-oss"]["B"]["measures"]
        assert (m["m50_questions"], m["after_rules"], m["off_failing"]) == (2, 1, 1)
        text = score_exit.details("gpt-oss", "B", found["gpt-oss"]["B"])
        assert "| 4 | D3 (M50) | add_angle A03 | addition | no |" in text
        assert "M50: the model answered no_change at iteration 5." in text

    def test_a_failed_run(self, tmp_path, inputs):  # P
        found, _ = runs(tmp_path, inputs, A=(chain_cg(), [("D1", "?")] * 3))
        run = found["gpt-oss"]["A"]
        assert (
            run["verdict"] == "failed" and score_exit.holds(found["gpt-oss"]) is False
        )
        assert "| A | `failed` |" in score_exit.score_table("gpt-oss", found["gpt-oss"])

    def test_a_missing_run(self, tmp_path, inputs):
        found, _ = runs(tmp_path, inputs, A=(chain_cg(), ()))
        found["gpt-oss"]["B"] = None
        assert score_exit.holds(found["gpt-oss"]) is None


class TestModelText:  # P5
    def run(self, summary, answer, prompt="the digest"):
        events = [{"event": "decision", "answer": answer}]
        return {"summary": summary, "events": events, "prompts": [prompt]}

    def test_found_outside_the_model_fields(self):
        answer = {"diagnosis": "the ring flips between two minima", "actions": []}
        run = self.run(
            {"message": "C3 fails: the ring flips between two minima"}, answer
        )
        assert score_exit.model_text_in_summary(run) == [
            "the ring flips between two minima"
        ]

    def test_objections_are_the_model_own(self):
        answer = {
            "objections": [
                {"id": "A02", "reason": "this angle may not be needed at all"}
            ]
        }
        run = self.run(
            {"objections": [{"reason": "this angle may not be needed at all"}]}, answer
        )
        assert score_exit.model_text_in_summary(run) == []

    def test_text_copied_from_the_prompt_is_code_own(self):
        line = "A-B-C-D ✗ OC 0.37: C3 fails (R24)"
        run = self.run(
            {"message": f"... {line}"}, {"diagnosis": line}, prompt=f"| D01 | {line} |"
        )
        assert score_exit.model_text_in_summary(run) == []


def test_verdicts():
    v = score_exit.verdict
    assert v("accepted", "accepted_with_caveats") == "better"
    assert v("not_acceptable", "accepted") == "worse"
    assert v("needs_review", "not_acceptable") == "worse"
    assert v("failed", "failed") == "failed"
    assert v("accepted", "accepted") == "same"
