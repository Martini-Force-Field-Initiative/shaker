"""Tests for shaker/agent/digests.py.

The digests of the Phase 0 questions, and of made-up chains for what the
fixtures don't have: rigid units and dummies, a repair, a run gone back from,
the last question (M50) and failing terms with nothing allowed (S11).
"""

import re
from importlib.resources import files

import pytest
from agent_test_data import CHAIN, measured, survey_of
from test_agent_deciders import AA, Chain, alternative_measured, scenarios

from shaker.agent import Candidates, Policy, Site, Topology
from shaker.agent.deciders import Question
from shaker.agent.digests import _constructions, _tag, digest, prompt
from shaker.agent.topology import Change

PATHS = re.compile(r"/local|/home|/tmp|\.(itp|gro|xtc|tpr|mdp|npz|json)\b")


def row(text, id):
    """The last table row of this candidate ID: the comparison's."""
    return [line for line in text.splitlines() if line.startswith(f"| {id} |")][-1]


@pytest.fixture(scope="module")
def phase0():
    return {sc["id"]: sc for sc in scenarios.all_scenarios() if sc["point"] == "D3"}


class TestPhase0:
    def test_every_question_has_a_digest(self, phase0):
        assert len(phase0) == 3
        for sc in phase0.values():
            text = digest(sc["question"])
            assert text == sc["digest"]
            assert not PATHS.search(text), sc["id"]
            for id in sc["question"].ids:
                assert f"| {id} |" in text, (sc["id"], id)

    def test_d3_shows_how_c3_judges_each_term(self, phase0):
        text = phase0["D3-1MNA-tagged"]["digest"]
        assert "FAILING" in row(text, "A02")
        assert "exempt: inside a constraint triangle (R18)" in row(text, "A04")
        assert "near the limit" in row(text, "A01")
        assert "optional_fix" in row(text, "A01")  # S08
        assert "add_proper" in row(text, "D02")  # the actions the policy allows
        assert "- A02 CO1-ARO1-ARO2: 0.35 0.53" in text  # OC in each run


class TestPrompt:
    def test_the_package_prompts(self):
        prompts = files("shaker.agent") / "prompts"
        assert sorted(f.name for f in prompts.iterdir()) == ["D3.md", "system.md"]
        for name in ("system", "D3"):
            text = (prompts / f"{name}.md").read_text()
            assert text.strip()
            # the same for every molecule: no candidate ID, which only the digest has
            assert not re.search(r"\b[PAD][0-9]{2,}\b", text), name
            # nor names a model can't know: our documents, classes and steps
            for word in ("divide", "skill", "orchestrator", "survey"):
                assert word not in text.lower(), (name, word)

    def test_instructions_then_the_digest(self):
        question = Question.at("D3", Chain().run().run(off=["A-B-C"]).policy)
        system, user = prompt(question)
        instructions = (files("shaker.agent") / "prompts" / "D3.md").read_text()
        assert (
            system
            == (files("shaker.agent") / "prompts" / "system.md").read_text().strip()
        )
        assert user == f"{instructions.strip()}\n\n---\n\n{digest(question)}"


class TestConstructions:
    def test_a_rigid_unit_and_a_dummy(self):  # X08, X10
        survey = survey_of(*("AB", "BC", "CD", "DE", "EF"), dummies={"F": ["D", "E"]})
        found = Candidates(survey, measured(**AA))
        start = Topology("MOL", {b: {"type": "SC1"} for b in CHAIN["neighbours"]})
        start.units.append(
            {
                "beads": ["A", "B", "C"],
                "frame": ["A", "B"],
                "sites": ["C"],
                "kind": "frame",
                "worst_max": 0.123,
            }
        )
        start.add(Site("C", "virtual_sitesn", 3, ["A", "B"], [0.5, 0.5]))
        text = _constructions(Policy(found, start))
        assert "Rigid unit A-B-C" in text and "C as virtual sites" in text
        assert "Its virtual sites are at most 0.12 Å from their AA positions." in text
        assert "Dummy F: a virtual site placed from D-E" in text

    def test_fragments_joined_through_their_dummies(self):  # X08
        survey = survey_of(
            *("AB", "BC", "AC", "DE", "EF", "DF"),
            beads="ABCUDEFV",
            dummies={"U": ["A", "B", "C"], "V": ["D", "E", "F"]},
            dummy_links=[{"dummies": ("U", "V"), "beads": ("C", "D"), "kinds": []}],
        )
        found = Candidates(survey, measured(distances={"C-D": [(3, 0.1, 1)]}))
        start = Topology("MOL", {b: {} for b in "ABCUDEFV"})
        text = _constructions(Policy(found, start))
        # said as what it is: a model hasn't read the papers' name for it
        assert (
            "- Two rigid fragments joined only through their dummies U-V (X08)" in text
        )
        assert "divide" not in text.lower()
        pair = found.find("CD")  # a term through a dummy is tagged "link"
        assert _tag(Policy(found, start), pair, "link") == "joins_fragments"


class TestD3:
    def test_repair(self):  # G
        chain = Chain().run().run("ABC", "BCD", "ABCD", off=["A-B-C"], stable=False)
        text = digest(Question.at("D3", chain.policy))
        assert "The last run was unstable" in text
        assert "set_type10" in row(text, chain.candidates.find("ABC").id)
        assert "UNSTABLE" in text

    def test_after_going_back(self):  # M48, S16
        chain = Chain().run().run("ABC", "BCD", off=["A-B-C-D"])
        chain.run("ABC", "BCD", "ABCD", stable=False)
        chain.runs[-1].undone = 2
        text = digest(Question.at("D3", chain.policy))
        assert "went back to iteration 2's itp (M48): iterations 3 are undone" in text
        assert "| 3 | added " in text and "undone (went back to 2)" in text
        assert "The last run was unstable" not in text
        assert "Run of iteration 2: stable" in text  # the kept run

    def test_the_last_question(self):  # M50
        policy = Chain().run().run("ABC", "BCD").policy
        assert "M50" not in digest(Question.at("D3", policy))
        assert "M50" in digest(Question.at("D3", policy, nothing_left=True))

    def test_only_d3_is_shown_to_a_model(self):  # M62
        with pytest.raises(ValueError, match="isn't asked at D2"):
            digest(Question.at("D2", Chain().run().policy))

    def test_next_stage_early(self):  # M44, M45
        chain = Chain().run()
        policy = Policy(chain.candidates, chain.start, chain.runs, stage=3)
        assert "stage 3's changes are allowed now (M44, M45)" in digest(
            Question.at("D3", policy)
        )

    def test_failing_terms_with_nothing_allowed(self):  # S11
        chain = Chain().run().run("ABC", "BCD", "ABCD", off=["A-B-C-D"])
        text = digest(Question.at("D3", chain.policy))
        assert "no allowed action of their own" in text
        assert "  - alternative A-B-C-E: not measured" in text

    def test_the_refused_action_of_an_alternative(self):  # S11, R30
        chain = alternative_measured()
        found = chain.candidates
        text = digest(Question.at("D3", chain.policy))
        abce, bce, bcd = (found.find(x).id for x in ("ABCE", "BCE", "BCD"))
        line = (
            f"  - alternative {abce} A-B-C-E: refused: add_angle {bce} (R30 with {bcd})"
        )
        assert line in text.splitlines()

    def test_where_each_term_came_from(self):
        chain = Chain().run().run("ABC")
        policy = chain.policy
        assert "| added |" not in digest(Question.at("D3", policy))
        term = policy.topology.find(("A", "B", "C"))
        term.changes = [Change(2, "S07"), Change(3, "R35")]
        policy.topology.find(("A", "B")).changes = [Change(1, "Q99")]
        text = digest(Question.at("D3", policy))
        # in the actions' words, not by rule ID; one it doesn't know by its ID
        assert "iteration 2 (add_angle); changed at iteration 3 (shift_ref)" in text
        assert "| iteration 1 (Q99) |" in text
        assert "S07" not in text and "R35" not in text

    def test_a_type_10_angle_names_its_dihedrals(self):  # R16, R40
        chain = Chain().run().run("ABC", "BCD", "ABCD")
        policy, found = chain.policy, chain.candidates
        policy.topology.find(("B", "C", "D")).funct = 10
        text = digest(Question.at("D3", policy))
        abcd = found.find("ABCD").id
        assert f"| angle type 10, through {abcd} |" in row(text, found.find("BCD").id)
        assert "| angle type 1 |" in row(text, found.find("ABC").id)

    def test_a_skip_bead_angle_names_the_chain_angles_it_spans(self):  # R30
        chain = Chain().run().run("ABC")
        found = chain.candidates
        text = digest(Question.at("D3", chain.policy))
        abc, bcd = found.find("ABC").id, found.find("BCD").id
        assert f"skips B (spans {abc},{bcd})" in row(text, found.find("ACD").id)
        assert "skips" not in row(text, abc)
        assert "skip_bead" not in text
