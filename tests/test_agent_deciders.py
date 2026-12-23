"""Tests for shaker/agent/deciders.py.

The RulesDecider's D1–D3 answers are scored with the Phase 0 scorer on every
fixture (plans/phase3-plan.md, "Checked against Phase 0"). Made-up chains test
what the fixtures don't have: unmapped links (R41), repairs, angles before
their dihedral, and a step that the policy refuses as a whole.
"""

import importlib.util
from itertools import combinations
from pathlib import Path

import pytest
from agent_test_data import CHAIN, measured, survey_of

from shaker import compare_bonded
from shaker.agent import Candidates, Policy, Run, Term, Topology
from shaker.agent.build import Action, estimate, set_angle_types
from shaker.agent.deciders import (
    Question,
    ReplayDecider,
    RulesDecider,
    _short,
    _targets,
    actions,
    answer_problems,
    missing_alternatives,
    question_ids,
    rejections,
    schema,
    stuck,
    valid_part,
)
from shaker.agent.policy import Finding

PHASE0 = importlib.util.spec_from_file_location(
    "phase0_scenarios", Path(__file__).parents[1] / "evals" / "phase0" / "scenarios.py"
)
scenarios = importlib.util.module_from_spec(PHASE0)
PHASE0.loader.exec_module(scenarios)

SNAPSHOTS = {"D1": (None, 1), "D2": ("iteration1", 2), "D3": ("later", 3)}
CLEAN = {"ok": True, "stages": {}}


def phase0_cases():
    return scenarios.all_scenarios()


def phase0_answer(sc):
    """The RulesDecider's answer to a Phase 0 scenario, asked as Phase 0 asks it."""
    fx = scenarios.load(sc["id"].split("-")[1])
    state = scenarios.State(fx, *SNAPSHOTS[sc["point"]])
    question = Question(
        sc["point"], state.policy, sc["ids"], schema(sc["point"], sc["ids"])
    )
    return question, RulesDecider().decide(question)


class TestPhase0:
    @pytest.mark.parametrize("sc", phase0_cases(), ids=lambda s: s["id"])
    def test_accepted_by_the_scorer(self, sc):
        jsonschema = pytest.importorskip("jsonschema")
        question, answer = phase0_answer(sc)
        jsonschema.validate(answer, question.schema)
        assert sc["validate"](answer) == []
        assert sc["accept"](answer) == (True, [])
        assert sc.get("policy", lambda a: [])(answer) == []

    @pytest.mark.parametrize(
        ("molecule", "expected"),
        [
            # refinements: every failing term has its term, worst OC first (G)
            ("1MNA", ["scale_k A02", "scale_k D01", "scale_k A03"]),
            # nothing fails: the S08 terms choose the kind
            ("GPC", ["scale_k A03", "scale_k A01"]),
            # failing pairs need 1-3 bonds, so the step holds additions only; the
            # failing angles' refinements wait, the S08 additions join. D03 and
            # D02 are multimodal and fail C3 (M49): they come in OC order.
            (
                "TPP",
                [
                    *(f"add_1_3_bond {p}" for p in ("P15", "P09", "P24")),
                    *(f"add_proper {d}" for d in ("D03", "D02")),
                    *(f"add_1_3_bond {p}" for p in ("P27", "P20")),
                    "add_proper D01",
                    "add_angle A02",
                ],
            ),
        ],
    )
    def test_one_kind_of_fix_per_step(self, molecule, expected):  # G
        _, answer = phase0_answer(scenarios.d3(molecule))
        assert [f"{a['action']} {a['target']}" for a in answer["actions"]] == expected

    def test_d2_one_angle_per_geometry(self):  # R20, R21
        for molecule, kept, left in (("1MNA", "A02", "A03"), ("TPP", "A03", "A05")):
            _, answer = phase0_answer(scenarios.d2(molecule))
            include = {d["id"]: d["include"] for d in answer["decisions"]}
            assert include[kept] and not include[left]

    def test_alternatives_when_nothing_is_left(self, monkeypatch):  # S11, M43
        # Nothing allowed on 1MNA's failing terms: their alternatives stand in,
        # D02 for D01 and D04 (the ring's out-of-plane dihedral) for A03.
        real = Policy.allowed
        exhausted = {"A02", "A03", "D01"}
        monkeypatch.setattr(
            Policy, "allowed", lambda p, id: [] if id in exhausted else real(p, id)
        )
        _, answer = phase0_answer(scenarios.d3("1MNA"))
        found = [f"{a['action']} {a['target']}" for a in answer["actions"]]
        assert found == ["add_proper D02", "add_proper D04"]
        assert "alternative to A03" in answer["actions"][1]["reason"]


# ------------------------------------------------------------ made-up molecules

AA = {
    "distances": {
        **{f"{a}-{b}": [(9.0, 0.5, 1)] for a, b in combinations("ABCDEF", 2)},
        **{pair: [(3.5, 0.3, 1)] for pair in ("A-B", "B-C", "C-D", "D-E", "E-F")},
        "A-C": [(5.0, 0.2, 1)],  # a close pair
    },
    "angles": {
        "A-B-C": [(100, 8, 1)],
        "B-C-D": [(105, 8, 1)],
        "C-D-E": [(110, 30, 1)],  # not stiff
        "D-E-F": [(110, 30, 1)],
        "A-C-D": [(90, 8, 1)],  # skips B
    },
    "dihedrals": {
        "A-B-C-D": [(60, 20, 1)],
        "B-C-D-E": [(0, 1000, 1)],  # flat
        "C-D-E-F": [(0, 1000, 1)],
    },
}
OFF = {  # CG distributions that don't match AA: ✗ and mean-off
    "A-C": [(4.0, 0.2, 1)],
    "A-B-C": [(70, 8, 1)],
    "A-C-D": [(60, 8, 1)],
    "A-B-C-D": [(-60, 20, 1)],
}
KIND = {2: "distances", 3: "angles", 4: "dihedrals"}
BONDS = ("AB", "BC", "CD", "DE", "EF")


class Chain:
    """The chain A-B-C-D-E-F, its candidates and its runs so far."""

    def __init__(self):
        self.candidates = Candidates(CHAIN, measured(**AA))
        self.start = Topology("MOL", {b: {} for b in CHAIN["neighbours"]})
        self.runs = []

    def topology(self, *terms):
        """Bonds along the chain and these terms, e.g. "ABC" or "ABCD"."""
        top = Topology("MOL", self.start.beads)
        kinds = {2: "bond", 3: "angle", 4: "proper"}
        for beads in (*BONDS, *terms):
            top.add(
                estimate(
                    self.candidates, self.candidates.find(beads), kinds[len(beads)]
                )
            )
        set_angle_types(top, self.candidates, 1)
        return top

    def run(self, *terms, off=(), stable=True):
        """Add a run with these terms, in which the terms in `off` don't match AA."""
        cg = {kind: dict(found) for kind, found in AA.items()}
        for name in off:
            cg[KIND[len(name.split("-"))]][name] = OFF[name]
        comparison = compare_bonded(measured(**AA), measured(**cg))
        result = {**CLEAN, "ok": stable}
        self.runs.append(Run(self.topology(*terms), comparison, result))
        return self

    @property
    def policy(self):
        return Policy(self.candidates, self.start, self.runs)

    def step(self):
        """The RulesDecider's D3 step, as "action A-B-C"."""
        answer = RulesDecider().decide(Question.at("D3", self.policy))
        assert self.policy.check(actions(Question.at("D3", self.policy), answer)).ok
        return [
            f"{a['action']} {self.candidates[a['target']].name}"
            for a in answer["actions"]
            if a["action"] != "no_change"
        ]


class TestD3:
    def test_angles_before_their_dihedral(self):  # R22, R26
        chain = Chain().run().run(off=["A-B-C-D"])
        assert chain.step() == ["add_angle A-B-C", "add_angle B-C-D"]

    def test_the_dihedral_if_it_still_fails(self):  # R24
        chain = Chain().run().run("ABC", "BCD", off=["A-B-C-D"])
        assert chain.step() == ["add_proper A-B-C-D"]

    def test_close_pair_angle_then_1_3_bond(self):  # R19
        assert Chain().run().run(off=["A-C"]).step() == ["add_angle A-B-C"]
        chain = Chain().run().run("ABC", off=["A-C"])
        assert chain.step() == ["add_1_3_bond A-C"]

    def test_a_shift_for_a_mean_offset(self):  # R35, R38
        chain = Chain().run().run("ABC", off=["A-B-C"])
        assert chain.step() == ["shift_ref A-B-C"]

    def test_repairs_alone_after_an_unstable_run(self):  # R16, G
        chain = Chain().run().run("ABC", "BCD", "ABCD", off=["A-B-C"], stable=False)
        assert chain.step() == ["set_type10 A-B-C", "set_type10 B-C-D"]

    def test_crash_without_a_repair(self):
        chain = Chain().run()
        chain.runs.append(Run(chain.topology("ABC"), None, {"ok": False, "stages": {}}))
        answer = RulesDecider().decide(Question.at("D3", chain.policy))
        assert [a["action"] for a in answer["actions"]] == ["no_change"]

    def test_no_fix_after_an_unstable_run_without_a_repair(self):  # G, F
        # A-B-C fails and could be shifted, but no dihedral runs through it:
        # nothing can repair the run, and nothing comes before a repair.
        chain = Chain().run().run("ABC", off=["A-B-C"], stable=False)
        step, diagnosis = RulesDecider().step(chain.policy)
        assert step == [] and "no type-1 angle" in diagnosis
        assert chain.step() == []

    def test_after_going_back(self):  # M48, G
        # The unstable run was undone: the step is planned from the run
        # before it, without its changes and without a repair.
        chain = Chain().run().run("ABC", "BCD", off=["A-B-C-D"])
        chain.run("ABC", "BCD", "ABCD", stable=False)
        chain.runs[-1].undone = 2
        assert not chain.policy.repairing
        step, diagnosis = RulesDecider().step(chain.policy)
        assert step == [] and "set_type10" not in diagnosis

    def test_no_s08_target_through_a_near_linear_angle(self):  # M49
        # Both dihedrals are sharp and missed; A-B-C-D runs through B-C-D.
        aa = {
            "angles": {
                "A-B-C": [(100, 8, 1)],
                "B-C-D": [(165, 5, 1)],
                "C-D-E": [(110, 8, 1)],
                "D-E-F": [(115, 8, 1)],
            },
            "dihedrals": {"A-B-C-D": [(60, 20, 1)], "C-D-E-F": [(60, 20, 1)]},
        }
        found = Candidates(CHAIN, measured(**aa))
        policy = Policy(found, Topology("MOL", {b: {} for b in CHAIN["neighbours"]}))
        missed = {"oc": 0.40, "status": "✗", "mean_off": False}
        records = {name: {"term": name, **missed} for name in ("A-B-C-D", "C-D-E-F")}
        _, s08 = _targets(policy, records)
        assert [c.name for c in s08] == ["C-D-E-F"]

    def test_an_action_the_whole_step_refuses_waits(self):  # G, R30
        # A-B-C and A-C-D, which skips B over it, both fail and both are
        # additions; the policy refuses the two together, so the second waits.
        chain = Chain().run().run(off=["A-B-C", "A-C-D"])
        assert chain.step() == ["add_angle A-B-C"]

    def test_nothing_left(self):
        chain = Chain().run().run("ABC", "BCD")
        answer = RulesDecider().decide(Question.at("D3", chain.policy))
        assert answer["actions"] == [
            {
                "action": "no_change",
                "target": "none",
                "reason": "nothing allowed is left",
            }
        ]


class TestAlternatives:  # S11, M43
    # A proper on A-B-C-D whose mean is off has nothing allowed left: a proper
    # has no single reference to shift (R35). Its one alternative is A-B-C-E.
    def stuck_chain(self):
        return Chain().run().run("ABC", "BCD", "ABCD", off=["A-B-C-D"])

    def test_what_to_measure(self):
        chain = self.stuck_chain()
        assert [c.name for c in stuck(chain.policy)] == ["A-B-C-D"]
        # B-C-E too, an angle of A-B-C-E (R31)
        missing = missing_alternatives(chain.policy)
        assert missing == [("A", "B", "C", "E"), ("B", "C", "E")]
        found = rejections(chain.policy, chain.candidates.find("ABCD"))
        assert found == {"A-B-C-E": "not measured"}

    def test_why_each_is_rejected(self):
        chain = alternative_measured()
        policy, failing = chain.policy, chain.candidates.find("ABCD")
        assert missing_alternatives(policy) == []
        # A-B-C-E needs its angle B-C-E first, which skips D over B-C-D (R30)
        found = rejections(policy, failing)
        assert list(found) == ["A-B-C-E"] and found["A-B-C-E"].startswith("R30")
        assert policy.unfixable(failing.id, found) == []
        assert RulesDecider().step(policy)[0] == []

    def test_the_short_reason_names_the_refused_action(self):  # S11, R30
        chain = alternative_measured()
        policy, found = chain.policy, chain.candidates
        bce, bcd = found.find("BCE").id, found.find("BCD").id
        short = rejections(policy, found.find("ABCD"), short=True)
        assert short == {"A-B-C-E": f"refused: add_angle {bce} (R30 with {bcd})"}

    def test_the_short_reason_keeps_other_findings(self):  # S11
        found = Chain().candidates
        abc = found.find("ABC").id
        r36 = Finding("R36", ["A-B-C"], "a reason")
        r30 = Finding("R30", ["A-C-D", "B-C-D"], "not about the step")
        text = _short([Action("scale_k", abc)], [r36, r30], found)
        assert text == f"refused: scale_k {abc}; {r30}; {r36}"


def alternative_measured():
    """
    `TestAlternatives`' chain, with the alternative A-B-C-E and its angle
    B-C-E measured in AA and in every run, which reproduce them.
    """
    chain = TestAlternatives().stuck_chain()
    more = {
        "angles": {"B-C-E": [(100, 8, 1)]},
        "dihedrals": {"A-B-C-E": [(60, 20, 1)]},
    }
    chain.candidates.add(measured(**more))
    for run in chain.runs:
        run.comparison += compare_bonded(
            measured(**more), measured(**more), categories=tuple(more)
        )
    return chain


class TestD1:
    def ask(self, bonds, unmapped=(), distances=None, beads="ABCDE"):
        survey = survey_of(*bonds, beads=beads)
        for link in survey["links"]:
            if "".join(link["beads"]) in unmapped:
                link["kinds"] = ["via_unmapped"]
        distances = {
            "".join(b): (9.0 if "".join(b) not in bonds else 3.5)
            for b in combinations(beads, 2)
        } | (distances or {})
        aa = measured(
            distances={f"{p[0]}-{p[1]}": [(d, 0.2, 1)] for p, d in distances.items()}
        )
        candidates = Candidates(survey, aa)
        policy = Policy(candidates, Topology("MOL", {b: {} for b in beads}))
        question = Question.at("D1", policy)
        answer = RulesDecider().decide(question)
        verdict = policy.check(actions(question, answer))
        assert verdict.ok, [str(e) for e in verdict.errors]
        return sorted(candidates[a.target].name for a in actions(question, answer))

    def test_chemical_bonds(self):  # S03
        assert self.ask(("AB", "BC", "CD", "DE")) == ["A-B", "B-C", "C-D", "D-E"]

    def test_unmapped_link_that_joins_the_molecule(self):  # R41
        found = self.ask(("AB", "BC", "CD", "DE"), unmapped=("CD",))
        assert found == ["A-B", "B-C", "C-D", "D-E"]

    def test_the_shortest_unmapped_link(self):  # R41
        bonds = ("AB", "BC", "CD", "DE", "BD")
        found = self.ask(bonds, unmapped=("CD", "BD"), distances={"CD": 4.5, "BD": 3.8})
        assert found == ["A-B", "B-C", "B-D", "D-E"]

    def test_unmapped_link_not_needed(self):  # R41
        assert self.ask(("AB", "BC", "AC"), unmapped=("AC",), beads="ABC") == [
            "A-B",
            "B-C",
        ]


class TestRepeatedAction:
    def test_it_counts_once(self):
        chain = Chain().run().run()
        question = Question.at("D3", chain.policy)
        id = chain.candidates.find("BCD").id
        answer = {
            "diagnosis": "-",
            "actions": [
                {"action": "add_angle", "target": id, "reason": reason}
                for reason in ("first", "again")
            ],
        }
        assert actions(question, answer) == [Action("add_angle", id, "first")]
        assert question.policy.check(actions(question, answer)).ok


class TestValidPart:  # M60: what is kept of a step refused twice
    def kept(self, chain, *step):
        """("add_angle", "ABC"), ...: the actions kept, as given."""
        beads = {c.id: "".join(c.beads) for c in chain.candidates}
        done = [Action(a, chain.candidates.find(b).id, "why") for a, b in step]
        policy = chain.policy
        assert not policy.check(done).ok
        found = valid_part(policy, done)
        assert not found or policy.check(found).ok
        return [(a.action, beads[a.target]) for a in found]

    def test_the_refused_action_is_left_out(self):
        chain = Chain().run().run()
        step = [("add_proper", "BCDE"), ("add_angle", "ABC"), ("add_angle", "BCD")]
        assert self.kept(chain, *step) == step[1:]  # a flat torsion (R24)

    def test_a_dihedral_before_its_angles(self):  # R22
        chain = Chain().run().run()
        flat, proper = ("add_proper", "BCDE"), ("add_proper", "ABCD")
        angles = [("add_angle", "ABC"), ("add_angle", "BCD")]
        assert self.kept(chain, proper, flat, *angles) == [*angles, proper]

    def test_a_term_both_removed_and_changed(self):
        chain = Chain().run("ABC", "DEF").run("ABC", "DEF", off=["A-B-C"])
        step = [
            ("remove_term", "ABC"),
            ("shift_ref", "ABC"),
            ("remove_term", "DEF"),
            ("add_angle", "BCD"),
        ]
        assert self.kept(chain, *step) == step[2:]  # the other removal stands

    def test_no_removal_without_its_replacement(self):  # R24, R30
        chain = Chain().run("BCD").run("BCD")
        swapped = [("remove_term", "BCD"), ("add_angle", "ACD")]
        step = [*swapped, ("add_angle", "DEF"), ("add_proper", "BCDE")]
        # A-C-D fixes the geometry of B-C-D, which stays: A-C-D goes too
        assert self.kept(chain, *step) == [("add_angle", "DEF")]

    def test_nothing(self):
        chain = Chain().run("BCD").run("BCD")
        assert self.kept(chain, ("add_proper", "BCDE")) == []
        step = [("remove_term", "BCD"), ("add_proper", "BCDE")]
        assert self.kept(chain, *step) == []


class TestQuestion:
    def test_d1_leaves_out_what_is_built(self):
        chain = Chain()
        start = chain.start
        start.add(Term("constraint", ("A", "B"), 1, 0.35))
        ids = question_ids("D1", chain.policy)
        names = [chain.candidates[i].name for i in ids]
        assert "A-B" not in names and "B-C" in names and "A-C" in names  # close pair

    def test_d2_angles_without_a_term(self):
        chain = Chain().run("ABC")
        ids = question_ids("D2", chain.policy)
        assert chain.candidates.find("ABC").id not in ids
        assert chain.candidates.find("BCD").id in ids

    def test_d3_schema(self):
        found = schema("D3", ["A01", "A02"])
        assert "maxItems" not in found["properties"]["actions"]  # G: no cap

    def test_unknown_point(self):
        for point in ("D4", "D5"):
            with pytest.raises(ValueError, match=point):
                Question.at(point, Chain().policy)

    def test_only_d3_has_a_last_question(self):  # M50
        with pytest.raises(ValueError, match="Only D3"):
            Question.at("D2", Chain().run().policy, nothing_left=True)

    def test_each_id_decided_once(self):
        question = Question.at("D1", Chain().policy)
        answer = RulesDecider().decide(question)
        assert answer_problems(question, answer) == []
        answer["decisions"][-1] = dict(answer["decisions"][0])
        [twice, missing] = answer_problems(question, answer)
        assert twice == "decided more than once: P01"
        assert missing == f"not decided: {question.ids[-1]}"


class TestReplayDecider:
    def test_in_order(self):
        question = Question.at("D3", Chain().run().run(off=["A-B-C-D"]).policy)
        first, second = {"diagnosis": "1", "actions": []}, {"diagnosis": "2"}
        decider = ReplayDecider([("D3", first), ("D3", second)])
        found = decider.decide(question)
        found["actions"].append("x")  # a copy: the recorded answer stays
        assert decider.answers[0][1] == {"diagnosis": "1", "actions": []}
        assert decider.decide(question) == second
        with pytest.raises(LookupError, match="no answer left"):
            decider.decide(question)

    def test_wrong_point(self):
        decider = ReplayDecider([("D2", {"decisions": []})])
        with pytest.raises(LookupError, match="for D2, but D1"):
            decider.decide(Question.at("D1", Chain().policy))

    def test_from_journal(self):
        events = [
            {"event": "stage", "stage": "survey"},
            {"event": "decision", "point": "D1", "answer": {"decisions": []}},
            {"event": "decision", "point": "D3", "answer": {"actions": []}},
            {"event": "decision", "point": "D3", "answer": None},  # none given
            {"event": "decision", "point": "D3", "answer": {"actions": [1]}},
        ]
        decider = ReplayDecider.from_journal(events)
        # D3's only: the rules answer the others in every run (M62)
        assert decider.answers == [("D3", {"actions": []}), ("D3", {"actions": [1]})]
