"""Tests for shaker/agent/topology.py: the topology model and the itp it writes."""

import re
from pathlib import Path

import pytest

from shaker.agent import Change, Exclusion, Site, Term, Topology

KNOWN = Path(__file__).parent / "data" / "topologies"
KNOWN_ITPS = sorted(p.stem for p in KNOWN.glob("*.itp"))

MAPPING = {
    "MOL": {
        "A": {"type": "SC3", "charge": 0, "atoms": ["C1"]},
        "B": {"type": "TC5", "charge": -1, "atoms": ["C2"]},
        "C": {"type": "TC5", "charge": 0, "mass": 45.0, "atoms": ["C3"]},
        "D": {"type": "U", "charge": 0, "atoms": ["C1", "C2", "C3"]},
    }
}


def read_itp(path):
    """``{section: [fields of each line]}``, without comments (an independent reader)."""
    sections, current = {}, None
    for line in Path(path).read_text().splitlines():
        line = line.split(";")[0].strip()
        if header := re.fullmatch(r"\[\s*(\w+)\s*\]", line):
            current = sections.setdefault(header.group(1), [])
        elif line:
            current.append(line.split())
    return sections


def topology_from(itp):
    """Build the `Topology` that a parsed itp describes."""
    atoms = itp["atoms"]
    name = {a[0]: a[4] for a in atoms}
    top = Topology(
        itp["moleculetype"][0][0],
        {
            a[4]: {"type": a[1], "charge": float(a[6])}
            | ({"mass": float(a[7])} if len(a) > 7 else {})
            for a in atoms
        },
    )
    for section, kind, n in (
        ("bonds", "bond", 2),
        ("constraints", "constraint", 2),
        ("angles", "angle", 3),
    ):
        for row in itp.get(section, []):
            values = [float(v) for v in row[n + 1 :]]
            beads = [name[i] for i in row[:n]]
            top.add(Term(kind, beads, int(row[n]), *values[:1], k=(values + [None])[1]))
    for row in itp.get("dihedrals", []):
        beads = [name[i] for i in row[:4]]
        if row[4] == "2":
            top.add(Term("improper", beads, 2, float(row[5]), k=float(row[6])))
            continue
        wave = {"phase": float(row[5]), "k": float(row[6]), "mult": int(row[7])}
        if term := top.find(beads):
            term.fourier.append(wave)
        else:
            top.add(Term("proper", beads, 9, fourier=[wave]))
    for row in itp.get("virtual_sitesn", []):
        frame, weights = row[2::2], row[3::2]
        top.add(
            Site(
                name[row[0]],
                "virtual_sitesn",
                int(row[1]),
                [name[i] for i in frame],
                [float(w) for w in weights],
            )
        )
    for first, *others in itp.get("exclusions", []):
        for other in others:
            top.add(Exclusion([name[first], name[other]]))
    return top


def comparable(itp):
    """Section → sorted lines with numbers as floats, one exclusion per pair."""
    out = {}
    for section, rows in itp.items():
        if section == "exclusions":
            rows = [sorted((row[0], j), key=int) for row in rows for j in row[1:]]
        out[section] = sorted(
            [float(v) if re.fullmatch(r"-?[\d.]+", v) else v for v in row]
            for row in rows
        )
    return out


def small():
    top = Topology.from_mapping(MAPPING, "MOL")
    top.add(Term("bond", ["A", "B"], 1, 0.3, k=9000.0, changes=[Change(1, "R07")]))
    top.add(Term("angle", "ABC", 1, 120.0, k=40.0, changes=[Change(2, "S07", "stiff")]))
    top.add(Site("D", "virtual_sitesn", 3, ["A", "B", "C"], [0.3, 0.3, 0.4]))
    top.add(Exclusion(["C", "A"], [Change(3, "R02", "angle and bond tried")]))
    top.units.append({"beads": ["A", "B", "C"], "frame": ["A", "B"], "sites": ["C"]})
    return top


class TestKnownTopologies:
    def test_every_kind_of_term_is_covered(self):
        kinds = {
            (t.kind, t.funct)
            for name in KNOWN_ITPS
            for t in topology_from(read_itp(KNOWN / f"{name}.itp")).terms
        }
        assert kinds == {
            ("bond", 1),
            ("constraint", 1),
            ("angle", 1),
            ("angle", 10),
            ("proper", 9),
            ("improper", 2),
        }

    @pytest.mark.parametrize("name", KNOWN_ITPS)
    def test_written_itp_is_equivalent(self, name, tmp_path):  # S01
        known = read_itp(KNOWN / f"{name}.itp")
        topology_from(known).write(tmp_path / "out.itp")
        written, known = comparable(read_itp(tmp_path / "out.itp")), comparable(known)
        assert written.keys() == known.keys()
        for section, rows in known.items():
            assert len(written[section]) == len(rows), section
            for got, expected in zip(written[section], rows):
                # lengths are written to 0.001 nm, the generators' to 0.00001
                assert got == pytest.approx(expected, abs=0.00051), section

    @pytest.mark.parametrize("name", KNOWN_ITPS)
    def test_save_and_load(self, name, tmp_path):
        top = topology_from(read_itp(KNOWN / f"{name}.itp"))
        top.save(tmp_path / "top.json")
        assert Topology.load(tmp_path / "top.json") == top


class TestWrite:
    def test_bead_numbers_follow_the_mapping(self, tmp_path):  # R04
        top = Topology.from_mapping(MAPPING, "MOL")
        assert top.index == {"A": 1, "B": 2, "C": 3, "D": 4}
        top.write(tmp_path / "out.itp")
        atoms = read_itp(tmp_path / "out.itp")["atoms"]
        assert [(a[0], a[4]) for a in atoms] == [
            ("1", "A"),
            ("2", "B"),
            ("3", "C"),
            ("4", "D"),
        ]

    def test_masses_only_where_set_and_zero_for_dummies(self, tmp_path):
        Topology.from_mapping(MAPPING, "MOL").write(tmp_path / "out.itp")
        atoms = read_itp(tmp_path / "out.itp")["atoms"]
        assert [a[7:] for a in atoms] == [[], [], ["45.0"], ["0.0"]]

    def test_nrexcl_is_one(self, tmp_path):  # R01
        small().write(tmp_path / "out.itp")
        assert read_itp(tmp_path / "out.itp")["moleculetype"] == [["MOL", "1"]]

    def test_no_empty_sections(self, tmp_path):
        Topology.from_mapping(MAPPING, "MOL").write(tmp_path / "out.itp")
        assert set(read_itp(tmp_path / "out.itp")) == {"moleculetype", "atoms"}

    @pytest.mark.parametrize(
        "funct, params, values",
        [(1, [0.5, 0.25], ["0.50000", "0.25000"]), (4, [0.5, 0.25, -1.5], None)],
    )
    def test_virtual_sites3(self, tmp_path, funct, params, values):
        top = Topology.from_mapping(MAPPING, "MOL")
        top.add(Site("D", "virtual_sites3", funct, ["A", "C", "B"], params))
        top.write(tmp_path / "out.itp")
        values = values or ["0.50000", "0.25000", "-1.50000"]
        assert read_itp(tmp_path / "out.itp")["virtual_sites3"] == [
            ["4", "1", "3", "2", str(funct), *values]
        ]

    def test_changes_are_on_the_line_of_their_term(self, tmp_path):
        top = small()
        wave = {"phase": 0.0, "k": 2.0, "mult": 1}
        for item in (
            Term("constraint", "BC", 1, 0.3, notes=["k=30000"]),
            Term("improper", "DABC", 2, 0.0, k=50.0),
            Term("proper", "ABCD", 9, fourier=[wave, wave | {"mult": 2}]),
        ):
            item.changes.append(Change(3, "R24", f"a {item.kind}"))
            top.add(item)
        top.find("AB").changes.append(Change(4, "R36", "too wide"))
        top.write(tmp_path / "out.itp")
        comments = [
            line.split(" ; ")[1]
            for line in (tmp_path / "out.itp").read_text().splitlines()
            if "[iteration" in line
        ]
        assert comments == [
            "A-B, [iteration 1, R07], [iteration 4, R36: too wide]",
            "B-C, k=30000, [iteration 3, R24: a constraint]",
            "[iteration 2, S07: stiff], A-B-C",
            "A-B-C-D, [iteration 3, R24: a proper]",  # only on its first line
            "[iteration 3, R24: a improper], D-A-B-C",
            "[iteration 3, R02: angle and bond tried]",
        ]

    def test_exclusions_with_another_reason_get_their_own_line(self, tmp_path):
        top = Topology.from_mapping(MAPPING, "MOL")
        top.add(Exclusion("AB", [Change(1, "R03")]))
        top.add(Exclusion("AD", [Change(1, "R03")]))
        top.add(Exclusion("AC", [Change(5, "R02", "last resort")]))
        top.write(tmp_path / "out.itp")
        text = (tmp_path / "out.itp").read_text()
        assert text.split("[ exclusions ]")[1].split("\n")[1:3] == [
            "   1   2  4 ; [iteration 1, R03]",
            "   1   3 ; [iteration 5, R02: last resort]",
        ]

    def test_a_reason_cannot_break_the_itp(self, tmp_path):
        top = small()
        top.write(tmp_path / "plain.itp")
        reason = "two\nlines\n[ bonds ]\n#include x\n" + "very long " * 600 + "end\\"
        for items in (top.terms, top.exclusions):
            items[0].changes += [Change(i, "S07", reason) for i in range(1, 11)]
        top.find("ABC").changes.append(Change(2, "S07", "ends in \\"))
        top.write(tmp_path / "out.itp")
        assert read_itp(tmp_path / "out.itp") == read_itp(tmp_path / "plain.itp")
        lines = (tmp_path / "out.itp").read_text().splitlines()
        assert max(map(len, lines)) < 4095  # GROMACS' limit
        assert not any(line.endswith("\\") for line in lines)


class TestEditing:
    def test_find_works_in_both_directions(self):
        top = small()
        assert top.find("CBA") is top.find("ABC")
        assert top.find("ACB") is None
        assert top.is_excluded("A", "C") and top.is_excluded("C", "A")
        assert not top.is_excluded("A", "B")

    def test_constraint_triangle(self):
        top = Topology.from_mapping(MAPPING, "MOL")
        top.add(Term("constraint", "AB", 1, 0.3))
        top.add(Term("constraint", "BC", 1, 0.3))
        assert not top.is_constraint_triangle("ABC")
        top.add(Term("bond", "AC", 1, 0.3, k=5000.0))
        assert not top.is_constraint_triangle("ABC")  # a bond doesn't count
        top.remove("AC")
        top.add(Term("constraint", "CA", 1, 0.3))
        assert top.is_constraint_triangle("ABC")

    def test_inside_unit(self):
        top = small()  # its unit is A, B, C
        assert top.is_inside_unit("AB") and top.is_inside_unit("CAB")
        assert not top.is_inside_unit("AD")

    def test_remove(self):
        top = small()
        assert top.remove("CBA").kind == "angle"
        assert top.find("ABC") is None
        with pytest.raises(ValueError, match="No term on A-B-C"):
            top.remove("ABC")

    @pytest.mark.parametrize(
        "item",
        [
            Term("constraint", "BA", 1, 0.3),  # A-B is already a bond
            Term("angle", "CBA", 10, 120.0, k=40.0),
            Site("D", "virtual_sitesn", 3, ["A", "B"], [0.5, 0.5]),
            Exclusion("AC"),
        ],
    )
    def test_nothing_is_added_twice(self, item):
        with pytest.raises(ValueError, match="already"):
            small().add(item)

    @pytest.mark.parametrize(
        "item",
        [
            Term("bond", "AX", 1, 0.3, k=1.0),
            Site("D", "virtual_sitesn", 3, ["A", "X"], [0.5, 0.5]),
            Exclusion("AX"),
        ],
    )
    def test_unknown_beads(self, item):
        with pytest.raises(ValueError, match="not in the mapping: X"):
            Topology.from_mapping(MAPPING, "MOL").add(item)

    def test_a_copy_of_the_mapping_is_kept(self):  # S01
        top = Topology.from_mapping(MAPPING, "MOL")
        top.beads["A"]["mass"] = 1.0
        assert "mass" not in MAPPING["MOL"]["A"]

    def test_unknown_resname(self):
        with pytest.raises(ValueError, match="No mapping found"):
            Topology.from_mapping(MAPPING, "LIG")


class TestInvalidItems:
    @pytest.mark.parametrize(
        "args, message",
        [
            (("pair", "AB", 1, 0.3), "Unknown term kind"),
            (("angle", "AB", 1, 120.0), "needs 3 different beads"),
            (("proper", "ABCA", 9), "needs 4 different beads"),
            (("bond", "AB", 8, 0.3), "function type 8"),  # tabulated
            (("angle", "ABC", 1, 120.0), "missing or non-finite"),  # no k
            (("constraint", "AB", 1, float("nan")), "missing or non-finite"),
            (("proper", "ABCD", 9), "missing or non-finite"),  # no fourier terms
        ],
    )
    def test_terms(self, args, message):
        with pytest.raises(ValueError, match=message):
            Term(*args)

    @pytest.mark.parametrize(
        "args, message",
        [
            (("virtual_sites2", 1, ["A", "B"], [0.5]), "isn't supported"),
            (("virtual_sitesn", 3, ["A", "D"], [0.5, 0.5]), "invalid frame"),
            (("virtual_sitesn", 3, ["A", "B"], [1.0]), "needs 2 finite"),
            (("virtual_sites3", 1, ["A", "B"], [0.5, 0.5]), "needs 3 frame"),
            (("virtual_sites3", 4, ["A", "B", "C"], [0.5, 0.5]), "needs 3 finite"),
        ],
    )
    def test_sites(self, args, message):
        with pytest.raises(ValueError, match=message):
            Site("D", *args)


def test_estimator_records_are_terms():
    """`bonded_estimator(..., as_terms=True)` records fit `Term` as they are."""
    import numpy as np

    from shaker.estimator import _estimate_bonded_from_dict

    bins = np.arange(0.5, 180, 1.0)
    measured = {
        "angles": {
            "targets": [["A", "B", "C"]],
            "bins": bins,
            "hist": [np.exp(-((bins - 110) ** 2) / 200)],
        }
    }
    records = _estimate_bonded_from_dict(
        measured, ang_tgts=[["A", "B", "C"]], as_terms=True
    )
    top = Topology.from_mapping(MAPPING, "MOL")
    for record in records:
        top.add(Term(**record, changes=[Change(2, "S07")]))
    assert top.find("ABC").ref == pytest.approx(110, abs=0.5)
