"""
Tests for shaker/mapper.py — AA→CG trajectory mapping.

Uses minimal GRO + XTC files written to a tmp_path fixture (see conftest.py).
Positions are in nm in the GRO file; MDAnalysis exposes them in Å internally.
"""

import warnings
from pathlib import Path
from typing import ClassVar

import MDAnalysis as mda
import pytest

pytestmark = [
    pytest.mark.filterwarnings(
        r"ignore:Reader has no dt information, set to 1\.0 ps:UserWarning:MDAnalysis\.coordinates\.XTC"
    ),
    pytest.mark.filterwarnings(
        r"ignore:Empty box \[0\., 0\., 0\.\] found - treating as missing unit cell.*:UserWarning:MDAnalysis\.coordinates\.GRO"
    ),
]

from shaker.mapper import bead_neighbours, map_aa2cg

# ---------------------------------------------------------------------------
# Mapping definitions reused across tests
# ---------------------------------------------------------------------------

SINGLE_BEAD = {"MOL": {"B1": {"type": "SC3", "charge": 0, "atoms": ["C1", "C2"]}}}

TWO_BEADS = {
    "MOL": {
        "B1": {"type": "SC3", "charge": 0, "atoms": ["C1"]},
        "B2": {"type": "SC3", "charge": 0, "atoms": ["C2"]},
    }
}


# ---------------------------------------------------------------------------
# Output files
# ---------------------------------------------------------------------------


class TestOutputFiles:
    def test_gro_created(self, two_atom_gro_xtc, tmp_path):
        gro, xtc = two_atom_gro_xtc
        map_aa2cg(
            gro, xtc, SINGLE_BEAD, outname="out", outdir=str(tmp_path), report=False
        )
        assert (tmp_path / "out.gro").exists()

    def test_xtc_created(self, two_atom_gro_xtc, tmp_path):
        gro, xtc = two_atom_gro_xtc
        map_aa2cg(
            gro, xtc, SINGLE_BEAD, outname="out", outdir=str(tmp_path), report=False
        )
        assert (tmp_path / "out.xtc").exists()

    def test_log_file_created_when_report_true(self, two_atom_gro_xtc, tmp_path):
        gro, xtc = two_atom_gro_xtc
        map_aa2cg(
            gro,
            xtc,
            SINGLE_BEAD,
            outname="out",
            outdir=str(tmp_path),
            report=True,
            verbose=False,
        )
        assert (tmp_path / "out_mapping.log").exists()

    def test_no_log_when_report_false(self, two_atom_gro_xtc, tmp_path):
        gro, xtc = two_atom_gro_xtc
        map_aa2cg(
            gro, xtc, SINGLE_BEAD, outname="out", outdir=str(tmp_path), report=False
        )
        assert not (tmp_path / "out_mapping.log").exists()

    def test_outdir_created_if_missing(self, two_atom_gro_xtc, tmp_path):
        gro, xtc = two_atom_gro_xtc
        new_dir = tmp_path / "subdir" / "nested"
        map_aa2cg(
            gro, xtc, SINGLE_BEAD, outname="out", outdir=str(new_dir), report=False
        )
        assert new_dir.exists()


# ---------------------------------------------------------------------------
# Bead positions
# ---------------------------------------------------------------------------


class TestBeadPositions:
    def test_single_bead_is_cog(self, two_atom_gro_xtc, tmp_path):
        """
        Both atoms in one bead: COG should be the midpoint.
        C1=[0,0,0] nm, C2=[0.3,0,0] nm  →  midpoint = [1.5, 0, 0] Å.
        """
        gro, xtc = two_atom_gro_xtc
        map_aa2cg(
            gro, xtc, SINGLE_BEAD, outname="out", outdir=str(tmp_path), report=False
        )
        cg = mda.Universe(str(tmp_path / "out.gro"))
        assert cg.atoms.positions[0] == pytest.approx([1.5, 0.0, 0.0], abs=0.1)

    def test_two_beads_each_on_own_atom(self, two_atom_gro_xtc, tmp_path):
        """One atom per bead: each bead should sit exactly on its atom."""
        gro, xtc = two_atom_gro_xtc
        map_aa2cg(
            gro, xtc, TWO_BEADS, outname="out", outdir=str(tmp_path), report=False
        )
        cg = mda.Universe(str(tmp_path / "out.gro"))
        assert cg.atoms.positions[0] == pytest.approx([0.0, 0.0, 0.0], abs=0.1)
        assert cg.atoms.positions[1] == pytest.approx([3.0, 0.0, 0.0], abs=0.1)


# ---------------------------------------------------------------------------
# Topology / naming
# ---------------------------------------------------------------------------


class TestTopology:
    def test_bead_names_preserved(self, two_atom_gro_xtc, tmp_path):
        gro, xtc = two_atom_gro_xtc
        map_aa2cg(
            gro, xtc, TWO_BEADS, outname="out", outdir=str(tmp_path), report=False
        )
        cg = mda.Universe(str(tmp_path / "out.gro"))
        assert list(cg.atoms.names) == ["B1", "B2"]

    def test_resname_preserved(self, two_atom_gro_xtc, tmp_path):
        gro, xtc = two_atom_gro_xtc
        map_aa2cg(
            gro, xtc, TWO_BEADS, outname="out", outdir=str(tmp_path), report=False
        )
        cg = mda.Universe(str(tmp_path / "out.gro"))
        assert set(cg.atoms.resnames) == {"MOL"}

    def test_correct_bead_count(self, two_atom_gro_xtc, tmp_path):
        gro, xtc = two_atom_gro_xtc
        map_aa2cg(
            gro, xtc, TWO_BEADS, outname="out", outdir=str(tmp_path), report=False
        )
        cg = mda.Universe(str(tmp_path / "out.gro"))
        assert len(cg.atoms) == 2


# ---------------------------------------------------------------------------
# Bead neighbour detection
# ---------------------------------------------------------------------------


class TestBeadNeighbours:
    def test_warns_for_atom_names_absent_from_structure(self, two_atom_gro_xtc):
        gro, _ = two_atom_gro_xtc
        gro_path = Path(gro)
        gro_path.write_text(gro_path.read_text().replace("0.300", "0.150"))
        mapping = {
            "MOL": {
                "B1": {"type": "SC3", "atoms": ["C1", "C99"]},
                "B2": {"type": "SC3", "atoms": ["C2", "C98", "C99"]},
                "B3": {"type": "SC3", "atoms": ["C97"]},
            }
        }

        with pytest.warns(UserWarning, match="Atom names in the mapping") as recorded:
            result = bead_neighbours(gro, mapping, "MOL", verbose=False)

        assert len(recorded) == 1
        message = str(recorded[0].message)
        assert "residue 'MOL'" in message
        assert "bead 'B1': C99" in message
        assert "bead 'B2': C98, C99" in message
        assert "bead 'B3': C97" in message
        assert result["neighbours"] == {"B1": ["B2"], "B2": ["B1"], "B3": []}

    def test_no_missing_atom_warning_for_complete_mapping(self, two_atom_gro_xtc):
        gro, _ = two_atom_gro_xtc
        with warnings.catch_warnings(record=True) as recorded:
            warnings.simplefilter("always")
            bead_neighbours(gro, TWO_BEADS, "MOL", verbose=False)

        assert not any(
            "Atom names in the mapping are absent" in str(warning.message)
            for warning in recorded
        )


# ---------------------------------------------------------------------------
# Links, rings and candidate angles and dihedrals
# ---------------------------------------------------------------------------

# Three arms of two carbons around C0, 1.5 Å bonds (nm in the file):
# C2-C1-C0-C3-C4 and C0-C5-C6.
_STAR_ATOMS = {
    "C0": (0.0, 0.0),
    "C1": (0.15, 0.0),
    "C2": (0.3, 0.0),
    "C3": (-0.075, 0.13),
    "C4": (-0.15, 0.26),
    "C5": (-0.075, -0.13),
    "C6": (-0.15, -0.26),
}


@pytest.fixture
def star_gro(tmp_path):
    lines = [
        f"{1:>5}{'MOL':<5}{name:>5}{i:>5}{x:8.3f}{y:8.3f}{0.0:8.3f}"
        for i, (name, (x, y)) in enumerate(_STAR_ATOMS.items(), start=1)
    ]
    gro = tmp_path / "star.gro"
    gro.write_text(
        "Star\n"
        f"{len(lines):>5}\n" + "\n".join(lines) + "\n   5.00000   5.00000   5.00000\n"
    )
    return str(gro)


def _mol(**beads):
    return {"MOL": {b: {"type": "SC3", "atoms": atoms} for b, atoms in beads.items()}}


class TestBeadLinksAndPaths:
    def test_beads_around_unmapped_atom(self, star_gro):
        mapping = _mol(A=["C1", "C2"], B=["C3", "C4"], C=["C5", "C6"])
        survey = bead_neighbours(star_gro, mapping, "MOL", verbose=False)

        assert survey["neighbours"] == {
            "A": ["B", "C"],
            "B": ["A", "C"],
            "C": ["A", "B"],
        }
        assert survey["links"] == [
            {"beads": pair, "kinds": ["via_unmapped"], "linker_atoms": ["C0"]}
            for pair in [("A", "B"), ("A", "C"), ("B", "C")]
        ]
        assert survey["rings"] == [["A", "B", "C"]]
        assert survey["angles"] == [("A", "B", "C"), ("A", "C", "B"), ("B", "A", "C")]
        assert survey["dihedrals"] == []
        assert survey["skip_angles"] == []

    def test_direct_bonds_and_shared_atom(self, star_gro):
        mapping = _mol(A=["C0", "C1", "C2"], B=["C3", "C4"], C=["C5", "C6"])
        survey = bead_neighbours(star_gro, mapping, "MOL", verbose=False)
        assert survey["links"] == [
            {"beads": ("A", "B"), "kinds": ["direct"], "linker_atoms": []},
            {"beads": ("A", "C"), "kinds": ["direct"], "linker_atoms": []},
        ]
        assert survey["rings"] == []
        assert survey["angles"] == [("B", "A", "C")]
        assert survey["skip_angles"] == []

        # C0 in both beads. C5-C6 go in A: left unmapped, they would also
        # link A and B through C0's bond to C5 ("via_unmapped").
        shared = _mol(A=["C0", "C1", "C5", "C6"], B=["C0", "C3"])
        (link,) = bead_neighbours(star_gro, shared, "MOL", verbose=False)["links"]
        assert link == {
            "beads": ("A", "B"),
            "kinds": ["direct", "shared_atom"],
            "linker_atoms": ["C0"],
        }

    def test_chain_paths_and_skip_angles(self, star_gro):
        # P-Q-R-S along C2-C1-C0-C3; C4 and C5-C6 are unmapped but each
        # touches a single bead, so they link nothing.
        mapping = _mol(P=["C2"], Q=["C1"], R=["C0"], S=["C3"])
        survey = bead_neighbours(star_gro, mapping, "MOL", verbose=False)

        assert [l["beads"] for l in survey["links"]] == [
            ("P", "Q"),
            ("Q", "R"),
            ("R", "S"),
        ]
        assert survey["angles"] == [("P", "Q", "R"), ("Q", "R", "S")]
        assert survey["dihedrals"] == [("P", "Q", "R", "S")]
        # (Q, P, R) would fold back: R is two steps from P through Q.
        assert survey["skip_angles"] == [("P", "Q", "S"), ("P", "R", "S")]

    def test_report_names_unmapped_linkers(self, star_gro, capsys):
        mapping = _mol(A=["C1", "C2"], B=["C3", "C4"], C=["C5", "C6"])
        bead_neighbours(star_gro, mapping, "MOL", verbose=True)
        out = capsys.readouterr().out
        assert "bead rings: A-B-C" in out
        assert (
            "links: 0 direct or through a shared atom, 3 only through unmapped" in out
        )
        assert "  through C0: A B C" in out
        assert (
            "candidates: 3 chain angles, 0 chain dihedrals, 0 skip-bead angles" in out
        )


def _with_dummies(**beads):
    """Like `_mol`, with a bead named D… typed as the dummy U."""
    return {
        "MOL": {
            b: {"type": "U" if b.startswith("D") else "TC5", "atoms": atoms}
            for b, atoms in beads.items()
        }
    }


class TestDummies:
    # Two fragments, P-Q along C0-C1-C2 and R-S along C3-C4, bonded through
    # C0-C3; each has a dummy over its atoms (C5-C6 touch only P).
    BEADS: ClassVar = {
        "P": ["C0", "C1"],
        "Q": ["C2"],
        "D1": ["C0", "C1", "C2"],
        "R": ["C3"],
        "S": ["C4"],
        "D2": ["C3", "C4"],
    }

    def test_dummies_left_out_and_their_link_recorded(self, star_gro):
        survey = bead_neighbours(
            star_gro, _with_dummies(**self.BEADS), "MOL", verbose=False
        )
        assert survey["dummies"] == {"D1": ["P", "Q"], "D2": ["R", "S"]}
        assert survey["dummy_links"] == [
            {"dummies": ("D1", "D2"), "beads": ("P", "R"), "kinds": ["direct"]}
        ]
        # P-R is left to the dummies; the dummies themselves have no links
        assert survey["neighbours"] == {
            "P": ["Q"],
            "Q": ["P"],
            "D1": [],
            "R": ["S"],
            "S": ["R"],
            "D2": [],
        }
        assert [l["beads"] for l in survey["links"]] == [("P", "Q"), ("R", "S")]
        assert survey["rings"] == [] and survey["angles"] == []

    def test_link_kept_when_only_one_side_has_a_dummy(self, star_gro):
        beads = {k: v for k, v in self.BEADS.items() if k != "D2"}
        survey = bead_neighbours(star_gro, _with_dummies(**beads), "MOL", verbose=False)
        assert survey["dummies"] == {"D1": ["P", "Q"]}
        assert survey["dummy_links"] == []
        assert ("P", "R") in [l["beads"] for l in survey["links"]]

    def test_without_dummies_nothing_changes(self, star_gro):
        mapping = _mol(A=["C0", "C1", "C2"], B=["C3", "C4"], C=["C5", "C6"])
        survey = bead_neighbours(star_gro, mapping, "MOL", verbose=False)
        assert survey["dummies"] == {} and survey["dummy_links"] == []

    def test_report(self, star_gro, capsys):
        bead_neighbours(star_gro, _with_dummies(**self.BEADS), "MOL", verbose=True)
        out = capsys.readouterr().out
        line = next(l for l in out.splitlines() if "D1 (U)" in l)
        assert line.endswith(": dummy, built from P Q")
        assert "dummy link: D1-D2 (their frames are joined by P-R" in out


# ---------------------------------------------------------------------------
# Error handling
# ---------------------------------------------------------------------------


class TestErrors:
    def test_missing_atom_raises_value_error(self, two_atom_gro_xtc, tmp_path):
        gro, xtc = two_atom_gro_xtc
        bad_mapping = {"MOL": {"B1": {"type": "SC3", "charge": 0, "atoms": ["C99"]}}}
        with pytest.raises(ValueError, match="not found"):
            map_aa2cg(
                gro, xtc, bad_mapping, outname="out", outdir=str(tmp_path), report=False
            )

    def test_no_matching_residues_raises(self, two_atom_gro_xtc, tmp_path):
        gro, xtc = two_atom_gro_xtc
        bad_mapping = {"XXX": {"B1": {"type": "SC3", "charge": 0, "atoms": ["C1"]}}}
        with pytest.raises(ValueError):
            map_aa2cg(
                gro, xtc, bad_mapping, outname="out", outdir=str(tmp_path), report=False
            )
