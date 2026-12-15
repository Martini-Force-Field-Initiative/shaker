"""
Tests for shaker/vsites.py — virtual site generation and molecule alignment.

Geometric tests use in-memory MDAnalysis universes built directly from known
atom positions (Å), chosen so that the resulting nm-space frame basis and/or
virtual-site weights are exact and easy to predict by hand. Alignment tests
use small multi-residue GRO/XTC fixtures written to tmp_path.
"""

import copy
from typing import ClassVar

import MDAnalysis as mda
import numpy as np
import pytest
from conftest import make_universe
from MDAnalysis.coordinates.memory import MemoryReader
from MDAnalysis.lib.distances import calc_dihedrals
from scipy.spatial.transform import Rotation

from shaker.mapper import _bead_paths, _bead_rings
from shaker.vsites import (
    _add_masses_to_mapping,
    _atom_label,
    _bead_coordinates,
    _dihedrals_deg,
    _resolve_frame_atoms,
    _solve_vsiten_weights,
    align_mol_to_single_traj,
    generate_virtual_sites3,
    generate_virtual_sitesN,
    rigid_units,
    vsite_frames,
)

pytestmark = [
    pytest.mark.filterwarnings(
        r"ignore:Reader has no dt information, set to 1\.0 ps:UserWarning:MDAnalysis\.coordinates\.XTC"
    ),
    pytest.mark.filterwarnings(
        r"ignore:Empty box \[0\., 0\., 0\.\] found - treating as missing unit cell.*:UserWarning:MDAnalysis\.coordinates\.GRO"
    ),
    pytest.mark.filterwarnings(
        r"ignore:missing dimension - setting unit cell to zeroed box.*:UserWarning:MDAnalysis\.coordinates\.GRO"
    ),
    pytest.mark.filterwarnings(
        r"ignore:Unknown masses are set to 0\.0.*:PendingDeprecationWarning:MDAnalysis\.guesser\.default_guesser"
    ),
]


# ---------------------------------------------------------------------------
# Helpers for multi-residue GRO/XTC fixtures (align_mol_to_single_traj tests)
# ---------------------------------------------------------------------------


def _gro_line(resid, resname, name, index, pos):
    return (
        f"{resid:>5}{resname:<5}{name:>5}{index:>5}"
        f"{pos[0]:>8.3f}{pos[1]:>8.3f}{pos[2]:>8.3f}\n"
    )


def _write_gro(path, atoms):
    """atoms: sequence of (resid, resname, name, pos_nm)."""
    lines = ["Test system\n", f"{len(atoms):>5}\n"]
    for i, (resid, resname, name, pos) in enumerate(atoms, start=1):
        lines.append(_gro_line(resid, resname, name, i, pos))
    lines.append("   5.00000   5.00000   5.00000\n")
    path.write_text("".join(lines))


def _write_xtc_from_universe(path, universe, frames):
    """Write one XTC frame per position array in ``frames`` (Å)."""
    with mda.Writer(str(path), n_atoms=len(universe.atoms)) as w:
        for positions in frames:
            universe.atoms.positions = np.asarray(positions, dtype=np.float32)
            w.write(universe.atoms)


@pytest.fixture
def two_residue_gro_xtc(tmp_path):
    """
    Two MOL residues, each a right triangle A-B-C.
    Residue 2 is residue 1 translated by [50, 0, 0] Å.
    Two trajectory frames: in frame 2, residue 2 is additionally rotated
    90 deg about z, to exercise the per-residue alignment.
    """
    names = ["A", "B", "C"]
    ref_tri = np.array(
        [[0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [0.0, 10.0, 0.0]], dtype=np.float32
    )
    translate = np.array([50.0, 0.0, 0.0], dtype=np.float32)

    frame1 = np.vstack([ref_tri, ref_tri + translate])

    theta = np.pi / 2
    rot = np.array(
        [
            [np.cos(theta), -np.sin(theta), 0],
            [np.sin(theta), np.cos(theta), 0],
            [0, 0, 1],
        ],
        dtype=np.float32,
    )
    res2_rotated = ref_tri @ rot.T + translate
    frame2 = np.vstack([ref_tri, res2_rotated])

    u = mda.Universe.empty(
        n_atoms=6,
        n_residues=2,
        atom_resindex=np.repeat([0, 1], 3),
        trajectory=True,
    )
    u.add_TopologyAttr("name", names * 2)
    u.add_TopologyAttr("resname", ["MOL", "MOL"])
    u.add_TopologyAttr("resid", [1, 2])

    gro = tmp_path / "two_res.gro"
    xtc = tmp_path / "two_res.xtc"

    u.atoms.positions = frame1
    u.atoms.write(str(gro))
    _write_xtc_from_universe(xtc, u, [frame1, frame2])

    return str(gro), str(xtc), ref_tri


@pytest.fixture
def mismatched_atom_count_gro_xtc(tmp_path):
    """Residue 1 has 3 atoms (A,B,C), residue 2 has only 2 (A,B)."""
    atoms = [
        (1, "MOL", "A", (0.0, 0.0, 0.0)),
        (1, "MOL", "B", (1.0, 0.0, 0.0)),
        (1, "MOL", "C", (0.0, 1.0, 0.0)),
        (2, "MOL", "A", (5.0, 0.0, 0.0)),
        (2, "MOL", "B", (6.0, 0.0, 0.0)),
    ]
    gro = tmp_path / "mismatch.gro"
    _write_gro(gro, atoms)
    u = mda.Universe(str(gro))
    xtc = tmp_path / "mismatch.xtc"
    with mda.Writer(str(xtc), n_atoms=len(u.atoms)) as w:
        w.write(u.atoms)
    return str(gro), str(xtc)


@pytest.fixture
def mismatched_align_selection_gro_xtc(tmp_path):
    """Same atom count (3) per residue, but residue 2 has D instead of C."""
    atoms = [
        (1, "MOL", "A", (0.0, 0.0, 0.0)),
        (1, "MOL", "B", (1.0, 0.0, 0.0)),
        (1, "MOL", "C", (0.0, 1.0, 0.0)),
        (2, "MOL", "A", (5.0, 0.0, 0.0)),
        (2, "MOL", "B", (6.0, 0.0, 0.0)),
        (2, "MOL", "D", (5.0, 1.0, 0.0)),
    ]
    gro = tmp_path / "selmismatch.gro"
    _write_gro(gro, atoms)
    u = mda.Universe(str(gro))
    xtc = tmp_path / "selmismatch.xtc"
    with mda.Writer(str(xtc), n_atoms=len(u.atoms)) as w:
        w.write(u.atoms)
    return str(gro), str(xtc)


# ---------------------------------------------------------------------------
# _atom_label
# ---------------------------------------------------------------------------


class TestAtomLabel:
    def test_index_output(self):
        u = make_universe([[0, 0, 0], [1, 0, 0]], ["A", "B"])
        assert _atom_label(u.atoms, 0, "index") == str(u.atoms.indices[0] + 1)
        assert _atom_label(u.atoms, 1, "index") == str(u.atoms.indices[1] + 1)

    def test_name_output(self):
        u = make_universe([[0, 0, 0], [1, 0, 0]], ["A", "B"])
        assert _atom_label(u.atoms, 0, "name") == "A"
        assert _atom_label(u.atoms, 1, "name") == "B"

    def test_invalid_output_raises(self):
        u = make_universe([[0, 0, 0]], ["A"])
        with pytest.raises(ValueError, match="output must be"):
            _atom_label(u.atoms, 0, "bogus")


# ---------------------------------------------------------------------------
# _resolve_frame_atoms
# ---------------------------------------------------------------------------


class TestResolveFrameAtoms:
    def test_resolves_in_requested_order(self):
        u = make_universe([[0, 0, 0], [1, 0, 0], [2, 0, 0]], ["A", "B", "C"])
        frame, frame_set, frame_pos, frame_labels = _resolve_frame_atoms(
            u.atoms, ["B", "A"], "index"
        )
        assert list(frame) == [1, 0]
        assert frame_set == {0, 1}
        assert frame_labels == [
            str(u.atoms.indices[1] + 1),
            str(u.atoms.indices[0] + 1),
        ]
        assert frame_pos == pytest.approx(np.array([[1, 0, 0], [0, 0, 0]]))

    def test_missing_atom_raises(self):
        u = make_universe([[0, 0, 0], [1, 0, 0]], ["A", "B"])
        with pytest.raises(ValueError, match="No atom named 'Z'"):
            _resolve_frame_atoms(u.atoms, ["Z"], "name")

    def test_duplicate_name_raises(self):
        u = make_universe([[0, 0, 0], [1, 0, 0], [2, 0, 0]], ["A", "A", "B"])
        with pytest.raises(ValueError, match="not unique"):
            _resolve_frame_atoms(u.atoms, ["A"], "name")


# ---------------------------------------------------------------------------
# _solve_vsiten_weights
# ---------------------------------------------------------------------------


class TestSolveVsitenWeights:
    def test_exact_line_solution(self):
        """Two frame atoms on a line; target at 30% along → weights [0.7, 0.3]."""
        frame_pos = np.array([[0.0, 0, 0], [1.0, 0, 0]])
        A = np.vstack([frame_pos.T, np.ones(2)])
        target = np.array([0.3, 0.0, 0.0])
        w = _solve_vsiten_weights(
            A,
            frame_pos,
            target=target,
            original=target,
            weight_cutoff=1e-6,
            reconstruction_cutoff=1e-3,
            atom_name_for_error="V",
        )
        assert w == pytest.approx([0.7, 0.3], abs=1e-4)

    def test_weights_below_cutoff_are_zeroed_and_renormalized(self):
        frame_pos = np.array([[0.0, 0, 0], [1.0, 0, 0], [0.0, 1, 0]])
        A = np.vstack([frame_pos.T, np.ones(3)])
        # Barycentric target: w0=0.3999996, w1=0.6, w2=4e-7 (below default cutoff)
        target = 0.6 * frame_pos[1] + 4e-7 * frame_pos[2]
        w = _solve_vsiten_weights(
            A,
            frame_pos,
            target=target,
            original=target,
            weight_cutoff=1e-6,
            reconstruction_cutoff=1e-3,
            atom_name_for_error="V",
        )
        assert w[2] == 0.0
        assert w.sum() == pytest.approx(1.0)
        assert w[1] == pytest.approx(0.6 / (0.6 + 0.3999996), abs=1e-4)

    def test_reconstruction_error_raises(self):
        """Frame atoms collinear along x; target has a y-component that can't be reproduced."""
        frame_pos = np.array([[0.0, 0, 0], [1.0, 0, 0]])
        A = np.vstack([frame_pos.T, np.ones(2)])
        original = np.array([0.5, 1.0, 0.0])
        with pytest.raises(ValueError, match="'V1'"):
            _solve_vsiten_weights(
                A,
                frame_pos,
                target=original,
                original=original,
                weight_cutoff=1e-6,
                reconstruction_cutoff=1e-3,
                atom_name_for_error="V1",
            )


# ---------------------------------------------------------------------------
# generate_virtual_sites3
# ---------------------------------------------------------------------------


class TestGenerateVirtualSites3:
    """
    Frame A=(0,0,0), B=(10,0,0), C=(0,10,0) Å  →  nm basis is the identity,
    so factors (a,b,c) read off directly as the virtual site's nm position.
    D=(3,4,0) Å  → (a,b,c)=(0.3,0.4,0)   → |c| below default cutoff → funct 1.
    E=(2,3,5) Å  → (a,b,c)=(0.2,0.3,0.5) → |c| above default cutoff → funct 4.
    """

    @pytest.fixture
    def universe(self):
        positions = [(0, 0, 0), (10, 0, 0), (0, 10, 0), (3, 4, 0), (2, 3, 5)]
        return make_universe(positions, ["A", "B", "C", "D", "E"])

    def test_funct1_used_below_cutoff(self, universe):
        lines, _ = generate_virtual_sites3(universe, ["A", "B", "C"], output="name")
        d_line = next(l for l in lines if l.strip().startswith("D"))
        assert "1  0.30000  0.40000" in d_line

    def test_funct4_used_above_cutoff(self, universe):
        lines, _ = generate_virtual_sites3(universe, ["A", "B", "C"], output="name")
        e_line = next(l for l in lines if l.strip().startswith("E"))
        assert "4  0.20000  0.30000  0.50000" in e_line

    def test_c_cutoff_can_force_funct1(self, universe):
        """Raising c_cutoff above |c|=0.5 should switch E to funct 1 as well."""
        lines, _ = generate_virtual_sites3(
            universe, ["A", "B", "C"], output="name", c_cutoff=0.6
        )
        e_line = next(l for l in lines if l.strip().startswith("E"))
        assert "1  0.20000  0.30000" in e_line

    def test_constraints_distances(self, universe):
        lines, _ = generate_virtual_sites3(universe, ["A", "B", "C"], output="name")
        assert "A      B   1  1.00000" in lines[1]
        assert "A      C   1  1.00000" in lines[2]
        assert "B      C   1  1.41421" in lines[3]

    def test_constraints_omitted_when_disabled(self, universe):
        lines, _ = generate_virtual_sites3(
            universe, ["A", "B", "C"], output="name", include_constraints=False
        )
        assert not any("constraints" in l for l in lines)

    def test_exclusions_present_by_default(self, universe):
        lines, _ = generate_virtual_sites3(universe, ["A", "B", "C"], output="name")
        assert "[ exclusions ]" in lines

    def test_exclusions_omitted_when_disabled(self, universe):
        lines, _ = generate_virtual_sites3(
            universe, ["A", "B", "C"], output="name", include_exclusions=False
        )
        assert not any("exclusions" in l for l in lines)

    def test_frame_atoms_excluded_from_virtual_sites_block(self, universe):
        lines, _ = generate_virtual_sites3(universe, ["A", "B", "C"], output="name")
        vsite_start = lines.index("[ virtual_sites3 ]")
        vsite_block = lines[vsite_start : vsite_start + 3]
        assert not any(l.strip().startswith(("A ", "B ", "C ")) for l in vsite_block)


class TestGenerateVirtualSites3Errors:
    def test_empty_selection_raises(self):
        u = make_universe([(0, 0, 0)], ["A"])
        with pytest.raises(ValueError, match="No atoms matched"):
            generate_virtual_sites3(u, ["A", "B", "C"], selection="resname XXX")

    def test_wrong_frame_count_raises(self):
        u = make_universe([(0, 0, 0), (1, 0, 0)], ["A", "B"])
        with pytest.raises(ValueError, match="exactly 3 atom names"):
            generate_virtual_sites3(u, ["A", "B"])

    def test_collinear_frame_raises(self):
        u = make_universe([(0, 0, 0), (1, 0, 0), (2, 0, 0)], ["A", "B", "C"])
        with pytest.raises(ValueError, match="collinear"):
            generate_virtual_sites3(u, ["A", "B", "C"])


class TestGenerateVirtualSites3MassSplit:
    MAPPING: ClassVar = {
        "MOL": {
            "A": {"type": "SC3", "atoms": ["x1"]},
            "B": {"type": "SC3", "atoms": ["x2"]},
            "C": {"type": "SC3", "atoms": ["x3"]},
            "D": {"type": "TC4", "atoms": ["x4"]},
            "E": {"type": "TC4", "atoms": ["x5"]},
        }
    }

    @pytest.fixture
    def universe(self):
        positions = [(0, 0, 0), (10, 0, 0), (0, 10, 0), (3, 4, 0), (2, 3, 5)]
        return make_universe(positions, ["A", "B", "C", "D", "E"])

    def test_frame_beads_get_equal_share(self, universe):
        import copy

        mapping = copy.deepcopy(self.MAPPING)
        _, updated = generate_virtual_sites3(
            universe,
            ["A", "B", "C"],
            output="name",
            mass_split="equal",
            mapping=mapping,
            resname="MOL",
        )
        total = 3 * 54.0 + 2 * 36.0  # 3 S beads + 2 T beads
        for bead in ("A", "B", "C"):
            assert updated["MOL"][bead]["mass"] == pytest.approx(total / 3)

    def test_non_frame_beads_get_zero_mass(self, universe):
        import copy

        mapping = copy.deepcopy(self.MAPPING)
        _, updated = generate_virtual_sites3(
            universe,
            ["A", "B", "C"],
            output="name",
            mass_split="equal",
            mapping=mapping,
            resname="MOL",
        )
        assert updated["MOL"]["D"]["mass"] == 0.0
        assert updated["MOL"]["E"]["mass"] == 0.0

    def test_no_mapping_returns_none(self, universe):
        _, updated = generate_virtual_sites3(universe, ["A", "B", "C"], output="name")
        assert updated is None

    def test_missing_mapping_raises(self, universe):
        with pytest.raises(ValueError, match="mapping must be provided"):
            generate_virtual_sites3(
                universe,
                ["A", "B", "C"],
                output="name",
                mass_split="equal",
                resname="MOL",
            )

    def test_missing_resname_raises(self, universe):
        import copy

        mapping = copy.deepcopy(self.MAPPING)
        with pytest.raises(ValueError, match="resname must be provided"):
            generate_virtual_sites3(
                universe,
                ["A", "B", "C"],
                output="name",
                mass_split="equal",
                mapping=mapping,
            )


# ---------------------------------------------------------------------------
# generate_virtual_sitesN
# ---------------------------------------------------------------------------


class TestGenerateVirtualSitesNErrors:
    def test_too_few_frame_atoms_raises(self):
        u = make_universe([(0, 0, 0), (1, 0, 0)], ["A", "B"])
        with pytest.raises(ValueError, match="at least 2"):
            generate_virtual_sitesN(u, ["A"])

    def test_too_many_frame_atoms_raises(self):
        u = make_universe([(0, 0, 0)] * 5, ["A", "B", "C", "D", "E"])
        with pytest.raises(ValueError, match="underdetermined"):
            generate_virtual_sitesN(u, ["A", "B", "C", "D", "E"])

    def test_empty_selection_raises(self):
        u = make_universe([(0, 0, 0), (1, 0, 0)], ["A", "B"])
        with pytest.raises(ValueError, match="No atoms matched"):
            generate_virtual_sitesN(u, ["A", "B"], selection="resname XXX")


class TestGenerateVirtualSitesNTwoFrame:
    """F0=(0,0,0) A, F1=(10,0,0) Å B. V=(3,0,0) Å → nm (0.3,0,0) → weights [0.7, 0.3]."""

    @pytest.fixture
    def universe(self):
        return make_universe([(0, 0, 0), (10, 0, 0), (3, 0, 0)], ["A", "B", "V"])

    def test_weights_in_output(self, universe):
        lines, _ = generate_virtual_sitesN(universe, ["A", "B"], output="name")
        v_line = next(l for l in lines if l.strip().startswith("V"))
        assert "A  0.70000" in v_line
        assert "B  0.30000" in v_line

    def test_frame_atoms_excluded_from_vsite_block(self, universe):
        lines, _ = generate_virtual_sitesN(universe, ["A", "B"], output="name")
        start = lines.index("[ virtual_sitesn ]") + 2  # skip header + comment
        end = lines.index("")
        block = lines[start:end]
        assert len(block) == 1
        assert block[0].strip().startswith("V")


class TestGenerateVirtualSitesNThreeFrame:
    """Triangle A=(0,0,0) B=(10,0,0) C=(0,10,0) Å; V at the centroid → equal weights."""

    @pytest.fixture
    def universe(self):
        return make_universe(
            [(0, 0, 0), (10, 0, 0), (0, 10, 0), (10 / 3, 10 / 3, 0)],
            ["A", "B", "C", "V"],
        )

    def test_centroid_gets_equal_weights(self, universe):
        lines, _ = generate_virtual_sitesN(universe, ["A", "B", "C"], output="name")
        v_line = next(l for l in lines if l.strip().startswith("V"))
        for label in ("A", "B", "C"):
            assert f"{label}  0.33333" in v_line


class TestGenerateVirtualSitesNFourFrame:
    """Four coplanar frame atoms forming a square in the z=0 plane."""

    SQUARE: ClassVar = [(0, 0, 0), (10, 0, 0), (10, 10, 0), (0, 10, 0)]

    def test_tetrahedral_centroid_gets_equal_weights(self):
        """Non-coplanar (tetrahedral) frame: exact square system, no projection."""
        tetra = [(0, 0, 0), (10, 0, 0), (0, 10, 0), (0, 0, 10)]
        centroid_A = np.mean(tetra, axis=0)
        u = make_universe(tetra + [tuple(centroid_A)], ["A", "B", "C", "D", "V"])
        lines, _ = generate_virtual_sitesN(u, ["A", "B", "C", "D"], output="name")
        v_line = next(l for l in lines if l.strip().startswith("V"))
        for label in ("A", "B", "C", "D"):
            assert f"{label}  0.25000" in v_line

    def test_coplanar_frame_projects_small_out_of_plane_noise(self):
        """
        V is 0.005 Å (0.0005 nm) out of the frame's plane — below the default
        1e-3 nm reconstruction_cutoff, so projection should let this succeed
        with sane in-plane weights, instead of the unprojected system
        amplifying the noise into a spurious error.
        """
        u = make_universe(self.SQUARE + [(5, 5, 0.005)], ["A", "B", "C", "D", "V"])
        lines, _ = generate_virtual_sitesN(u, ["A", "B", "C", "D"], output="name")
        v_line = next(l for l in lines if l.strip().startswith("V"))
        for label in ("A", "B", "C", "D"):
            assert f"{label}  0.25000" in v_line

    def test_coplanar_frame_still_rejects_large_out_of_plane_error(self):
        """V genuinely 0.2 nm off the frame's plane must still raise."""
        u = make_universe(self.SQUARE + [(5, 5, 2.0)], ["A", "B", "C", "D", "V"])
        with pytest.raises(ValueError, match="'V'"):
            generate_virtual_sitesN(u, ["A", "B", "C", "D"], output="name")


class TestGenerateVirtualSitesNMassSplit:
    MAPPING: ClassVar = {
        "MOL": {
            "A": {"type": "SC3", "atoms": ["x1"]},
            "B": {"type": "SC3", "atoms": ["x2"]},
            "V": {"type": "TC4", "atoms": ["x3"]},
        }
    }

    @pytest.fixture
    def universe(self):
        return make_universe([(0, 0, 0), (10, 0, 0), (3, 0, 0)], ["A", "B", "V"])

    def test_frame_beads_get_equal_share(self, universe):
        import copy

        mapping = copy.deepcopy(self.MAPPING)
        _, updated = generate_virtual_sitesN(
            universe,
            ["A", "B"],
            output="name",
            mass_split="equal",
            mapping=mapping,
            resname="MOL",
        )
        total = 2 * 54.0 + 36.0
        assert updated["MOL"]["A"]["mass"] == pytest.approx(total / 2)
        assert updated["MOL"]["B"]["mass"] == pytest.approx(total / 2)
        assert updated["MOL"]["V"]["mass"] == 0.0

    def test_no_mapping_returns_none(self, universe):
        _, updated = generate_virtual_sitesN(universe, ["A", "B"], output="name")
        assert updated is None


# ---------------------------------------------------------------------------
# _add_masses_to_mapping
# ---------------------------------------------------------------------------


class TestAddMassesToMapping:
    def test_equal_split_among_frame_beads(self):
        mapping = {
            "MOL": {
                "A": {"type": "SC3"},
                "B": {"type": "SC3"},
                "V": {"type": "TC4"},
            }
        }
        updated = _add_masses_to_mapping(
            mapping, "MOL", ["A", "B", "V"], ["A", "B"], "equal"
        )
        total = 54.0 + 54.0 + 36.0
        assert updated["MOL"]["A"]["mass"] == pytest.approx(total / 2)
        assert updated["MOL"]["B"]["mass"] == pytest.approx(total / 2)
        assert updated["MOL"]["V"]["mass"] == 0.0

    def test_sites_mass_added_in_equal_shares(self):
        # Mixed sizes: each frame bead keeps its own mass plus an equal share
        # of the sites' (Alessandri et al. 2022, naphthalene)
        types = {"A": "TC5", "B": "SC1", "C": "C1", "V": "TC4", "W": "SC3"}
        mapping = {"MOL": {b: {"type": t} for b, t in types.items()}}
        updated = _add_masses_to_mapping(
            mapping, "MOL", list(types), ["A", "B", "C"], "equal"
        )["MOL"]
        share = (36.0 + 54.0) / 3
        assert updated["A"]["mass"] == pytest.approx(36.0 + share)
        assert updated["B"]["mass"] == pytest.approx(54.0 + share)
        assert updated["C"]["mass"] == pytest.approx(72.0 + share)
        assert updated["V"]["mass"] == updated["W"]["mass"] == 0.0
        assert sum(b["mass"] for b in updated.values()) == pytest.approx(252.0)

    def test_dummy_site_adds_no_mass(self):
        types = {"A": "TC5", "B": "TC5", "C": "TC5", "U1": "U"}
        mapping = {"MOL": {b: {"type": t} for b, t in types.items()}}
        updated = _add_masses_to_mapping(
            mapping, "MOL", list(types), ["A", "B", "C"], "equal"
        )["MOL"]
        assert [updated[b]["mass"] for b in types] == [36.0, 36.0, 36.0, 0.0]

    def test_returns_a_copy(self):
        mapping = {"MOL": {"A": {"type": "SC3"}, "B": {"type": "SC3"}}}
        original = copy.deepcopy(mapping)
        updated = _add_masses_to_mapping(mapping, "MOL", ["A", "B"], ["A"], "equal")
        assert mapping == original
        assert updated["MOL"]["A"]["mass"] == pytest.approx(108.0)
        assert updated["MOL"]["B"]["mass"] == 0.0

    def test_beads_outside_selection_unchanged(self):
        mapping = {
            "MOL": {
                "A": {"type": "SC3"},
                "B": {"type": "SC3"},
                "X": {"type": "TC4", "mass": 40.0},
                "Y": {"type": "TC4"},
            }
        }
        updated = _add_masses_to_mapping(mapping, "MOL", ["A", "B"], ["A"], "equal")
        assert updated["MOL"]["X"] == {"type": "TC4", "mass": 40.0}
        assert updated["MOL"]["Y"] == {"type": "TC4"}

    def test_generators_leave_the_mapping_alone(self):
        mapping = {
            "MOL": {n: {"type": "SC3", "atoms": []} for n in ("A", "B", "C", "D", "E")}
        }
        original = copy.deepcopy(mapping)
        u = make_universe(
            [(0, 0, 0), (10, 0, 0), (0, 10, 0), (3, 4, 0), (2, 3, 5)],
            ["A", "B", "C", "D", "E"],
        )
        _, updated = generate_virtual_sites3(
            u, ["A", "B", "C"], mass_split="equal", mapping=mapping, resname="MOL"
        )
        assert mapping == original
        assert updated["MOL"]["D"]["mass"] == 0.0

    def test_missing_bead_in_mapping_raises(self):
        mapping = {"MOL": {"A": {"type": "SC3"}}}
        with pytest.raises(ValueError, match="not found in mapping"):
            _add_masses_to_mapping(mapping, "MOL", ["A", "Z"], ["A"], "equal")

    def test_frame_bead_outside_selection_raises(self):
        mapping = {"MOL": {"A": {"type": "SC3"}, "B": {"type": "SC3"}}}
        with pytest.raises(ValueError, match="must be part of the selection"):
            _add_masses_to_mapping(mapping, "MOL", ["A"], ["A", "B"], "equal")

    def test_unsupported_scheme_raises(self):
        mapping = {"MOL": {"A": {"type": "SC3"}}}
        with pytest.raises(ValueError, match="Unsupported mass_split"):
            _add_masses_to_mapping(mapping, "MOL", ["A"], ["A"], "bogus")


# ---------------------------------------------------------------------------
# align_mol_to_single_traj
# ---------------------------------------------------------------------------


class TestAlignMolToSingleTraj:
    def test_output_files_created(self, two_residue_gro_xtc, tmp_path):
        gro, xtc, _ = two_residue_gro_xtc
        out_xtc, out_gro = tmp_path / "aligned.xtc", tmp_path / "ref.gro"
        align_mol_to_single_traj(
            gro,
            xtc,
            selection="resname MOL",
            align_selection="name A B C",
            output_xtc=str(out_xtc),
            output_gro=str(out_gro),
            return_average=False,
        )
        assert out_xtc.exists()
        assert out_gro.exists()

    def test_one_aligned_frame_per_residue_per_input_frame(
        self, two_residue_gro_xtc, tmp_path
    ):
        gro, xtc, _ = two_residue_gro_xtc
        out_xtc, out_gro = tmp_path / "aligned.xtc", tmp_path / "ref.gro"
        align_mol_to_single_traj(
            gro,
            xtc,
            selection="resname MOL",
            align_selection="name A B C",
            output_xtc=str(out_xtc),
            output_gro=str(out_gro),
            return_average=False,
        )
        aligned = mda.Universe(str(out_gro), str(out_xtc))
        # 2 residues x 2 input frames = 4 output frames
        assert len(aligned.trajectory) == 4

    def test_alignment_recovers_reference_geometry(self, two_residue_gro_xtc, tmp_path):
        """
        Residue 2 is a rigid copy of residue 1 (translated, and rotated in
        frame 2). Aligning on the full atom set should map every molecule,
        in every frame, back onto the reference triangle.
        """
        gro, xtc, ref_tri = two_residue_gro_xtc
        out_xtc, out_gro = tmp_path / "aligned.xtc", tmp_path / "ref.gro"
        align_mol_to_single_traj(
            gro,
            xtc,
            selection="resname MOL",
            align_selection="name A B C",
            output_xtc=str(out_xtc),
            output_gro=str(out_gro),
            return_average=False,
        )
        aligned = mda.Universe(str(out_gro), str(out_xtc))
        for _ in aligned.trajectory:
            assert aligned.atoms.positions == pytest.approx(ref_tri, abs=1e-3)

    def test_average_gro_written_when_requested(self, two_residue_gro_xtc, tmp_path):
        gro, xtc, _ = two_residue_gro_xtc
        out_xtc, out_gro = tmp_path / "aligned.xtc", tmp_path / "ref.gro"
        avg_gro = tmp_path / "avg.gro"
        align_mol_to_single_traj(
            gro,
            xtc,
            selection="resname MOL",
            align_selection="name A B C",
            output_xtc=str(out_xtc),
            output_gro=str(out_gro),
            return_average=True,
            average_gro=str(avg_gro),
        )
        assert avg_gro.exists()

    def test_average_not_written_when_disabled(self, two_residue_gro_xtc, tmp_path):
        gro, xtc, _ = two_residue_gro_xtc
        out_xtc, out_gro = tmp_path / "aligned.xtc", tmp_path / "ref.gro"
        avg_gro = tmp_path / "avg.gro"
        align_mol_to_single_traj(
            gro,
            xtc,
            selection="resname MOL",
            align_selection="name A B C",
            output_xtc=str(out_xtc),
            output_gro=str(out_gro),
            return_average=False,
            average_gro=str(avg_gro),
        )
        assert not avg_gro.exists()


class TestAlignMolToSingleTrajErrors:
    def test_no_residues_matched_raises(self, two_residue_gro_xtc, tmp_path):
        gro, xtc, _ = two_residue_gro_xtc
        with pytest.raises(ValueError, match="No residues matched"):
            align_mol_to_single_traj(
                gro,
                xtc,
                selection="resname XXX",
                align_selection="name A B C",
                output_xtc=str(tmp_path / "o.xtc"),
                output_gro=str(tmp_path / "o.gro"),
                return_average=False,
            )

    def test_reference_residue_out_of_range_raises(self, two_residue_gro_xtc, tmp_path):
        gro, xtc, _ = two_residue_gro_xtc
        with pytest.raises(ValueError, match="out of range"):
            align_mol_to_single_traj(
                gro,
                xtc,
                selection="resname MOL",
                align_selection="name A B C",
                reference_residue=5,
                output_xtc=str(tmp_path / "o.xtc"),
                output_gro=str(tmp_path / "o.gro"),
                return_average=False,
            )

    def test_mismatched_atom_counts_raises(
        self, mismatched_atom_count_gro_xtc, tmp_path
    ):
        gro, xtc = mismatched_atom_count_gro_xtc
        with pytest.raises(ValueError, match="must have the same number of atoms"):
            align_mol_to_single_traj(
                gro,
                xtc,
                selection="resname MOL",
                align_selection="name A B",
                output_xtc=str(tmp_path / "o.xtc"),
                output_gro=str(tmp_path / "o.gro"),
                return_average=False,
            )

    def test_empty_align_selection_raises(
        self, mismatched_align_selection_gro_xtc, tmp_path
    ):
        gro, xtc = mismatched_align_selection_gro_xtc
        with pytest.raises(ValueError, match="selected 0 atoms"):
            align_mol_to_single_traj(
                gro,
                xtc,
                selection="resname MOL",
                align_selection="name ZZZZ",
                output_xtc=str(tmp_path / "o.xtc"),
                output_gro=str(tmp_path / "o.gro"),
                return_average=False,
            )

    def test_mismatched_align_selection_across_residues_raises(
        self, mismatched_align_selection_gro_xtc, tmp_path
    ):
        gro, xtc = mismatched_align_selection_gro_xtc
        with pytest.raises(ValueError, match="Alignment selection must match"):
            align_mol_to_single_traj(
                gro,
                xtc,
                selection="resname MOL",
                align_selection="name A B C",
                output_xtc=str(tmp_path / "o.xtc"),
                output_gro=str(tmp_path / "o.gro"),
                return_average=False,
            )


# ---------------------------------------------------------------------------
# rigid_units / vsite_frames
# ---------------------------------------------------------------------------

# Two triangles sharing bead C, flat in xy (Å); F hangs from A, outside the unit.
_GEOMETRY = {
    "A": (0.0, 0.0, 0.0),
    "B": (4.0, 0.0, 0.0),
    "C": (2.0, 2.5, 0.0),
    "D": (0.0, 6.0, 0.0),
    "E": (4.0, 6.0, 0.0),
}
_NEIGHBOURS = {
    "A": ["B", "C", "F"],
    "B": ["A", "C"],
    "C": ["A", "B", "D", "E"],
    "D": ["C", "E"],
    "E": ["C", "D"],
    "F": ["A"],
}


def _survey(neighbours=_NEIGHBOURS, via=None):
    """A `bead_neighbours`-style survey; `via` maps pairs to unmapped linker atoms."""
    via = via or {}
    order = list(neighbours)
    pairs = sorted(
        {tuple(sorted((a, b), key=order.index)) for a in order for b in neighbours[a]},
        key=lambda p: [order.index(x) for x in p],
    )
    links = [
        {
            "beads": p,
            "kinds": ["via_unmapped"] if p in via else ["direct"],
            "linker_atoms": list(via.get(p, [])),
        }
        for p in pairs
    ]
    return {
        "neighbours": neighbours,
        "links": links,
        "rings": _bead_rings(neighbours),
        **_bead_paths(neighbours),
    }


def _trajectory(geometry, n_frames=400, noise=None, seed=0, dimensions=None):
    """
    Rigid-body copies of `geometry` (randomly rotated and moved), plus bead F
    4 Å from A in a random direction, plus Gaussian noise per bead
    (`noise`: {bead: sd per coordinate, Å}). One residue named MOL.
    """
    rng = np.random.default_rng(seed)
    names = [*geometry, "F"]
    base = np.array(list(geometry.values()))
    frames = []
    for rot in Rotation.random(n_frames, random_state=seed):
        f = rng.normal(size=3)
        f = base[0] + 4.0 * f / np.linalg.norm(f)
        xyz = rot.apply(np.vstack([base, f])) + rng.uniform(5, 15, 3)
        for bead, sd in (noise or {}).items():
            xyz[names.index(bead)] += rng.normal(0, sd, 3)
        frames.append(xyz)
    u = mda.Universe.empty(
        n_atoms=len(names), n_residues=1, atom_resindex=np.zeros(len(names), int)
    )
    u.add_TopologyAttr("name", names)
    u.add_TopologyAttr("resname", ["MOL"])
    u.add_TopologyAttr("resid", [1])
    u.load_new(
        np.array(frames, dtype=np.float32), format=MemoryReader, dimensions=dimensions
    )
    return u


def _average(geometry):
    return make_universe(list(geometry.values()), list(geometry))


class TestGenerateVirtualSitesNConstraints:
    @staticmethod
    def _constraints(lines):
        start = lines.index("[ constraints ]") + 1
        rows = [l.split() for l in lines[start : lines.index("", start)]]
        assert all(r[2] == "1" for r in rows)
        return [(r[0], r[1]) for r in rows], [float(r[3]) for r in rows]

    def test_hinge_writes_its_five_pairs(self):
        # Hinge A [B D] E: every pair but A-E, in nm
        lines, _ = generate_virtual_sitesN(
            _average(_GEOMETRY),
            ["A", "B", "D", "E"],
            output="name",
            include_constraints=True,
        )
        pairs, dists = self._constraints(lines)
        assert pairs == [("A", "B"), ("A", "D"), ("B", "D"), ("B", "E"), ("D", "E")]
        assert dists == pytest.approx([0.4, 0.6, np.hypot(0.4, 0.6), 0.6, 0.4])
        assert lines.index("[ constraints ]") < lines.index("[ virtual_sitesn ]")

    def test_three_frame_atoms_write_every_pair(self):
        lines, _ = generate_virtual_sitesN(
            _average(_GEOMETRY),
            ["A", "B", "D"],
            selection="name A B C D",
            output="name",
            include_constraints=True,
        )
        pairs, _ = self._constraints(lines)
        assert pairs == [("A", "B"), ("A", "D"), ("B", "D")]

    def test_no_constraints_by_default(self):
        lines, _ = generate_virtual_sitesN(
            _average(_GEOMETRY), ["A", "B", "D", "E"], output="name"
        )
        assert "[ constraints ]" not in lines


class TestBeadCoordinates:
    def test_molecule_made_whole_across_the_box(self):
        u = _trajectory(_GEOMETRY, n_frames=1)
        pos = u.atoms.positions
        pos[:] = [
            (19.0, 10, 10),
            (21.5, 10, 10),
            (1, 1, 1),
            (2, 2, 2),
            (3, 3, 3),
            (4, 4, 4),
        ]
        u.atoms.positions = pos
        u.dimensions = [20, 20, 20, 90, 90, 90]
        u.atoms.wrap()
        xyz = _bead_coordinates(u, "MOL", ["A", "B"])
        assert np.linalg.norm(xyz[0, 1] - xyz[0, 0]) == pytest.approx(2.5, abs=1e-4)

    def test_one_sample_per_residue_and_frame(self, two_residue_gro_xtc):
        gro, xtc, _ = two_residue_gro_xtc
        u = mda.Universe(gro, xtc)
        xyz = _bead_coordinates(u, "MOL", ["A", "B", "C"])
        assert xyz.shape == (len(u.trajectory) * 2, 3, 3)

    def test_missing_bead_raises(self):
        with pytest.raises(ValueError, match="appears 0 times"):
            _bead_coordinates(_trajectory(_GEOMETRY, 1), "MOL", ["A", "Z"])

    def test_unknown_residue_raises(self):
        with pytest.raises(ValueError, match="No residues named"):
            _bead_coordinates(_trajectory(_GEOMETRY, 1), "XXX", ["A"])


class TestRigidUnits:
    def test_fused_rings_found_and_rigid(self):
        u = _trajectory(_GEOMETRY, noise=dict.fromkeys(_GEOMETRY, 0.02))
        (unit,) = rigid_units(u, "MOL", _survey(), verbose=False)
        assert unit["beads"] == ["A", "B", "C", "D", "E"]
        assert unit["rings"] == [["A", "B", "C"], ["C", "D", "E"]]
        assert unit["status"] == "rigid"
        assert unit["max_sd"] < 0.10
        assert len(unit["pair_sd"]) == 10
        (att,) = unit["attached"]
        assert (att["bead"], att["to"], att["status"]) == ("F", ["A"], "flexible")

    def test_inside_terms_are_those_within_the_unit(self):
        survey = _survey()
        (unit,) = rigid_units(_trajectory(_GEOMETRY), "MOL", survey, verbose=False)
        inside = unit["inside_terms"]
        for key in ("angles", "dihedrals", "skip_angles"):
            expected = [t for t in survey[key] if "F" not in t]
            assert [tuple(t) for t in inside[key]] == [tuple(t) for t in expected]
        assert ("A", "C", "D") in [tuple(t) for t in inside["angles"]]

    @pytest.mark.parametrize(
        ("sd", "status"), [(0.125, "borderline"), (0.3, "flexible")]
    )
    def test_one_loose_bead_sets_the_status(self, sd, status):
        u = _trajectory(_GEOMETRY, n_frames=2000, noise={"E": sd})
        (unit,) = rigid_units(u, "MOL", _survey(), verbose=False)
        assert unit["status"] == status
        worst = max(unit["pair_sd"], key=unit["pair_sd"].get)
        assert "E" in worst.split("-")
        assert unit["max_sd"] == pytest.approx(sd, rel=0.1)

    def test_thresholds_are_parameters(self):
        u = _trajectory(_GEOMETRY, n_frames=2000, noise={"E": 0.125})
        (unit,) = rigid_units(u, "MOL", _survey(), sd_rigid=0.2, verbose=False)
        assert unit["status"] == "rigid"

    def test_a_single_ring_is_not_a_unit(self):
        neighbours = {
            "A": ["B", "C"],
            "B": ["A", "C"],
            "C": ["A", "B", "D"],
            "D": ["C"],
        }
        geometry = {k: _GEOMETRY[k] for k in "ABCD"}
        u = _trajectory(geometry)
        assert rigid_units(u, "MOL", _survey(neighbours), verbose=False) == []

    def test_ring_around_one_unmapped_group_is_not_a_triangle(self):
        group = ["X1", "X2"]
        via = {("C", "D"): group, ("C", "E"): group, ("D", "E"): group}
        u = _trajectory(_GEOMETRY)
        assert rigid_units(u, "MOL", _survey(via=via), verbose=False) == []

    def test_beads_measures_the_given_group(self):
        u = _trajectory(_GEOMETRY, noise=dict.fromkeys(_GEOMETRY, 0.02))
        (unit,) = rigid_units(
            u, "MOL", _survey(), beads=["F", "A", "B", "C"], verbose=False
        )
        assert unit["beads"] == ["A", "B", "C", "F"]
        assert unit["rings"] == [["A", "B", "C"]]
        assert unit["status"] == "flexible"
        assert [a["bead"] for a in unit["attached"]] == ["D", "E"]

    def test_beads_not_in_the_survey_raise(self):
        with pytest.raises(ValueError, match="not in the survey"):
            rigid_units(_trajectory(_GEOMETRY), "MOL", _survey(), beads=["A", "B", "Z"])

    def test_report(self, capsys):
        rigid_units(_trajectory(_GEOMETRY), "MOL", _survey(), verbose=True)
        out = capsys.readouterr().out
        assert "A B C D E   rigid" in out
        assert "rings: A-B-C, C-D-E" in out
        assert "attached: F → A" in out
        assert "inside the unit" in out

    def test_report_without_units(self, capsys):
        neighbours = {"A": ["B"], "B": ["A"]}
        rigid_units(
            _trajectory({k: _GEOMETRY[k] for k in "AB"}), "MOL", _survey(neighbours)
        )
        assert "none (no two 3-bead rings share a bead)" in capsys.readouterr().out


class TestVsiteFrames:
    BEADS: ClassVar = ["A", "B", "C", "D", "E"]

    @pytest.fixture
    def exact(self):
        """Exactly rigid unit: every buildable frame rebuilds every site."""
        return vsite_frames(
            _trajectory(_GEOMETRY, n_frames=50),
            "MOL",
            self.BEADS,
            _average(_GEOMETRY),
            survey=_survey(),
            verbose=False,
        )

    @staticmethod
    def _find(frames, kind, frame):
        return next(f for f in frames if f["kind"] == kind and f["frame"] == frame)

    def test_every_frame_scored(self, exact):
        assert sum(f["kind"] == "triangle" for f in exact) == 10  # C(5, 3)
        assert sum(f["kind"] == "hinge" for f in exact) == 30  # C(5, 4) x 6 edges

    def test_rigid_unit_rebuilt_exactly(self, exact):
        for f in exact:
            if f["buildable"]:
                assert f["worst_max"] < 1e-3, f["frame"]

    def test_hinge_buildable_only_with_sites_inside(self, exact):
        inside = self._find(exact, "hinge", ["A", "B", "D", "E"])
        assert inside["buildable"]
        assert inside["sites"] == ["C"]
        assert inside["constraints"] == [
            ["A", "B"],
            ["A", "D"],
            ["B", "D"],
            ["B", "E"],
            ["D", "E"],
        ]
        assert inside["improper"] == ["A", "B", "D", "E"]
        outside = self._find(exact, "hinge", ["A", "B", "C", "D"])
        assert not outside["buildable"]
        assert "'E'" in outside["problem"]

    def test_buildable_agrees_with_the_generator(self, exact):
        avg = _average(_GEOMETRY)
        for f in exact:
            if f["kind"] != "hinge":
                continue
            try:
                generate_virtual_sitesN(avg, f["frame"])
                accepted = True
            except ValueError:
                accepted = False
            assert accepted == f["buildable"], f["frame"]

    def test_triangle_inside_count_and_shape(self, exact):
        f = self._find(exact, "triangle", ["A", "B", "D"])
        assert f["sites"] == ["C", "E"]
        assert f["inside"] == 1  # C inside, E outside
        assert f["funct"] == {"C": 1, "E": 1}  # flat unit: no out-of-plane part
        assert f["equilateral"] == pytest.approx(4 / np.hypot(4, 6))
        assert f["max_angle"] == pytest.approx(90.0)
        assert f["constraints"] == [["A", "B"], ["A", "D"], ["B", "D"]]
        assert f["improper"] is None and f["fold"] is None

    def test_out_of_plane_site_and_c_cutoff(self):
        geometry = {**_GEOMETRY, "C": (2.0, 2.5, 0.5)}
        args = (_trajectory(geometry, 20), "MOL", self.BEADS, _average(geometry))
        # c = 0.05 nm / (2 x 0.12 nm²) ≈ 0.21: type 4 by default, exact
        f = self._find(vsite_frames(*args, verbose=False), "triangle", ["A", "B", "D"])
        assert f["funct"]["C"] == 4
        assert f["error"]["C"]["average"] < 1e-4
        # above the cutoff it is written in-plane (type 1): off by its height
        f = self._find(
            vsite_frames(*args, c_cutoff=0.5, verbose=False),
            "triangle",
            ["A", "B", "D"],
        )
        assert f["funct"]["C"] == 1
        assert f["error"]["C"]["average"] == pytest.approx(0.5, abs=1e-4)
        assert f["error"]["C"]["max"] == pytest.approx(0.5, abs=1e-3)

    def test_fold_of_a_flat_hinge(self, exact):
        # shared edge B-D is a diagonal: wings on opposite sides (trans)
        trans = self._find(exact, "hinge", ["A", "B", "D", "E"])
        assert abs(trans["fold"]["mean"]) == pytest.approx(180.0, abs=0.1)
        # shared edge B-E is a side: wings on the same side (cis)
        cis = self._find(exact, "hinge", ["A", "B", "E", "D"])
        assert cis["fold"]["mean"] == pytest.approx(0.0, abs=0.1)
        assert cis["fold"]["sd"] < 0.1

    def test_dihedrals_match_mdanalysis(self):
        xyz = np.random.default_rng(1).normal(size=(100, 4, 3))
        expected = np.degrees(calc_dihedrals(*(xyz[:, i] for i in range(4))))
        assert np.allclose(_dihedrals_deg(xyz), expected, atol=1e-6)

    def test_diagonal_flag(self, exact):
        # Rectangle A-B-E-D with C inside: diagonals B-D and A-E
        on_abde = [
            f["frame"]
            for f in exact
            if f["kind"] == "hinge" and set(f["frame"]) == {"A", "B", "D", "E"}
        ]
        diagonal = [f["frame"] for f in exact if f["kind"] == "hinge" and f["diagonal"]]
        assert len(on_abde) == 6
        assert sorted(f for f in diagonal if f in on_abde) == [
            ["A", "B", "D", "E"],
            ["B", "A", "E", "D"],
        ]
        assert all(f["diagonal"] is None for f in exact if f["kind"] == "triangle")

    def test_order_buildable_hinge_diagonal_then_error_then_sds(self):
        noise = {"A": 0.03, "B": 0.03, "C": 0.08, "D": 0.03, "E": 0.03}
        frames = vsite_frames(
            _trajectory(_GEOMETRY, 300, noise=noise),
            "MOL",
            self.BEADS,
            _average(_GEOMETRY),
            verbose=False,
        )
        keys = [
            (
                not f["buildable"],
                f["kind"] != "hinge",
                f["diagonal"] is False,
                round(f["worst_p95"], 3),
                f["max_side_sd"],
                f["mean_side_sd"],
            )
            for f in frames
        ]
        assert keys == sorted(keys)
        assert frames[0]["kind"] == "hinge" and frames[0]["diagonal"]
        assert frames[0]["buildable"] and not frames[-1]["buildable"]
        assert frames[0]["worst_p95"] > 0.01  # noise shows up in the error
        buildable = [f["kind"] for f in frames if f["buildable"]]
        assert buildable == sorted(buildable)  # every hinge before any triangle

    def test_floppier_diagonal_left_free(self):
        # Both diagonal hinges rebuild C the same way; the one leaving A-E
        # (with the loose bead E) unconstrained has the sharper sides
        frames = vsite_frames(
            _trajectory(_GEOMETRY, 300, noise={"E": 0.1}),
            "MOL",
            self.BEADS,
            _average(_GEOMETRY),
            verbose=False,
        )
        first, second = frames[:2]
        assert first["frame"] == ["A", "B", "D", "E"]
        assert second["frame"] == ["B", "A", "E", "D"]
        assert first["worst_p95"] == pytest.approx(second["worst_p95"], abs=1e-6)
        assert first["mean_side_sd"] < second["mean_side_sd"]

    def test_attachments(self, exact):
        on = self._find(exact, "hinge", ["A", "B", "D", "E"])
        assert on["attachments_on_frame"] == ["A"]
        assert on["attachments_as_sites"] == []
        off = self._find(exact, "triangle", ["B", "D", "E"])
        assert off["attachments_on_frame"] == []
        assert off["attachments_as_sites"] == ["A"]

    def test_no_attachments_without_survey(self):
        frames = vsite_frames(
            _trajectory(_GEOMETRY, 5),
            "MOL",
            self.BEADS,
            _average(_GEOMETRY),
            verbose=False,
        )
        assert all(not f["attachments_on_frame"] for f in frames)

    def test_kinds(self):
        frames = vsite_frames(
            _trajectory(_GEOMETRY, 5),
            "MOL",
            self.BEADS,
            _average(_GEOMETRY),
            kinds=("triangle",),
            verbose=False,
        )
        assert {f["kind"] for f in frames} == {"triangle"}

    @pytest.mark.parametrize(
        ("beads", "kinds", "match"),
        [
            (["A", "A", "B"], ("triangle",), "repeated"),
            (["A", "B"], ("triangle",), "at least 3"),
            (["A", "B", "C"], ("square",), "Unknown frame kinds"),
        ],
    )
    def test_bad_input_raises(self, beads, kinds, match):
        with pytest.raises(ValueError, match=match):
            vsite_frames(
                _trajectory(_GEOMETRY, 2),
                "MOL",
                beads,
                _average(_GEOMETRY),
                kinds=kinds,
            )

    def test_report(self, capsys):
        vsite_frames(
            _trajectory(_GEOMETRY, 5),
            "MOL",
            self.BEADS,
            _average(_GEOMETRY),
            survey=_survey(),
            top=2,
            verbose=True,
        )
        out = capsys.readouterr().out
        assert "Virtual-site frames for A B C D E" in out
        assert "hinge (best 2 of 6 buildable; 24 not buildable)" in out
        assert "triangle (best 2 of 10 buildable" in out
        line = next(l for l in out.splitlines() if "A [B D] E" in l)
        assert " diag " in line
        assert "A on frame" in out
