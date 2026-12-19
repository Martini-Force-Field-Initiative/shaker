"""Tests for shaker/sasa.py, with GROMACS faked."""

import pytest

from shaker import sasa
from shaker.helper import _gmx


@pytest.mark.filterwarnings("ignore:Reader has no dt information")  # one frame
@pytest.mark.parametrize(
    ("gmx_loc", "gmx"),
    [
        ("", "gmx"),
        ("/opt/gmx/bin", "/opt/gmx/bin/gmx"),
        ("/opt/gmx/bin/", "/opt/gmx/bin/gmx"),
    ],
)
def test_gmx_loc_is_a_folder(two_atom_gro_xtc, monkeypatch, gmx_loc, gmx):
    """As in runSim: the folder of `gmx`, with or without the trailing "/"."""
    commands = []
    monkeypatch.setattr(sasa, "_run", lambda cmd, **kwargs: commands.append(cmd))

    sasa.run_SASA("AA", *two_atom_gro_xtc, "MOL", gmx_loc=gmx_loc)

    assert _gmx(gmx_loc) == gmx
    assert [cmd[0] for cmd in commands] == [gmx, gmx]
