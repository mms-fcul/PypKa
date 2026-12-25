from contextlib import nullcontext
from dataclasses import FrozenInstanceError
from io import StringIO
from types import SimpleNamespace
from unittest.mock import patch

import pytest
from pypka.clean.formats import new_pdb_line, new_pqr_line

from pypka.clean.pdb_out import write_output_structure
from pypka.constants import TERMINAL_OFFSET
from pypka.molecule import Molecule
from pypka.site_id import SiteID


def render(molecules, sites, lines, prepared, family="amber"):
    config = SimpleNamespace(
        pypka_params={
            "f_structure_out": "out.pdb",
            "f_structure_out_pH": "7",
            "ff_structure_out": family,
        }
    )
    output = StringIO()
    with patch(
        "pypka.clean.pdb_out.open",
        create=True,
        side_effect=[StringIO(prepared), nullcontext(output)],
    ) as opened:
        write_output_structure(config, sites, molecules, lines)
    assert opened.call_args_list[0].args == ("Hs.pqr",)
    assert opened.call_args_list[1].args == ("out.pdb", "w")
    return output.getvalue().splitlines(keepends=True)


def test_structure_metadata_follows_molecule_chain_without_sites():
    a = Molecule("A", [], {3001: (1, "I")})
    b = Molecule("B", [], {3001: (1, "J")})
    a.saveCYSBridges([3001])
    a.atoms_tit_res = {0: False}
    b.atoms_tit_res = {1: False}
    lines = [
        new_pdb_line(0, "SG", "CYS", 3001, 1, 2, 3, "A"),
        new_pdb_line(1, "SG", "CYS", 3001, 4, 5, 6, "B"),
        "TER\n",
        "ENDMDL\n",
    ]
    prepared = (
        new_pqr_line(1, "SG", "CYS", 3001, 1, 2, 3, 0, 1, "A")
        + new_pqr_line(2, "HA", "CYS", 3001, 7, 8, 9, 0, 1, "B")
        + new_pqr_line(3, "CA", "ALA", 2, 3, 4, 5, 0, 1, "C")
    )
    assert render({"A": a, "B": b}, [], lines, prepared)[2:] == [
        new_pdb_line(1, "SG", "CYX", 1, 1, 2, 3, "A", "I"),
        new_pdb_line(2, "SG", "CYS", 1, 4, 5, 6, "B", "J"),
        new_pdb_line(3, "HA", "CYS", 1, 7, 8, 9, "B", "J"),
        "TER\n",
        new_pdb_line(4, "CA", "ALA", 2, 3, 4, 5, "C"),
    ]


def make_site(molecule, number, name):
    site = molecule.addSite(number)
    site.res_name = name
    site.tit_curve = {7.0: 0.81}
    site.getMostProbTaut = lambda ph: (1, (0.8, 0.6))
    return site


@pytest.mark.parametrize(
    "family, residue, oxygen",
    [("amber", "ASH", "OD2"), ("charmm", "ASP", "OD2"), ("gromos_cph", "AS0", "OD1")],
)
def test_terminal_atoms_follow_sidechain_protomer(family, residue, oxygen):
    molecule = Molecule(" ", [], {})
    terminal = make_site(molecule, TERMINAL_OFFSET + 1, "NTR")
    terminal.termini_resname = "ASP"
    sidechain = make_site(molecule, 1, "ASP")
    molecule.atoms_tit_res = {0: True, 1: True, 2: True}
    lines = [
        new_pdb_line(0, "N", "NT3", terminal.res_number, 0, 0, 0, "_"),
        new_pdb_line(1, "OD1", "AS4", 1, 0, 1, 0, "_"),
        new_pdb_line(2, "HD21", "AS4", 1, 0, 0, 1, "_"),
    ]
    result = render({"_": molecule}, [terminal, sidechain], lines, "", family)
    assert result[0] == "REMARK     PypKa assigned protonation states @ pH 7.0\n"
    assert result[2] == "REMARK     NTR  1         0.81         0.80         0.60\n"
    expected = [
        new_pdb_line(1, "N", residue, 1, 0, 0, 0),
        new_pdb_line(2, oxygen, residue, 1, 0, 1, 0),
    ]
    if family == "gromos_cph":
        expected.append(new_pdb_line(3, "HD21", residue, 1, 0, 0, 1))
    assert result[4:] == expected


def test_hydrogen_restoration_is_local_and_respects_selected_state():
    molecule = Molecule("A", [], {})
    molecule.atoms_tit_res = {0: True, 1: True}
    site = make_site(molecule, 1, "HIS")
    lines = [
        new_pdb_line(0, "N", "HI2", 1, 0, 0, 0, "A"),
        new_pdb_line(1, "H", "HI2", 1, 1, 0, 0, "A"),
    ]
    prepared = "".join(
        new_pqr_line(i, name, "HIP", 1, i, 2, 3, 0, 1, "A")
        for i, name in enumerate(("H1", "HE2", "HA", "HB2", "H"))
    )
    assert render({"A": molecule}, [site], lines, prepared)[3:] == [
        new_pdb_line(1, "N", "HID", 1, 0, 0, 0, "A"),
        new_pdb_line(3, "HB2", "HID", 1, 3, 2, 3, "A"),
        new_pdb_line(4, "HA", "HID", 1, 2, 2, 3, "A"),
        new_pdb_line(5, "H", "HID", 1, 1, 0, 0, "A"),
    ]
    assert len(render({"A": molecule}, [site], lines, "")) == 5


@pytest.mark.parametrize(
    "selector, expected",
    [
        (6000, SiteID(" ", 6000)),
        ("-1N", SiteID(" ", -1, terminal="NTR")),
        ("0C", SiteID(" ", 0, terminal="CTR")),
        ("5A", SiteID(" ", 5, "A")),
        ("5AC", SiteID(" ", 5, "A", "CTR")),
    ],
)
def test_site_selector_round_trip(selector, expected):
    assert SiteID.from_legacy(" ", selector) == expected
    assert expected.to_legacy() == str(selector)


def test_site_identity_distinguishes_chains_insertions_and_both_termini():
    ids = {
        SiteID("A", 1),
        SiteID("B", 1),
        SiteID("A", 1, "N"),
        SiteID.from_legacy("A", "1N"),
        SiteID.from_legacy("A", "1C"),
    }
    assert len(ids) == 5
    with pytest.raises(FrozenInstanceError):
        next(iter(ids)).chain = "C"
    with pytest.raises(ValueError, match="ambiguous"):
        SiteID("A", 1, "N").to_legacy()
    with pytest.raises(ValueError, match="collides"):
        SiteID("A", 3001).to_internal({3001: (1, "A")})


@pytest.mark.parametrize("name", ["ASP", "NTR", "CTR"])
def test_site_id_restores_insertions_before_round_trip(name):
    molecule = Molecule("B", [], {6001: (1, "A")})
    terminal = None if name == "ASP" else name
    site = molecule.addSite(6001 + (TERMINAL_OFFSET if terminal else 0))
    site.res_name = name
    identity = SiteID.from_site(site)
    assert identity == SiteID("B", 1, "A", terminal)
    assert molecule[identity.to_internal(molecule.icodes)] is site
    with pytest.raises(ValueError, match="insertion mapping"):
        identity.to_internal({})
