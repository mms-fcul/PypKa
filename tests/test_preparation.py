from math import dist
from pathlib import Path
from shutil import copy

import pytest

from pypka import SiteID, Titration, getTitrableSites
from pypka.clean.prepare import prepare_structure
from pypka.manifest import build_manifest

FIXTURES = Path(__file__).parent


def test_discovery_preserves_author_number_when_insertions_collide():
    sites, _ = getTitrableSites(FIXTURES / "proteins/4ZKS/4ZKS.pdb")
    assert SiteID("U", 62, "A") in sites["U"]
    assert SiteID("U", 63, "A") not in sites["U"]


@pytest.mark.parametrize(
    "family, name, optimize",
    [("GROMOS", "HIS", True), ("AMBER", "HIP", False), ("CHARMM", "HSP", False)],
)
def test_histidine_and_disulfides(tmp_path, family, name, optimize):
    source = copy(FIXTURES / "lyso/lyso_pdb_all/lyso.pdb", tmp_path)
    output = tmp_path / "out.pqr"
    bridges = prepare_structure(source, output, family, optimize)
    assert sorted(bridges["_"]) == [6, 30, 64, 76, 80, 94, 115, 127]
    histidine = {
        row[12:16].strip()
        for row in output.read_text().splitlines()
        if row[17:20] == name and int(row[22:26]) == 15
    }
    assert {"HD1", "HE2"} <= histidine


def test_clash_removal_preserves_terminal_bonds(tmp_path):
    source = copy(FIXTURES / "lyso/lyso_multichain_all/lyso.pdb", tmp_path)
    output = tmp_path / "out.pqr"
    prepare_structure(source, output, "GROMOS")
    atoms = {
        (line[21], int(line[22:26]), line[12:16].strip()): tuple(
            float(line[i : i + 8]) for i in (30, 38, 46)
        )
        for line in output.read_text().splitlines()
    }
    for chain, number in (("A", 12), ("C", 40), ("D", 129)):
        assert 1.1 < dist(atoms[chain, number, "C"], atoms[chain, number, "O2"]) < 1.4
    for hydrogen in ("H2", "H3"):
        assert 0.8 < dist(atoms["B", 13, "N"], atoms["B", 13, hydrogen]) < 1.3


@pytest.mark.parametrize("suffix", ["cif", "mmcif"])
def test_cif_selection_and_original_manifest(tmp_path, suffix):
    source = tmp_path / f"ktp.{suffix}"
    columns = "group_PDB type_symbol label_atom_id label_comp_id label_asym_id label_seq_id Cartn_x Cartn_y Cartn_z"
    rows = ["data_ktp", "loop_", *("_atom_site." + c for c in columns.split())]
    for line in (FIXTURES / "ktp/ktp_pdb_allsites/ktp.pdb").read_text().splitlines():
        if line.startswith("ATOM"):
            atom = line[12:16].strip()
            rows.append(
                f"ATOM {atom[0]} {atom} {line[17:20]} A {line[22:26]} {line[30:54]}"
            )
    source.write_text("\n".join(rows) + "\n")
    sites, _ = getTitrableSites(str(source))
    assert 1 in sites["A"]
    run = Titration(
        dict(structure=str(source), epsin=2, ionicstr=0.1, ncpus=1),
        sites={"A": (SiteID("A", 1),)},
        run="preprocess",
    )
    assert run.preprocessing_report["accepted"] == [SiteID("A", 1)]
    assert build_manifest(run)["input"]["name"] == source.name
