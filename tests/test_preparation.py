from math import dist
from pathlib import Path
from shutil import copy

import gemmi
import pytest

from pypka import SiteID, Titration, getTitrableSites
from pypka.clean.checksites import calculate_site_centers
from pypka.clean.formats import new_pdb_line, read_pdb_line
from pypka.clean.hydrogens import add_tautomers
from pypka.clean.prepare import prepare_structure
from pypka.manifest import build_manifest

FIXTURES = Path(__file__).parent


def test_site_centers_share_periodic_origin_without_wrapping_z():
    hydrogens = [(1, 9, 11), (2, 0, 13)]
    atoms = [(9, 1, 1), *hydrogens]
    focus, centroid = calculate_site_centers(atoms, hydrogens, (10, 10, 10))
    assert focus == [10.5, 0, 7]
    assert centroid == (11.5, -0.5, 12)
    assert calculate_site_centers(atoms, hydrogens) == ([5, 4.5, 7], (1.5, 4.5, 12))


@pytest.mark.parametrize(
    "family, prefix", [("GROMOS", "HO"), ("CHARMM", "HT"), ("AMBER", "HC")]
)
def test_terminal_sidechain_proton_geometry(tmp_path, family, prefix):
    atoms = {
        "CB": (0, 0, 0),
        "OG": (1, 0, 0),
        "HG1": (1, 1, 0),
        "C": (2, 0, 0),
        "O": (3, 0, 0),
        "OXT": (2, 1, 0),
    }
    source, output = tmp_path / "in.pqr", tmp_path / "out.pdb"
    source.write_text(
        "".join(
            new_pdb_line(i, name, "SER", 4, *xyz, chain="A")
            for i, (name, xyz) in enumerate(atoms.items(), 1)
        )
    )
    add_tautomers(source, {"A": {4: "SER", "4": "CTR"}}, family, output)
    records = [read_pdb_line(line) for line in output.read_text().splitlines()]
    positions = {row[0]: row[5:] for row in records}
    assert len(records) == len(atoms) + 6
    for i, oxygen in enumerate(("O", "OXT"), 1):
        for j in (1, 2):
            assert dist(positions[f"{prefix}{i}{j}"], atoms[oxygen]) == pytest.approx(
                1, abs=0.001
            )
    assert positions["HG2"] == (1, -0.5, 0.866)
    assert positions["HG3"] == (1, -0.5, -0.866)


def test_incomplete_carboxyl_reports_site_and_missing_atom(tmp_path):
    source = tmp_path / "input.pqr"
    source.write_text(new_pdb_line(1, "CG", "ASP", 8, 1, 2, 3, chain="B"))
    with pytest.raises(ValueError, match="OD1.*ASP B:8"):
        add_tautomers(source, {"B": {8: "ASP"}}, "GROMOS", tmp_path / "out.pdb")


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


def test_default_keeps_side_chains_and_optimizes_hydrogens(tmp_path):
    source = copy(FIXTURES.parent / "benchmarks/pkad-r/inputs/1YMB.pdb", tmp_path)
    output = tmp_path / "out.pqr"

    def positions(path):
        return {
            (line[12:16].strip(), int(line[22:26])): read_pdb_line(line)[5:]
            for line in path.read_text().splitlines() if line.startswith("ATOM")
        }

    original = positions(Path(source))
    prepare_structure(source, output, "GROMOS")
    default = positions(output)
    for key in [("ND1", 119), ("NE2", 152)]:
        assert default[key] == original[key]
    prepare_structure(source, output, "GROMOS", optimize=False)
    assert default["HG", 58] != positions(output)["HG", 58]
    prepare_structure(source, output, "GROMOS", preserve_heavy_atoms=False)
    assert dist(default["ND1", 119], positions(output)["ND1", 119]) > 2


def test_clash_removal_preserves_terminal_bonds(tmp_path):
    source = copy(FIXTURES / "lyso/lyso_multichain_all/lyso.pdb", tmp_path)
    output = tmp_path / "out.pqr"
    prepare_structure(source, output, "GROMOS", preserve_heavy_atoms=False)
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


def _ktp_cif(tmp_path, chain, offset, insertion=" "):
    structure = gemmi.read_structure(str(FIXTURES / "ktp/ktp_pdb_allsites/ktp.pdb"))
    segment = structure[0][0]
    segment.name = chain
    for index, residue in enumerate(segment):
        residue.seqid = gemmi.SeqId(residue.seqid.num + offset, insertion if index == 0 else " ")
    source = tmp_path / f"{chain}.cif"
    structure.make_mmcif_document().write_file(str(source))
    return str(source)


def test_author_ids_through_selection_and_fixed_sites(tmp_path):
    source = _ktp_cif(tmp_path, "XY", 10000, "B")
    tyrosine = SiteID("XY", 10001, "B")
    assert tyrosine in getTitrableSites(source)[0]["XY"]
    params = dict(structure=source, ncpus=1, progress=False)
    run = Titration(params, sites={"XY": [tyrosine]}, fixed_sites={"XY": {"10002C": 1}},
                    run="preprocess")
    assert run.preprocessing_report["accepted"] == [tyrosine]
    assert run.preprocessing_report["excluded"] == [
        (SiteID("XY", 10002, terminal="CTR"), "fixed")
    ]
    with pytest.raises(ValueError, match="Cannot export"):
        Titration(dict(params, save_pdb=str(tmp_path / "out.pdb")), run="preprocess")
    assert not (tmp_path / "out.pdb").exists()


def test_native_cif_solver_and_replay_parity(tmp_path):
    source = _ktp_cif(tmp_path, "XY", 10000)
    reference = _ktp_cif(tmp_path, "a", 0)
    from pypka.clean.mmcif import convert_mmcif

    pdb = tmp_path / "reference.pdb"
    convert_mmcif(reference, pdb)
    params = dict(ncpus=1, progress=False, epsin=2, gsize=41, scaleM=2,
                  pHstep=1, mcsteps=500, eqsteps=50, seed=1234567)
    expected = Titration(dict(params, structure=str(pdb)))
    energies = str(tmp_path / "energies.json")
    actual = Titration(dict(params, structure=source, save_mc_energies=energies))
    replay = Titration(dict(params, structure=source, load_mc_energies=energies))
    assert actual._solver_input == expected._solver_input
    for run in (actual, replay):
        assert [s.pK for s in run] == pytest.approx([s.pK for s in expected], abs=1e-3)
        assert [s.site_id for s in run.results.sites] == [
            SiteID("XY", 10001, terminal="NTR"),
            SiteID("XY", 10001),
            SiteID("XY", 10002, terminal="CTR"),
        ]
        assert run.getTitrationCurve() == expected.getTitrationCurve()
