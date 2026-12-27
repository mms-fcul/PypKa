from pathlib import Path

import numpy as np
import pytest

from pypka import SiteID, Titration
from pypka.cli import read_settings
from tests.reference import KTP_PDB, ExpectedTitration, pkints, read_states

FIXTURES = Path(__file__).resolve().parent
BOX = (4.0, 4.0, 8.0)  # nm


def check_energies(calculation, **options):
    """Compare every energy with the ones summed over the prepared atoms."""
    expected = ExpectedTitration(calculation, **options)
    for site, values in zip(calculation, expected.pkint):
        states = [t for t in site.getOrderedTautomersList() if not t.isRefTautomer()]
        assert [state.pKint for state in states] == pytest.approx(values, abs=1e-5)
    _, _, lookup, interactions = calculation.getSiteInteractions()
    for (i, j), energies in expected.pair.items():
        for a, row in enumerate(energies):
            for b, energy in enumerate(row):
                assert interactions[lookup[i][a]][lookup[j][b]] == pytest.approx(
                    energy, abs=1e-5
                )
    return expected


def penta(name, site):
    return dict(structure=str(FIXTURES / "penta" / name), sites=[site], sts="sts_cphmd")


@pytest.mark.parametrize(
    "options",
    [
        {},
        dict(temp=340),
        dict(structure=str(KTP_PDB), chain=" ", clean_pdb=True),
        dict(
            structure=str(FIXTURES / "proteins/5J6W/5J6W.pdb"),
            clean_pdb=True,
            sites=["1N", "15", "19", "19C"],
        ),
        penta("ASP/asp1.gro", "4"),
        penta("CYS/protein_001.gro", "4"),
        penta("GLU/protein_003.gro", "4"),
        penta("HIS/protein_003.gro", "4"),
        penta("CTR/ctr1.gro", "6C"),
    ],
    ids=["gro", "temperature", "cleaned", "protein", "ASP", "CYS", "GLU", "HIS", "CTR"],
)
def test_titration_matches_boltzmann_average(coulomb, tripeptide, options):
    calculation = tripeptide(**dict(dict(pHstep=0.5, mcsteps=20000), **options))
    expected = check_energies(calculation)
    for pH in calculation.getTotalProtonationCurve():
        sampled = [site.getSampledProt(pH) for site in calculation]
        assert sampled == pytest.approx(expected.occupancy(pH).tolist(), abs=0.03)
    pkas = expected.pkas()
    assert any(1 < pka < 13 for pka in pkas)
    for site, pka in zip(calculation, pkas):
        if 1 < pka < 13:
            assert site.pK == pytest.approx(pka, abs=0.1)


@pytest.mark.parametrize("ff", ["AMBER14SB", "CHARMM36m"])
@pytest.mark.parametrize(
    "pdb, chain, sites, residues",
    [
        (KTP_PDB, " ", ["1N", "1", "2C"], range(1, 3)),
        # From an N-terminal proline to a C-terminal cysteine.
        (
            FIXTURES / "proteins/2A25/2A25.pdb",
            "A",
            ["126", "147", "282", "282C"],
            [*range(125, 129), *range(145, 150), *range(279, 283)],
        ),
    ],
    ids=["tripeptide", "fragments"],
)
def test_clean_pdb_with_other_force_fields(
    coulomb, tripeptide, pdb, chain, sites, residues, ff
):
    lines = [
        line
        for line in pdb.read_text().splitlines(True)
        if line.startswith("ATOM")
        and line[21] == chain
        and int(line[22:26]) in residues
    ]
    Path("input.pdb").write_text("".join(lines))
    calculation = tripeptide(
        structure="input.pdb", chain=chain, sites=sites, clean_pdb=True, ffID=ff
    )
    assert len(list(calculation)) == len(sites)
    check_energies(calculation)


def test_only_the_titrating_site_is_charged(coulomb, tripeptide):
    calculation = tripeptide(run="PB")
    whole = {atoms.name: atoms for atoms in coulomb if atoms.kind == "whole"}
    model = {atoms.name: atoms for atoms in coulomb if atoms.kind == "model"}
    tautomers = list(calculation.iterAllSitesTautomers())
    assert len(whole) == len(model) == len(tautomers) == 4 + 3 + 5
    assert len(coulomb) == 2 * len(tautomers)
    for tautomer in tautomers:
        key = f"{tautomer.name}_{tautomer.site.res_number}.prm"
        molecule, compound = whole[key], model[key]
        charges = tautomer.charge_set
        names = tautomer.site.atoms
        index = [
            calculation.molecules["A"].getArrayPosition(number)
            for number in names.values()
        ]
        expected = np.zeros(calculation._solver.natoms)
        expected[index] = [charges[name] for name in names]
        np.testing.assert_allclose(molecule.charges, expected, atol=1e-6)
        assert sorted(compound.charges) == pytest.approx(
            sorted(charges.values()), abs=1e-6
        )
        np.testing.assert_allclose(
            np.sort(compound.positions, axis=0),
            np.sort(molecule.positions[index], axis=0),
            atol=1e-4,
        )


def test_distance_cutoff_limits_the_background(coulomb, tripeptide):
    everything = pkints(tripeptide())
    calculation = tripeptide(cutoff=0.6)
    check_energies(calculation, cutoff=6)
    assert pkints(calculation) != pytest.approx(everything, abs=1e-3)


@pytest.mark.parametrize(
    "shift",
    [(1.4, 0.2), (0.2, 1.55), (2.2, 2.2), (3.0, 0), (0, 3.0)],
    ids=lambda shift: "{}-{}".format(*shift),
)
@pytest.mark.parametrize("cutoff", [-1, 0.6])
def test_periodic_translation_changes_nothing(coulomb, tripeptide, shift, cutoff):
    options = dict(box=BOX, cutoff=cutoff, run="PB", slice=0.1)
    centered = pkints(tripeptide(**options))
    del coulomb[:]
    moved = tripeptide(shift=(*shift, 0.5), **options)
    assert pkints(moved) == pytest.approx(centered, abs=2e-3)
    for atoms in coulomb:
        # The site sits in the middle of the box and all atoms lie around it.
        inside = atoms.positions[:, :2]
        assert atoms.acent[:2] == pytest.approx([20, 20])
        assert inside.min() >= -4 and inside.max() <= 44
        charged = inside[np.abs(atoms.charges) > 0]
        assert np.abs(charged - 20).max() < 5


@pytest.mark.parametrize(
    "shift",
    [(1.8, 0), (1.9, 0), (1.5, 0), (0, 1.6), (0, 1.4), (1.8, 1.6)],
    ids=lambda shift: "{}-{}".format(*shift),
)
@pytest.mark.parametrize("cutoff", [-1, 0.6])
def test_residue_split_by_the_periodic_boundary(coulomb, tripeptide, shift, cutoff):
    options = dict(box=BOX, run="PB", cutoff=cutoff)
    moved = tripeptide(shift=(*shift, 0), **options)
    assert pkints(moved) == pytest.approx(pkints(tripeptide(**options)), abs=2e-3)


def test_truncated_grid_drops_atoms_outside_the_box(coulomb, tripeptide):
    # 11 points at 1 point/A, plus 5 % and rounded down, leaves 5 A each side.
    tripeptide(run="PB", truncated_grid=True, gsize=11, scaleP=1)
    whole = [atoms for atoms in coulomb if atoms.kind == "whole"]
    assert whole
    for atoms in whole:
        offsets = np.abs(atoms.positions - atoms.acent).max(axis=1)
        assert np.any(offsets > 5)
        assert np.all(atoms.radii[offsets > 5] == 0)
        assert np.all(atoms.charges[offsets > 5] == 0)
        assert np.count_nonzero(atoms.radii[offsets < 5]) > 5


def test_truncated_periodic_grid_only_drops_distant_atoms(coulomb, tripeptide):
    # The grid spans the 40 A box, so 5 % more leaves 23 A each side.
    options = dict(run="PB", gsize=11, box=BOX, slice=0.4)
    tripeptide(**options)
    everything = [atoms for atoms in coulomb if atoms.kind == "whole"]
    del coulomb[:]
    tripeptide(truncated_grid=True, **options)
    truncated = [atoms for atoms in coulomb if atoms.kind == "whole"]
    assert len(truncated) == len(everything)
    for full, atoms in zip(everything, truncated):
        inside = np.abs(full.positions - full.acent).max(axis=1) < 23
        assert not np.all(inside)
        np.testing.assert_array_equal(atoms.positions, full.positions[inside])
        np.testing.assert_array_equal(atoms.radii, full.radii[inside])
        np.testing.assert_array_equal(atoms.charges, full.charges[inside])


def test_membrane_keeps_every_atom_and_stays_neutral(coulomb, tripeptide):
    tails = [f"C2{i}" for i in range(1, 10)] + [f"C3{i}" for i in range(1, 10)]
    tails += [f"{i}C21" for i in range(9)] + [f"{i}C31" for i in range(7)]
    popc = "N P C1 C2 C3 C11 C12 C13 C14 C15 O11 O12 O13 O14 O21 O22 O31 O32".split()
    cholesterol = [f"C{i}" for i in range(1, 28)] + ["O3", "H3", "H3'", "H6"]
    protein = [
        line for line in KTP_PDB.read_text().splitlines() if line.startswith("ATOM")
    ]
    lines = ["CRYST1   40.000   40.000   80.000  90.00  90.00  90.00 P 1           1"]
    lines += protein
    lipids = [("POP", 100, name) for name in popc + tails]
    lipids += [("CHO", 101, name) for name in cholesterol]
    for i, (residue, number, name) in enumerate(lipids):
        x, y, z = 3 * (i % 10) + 5, 3 * (i // 10) + 5, 60
        lines.append(
            f"ATOM  {i + 100:5d} {name:^4s} {residue:<4s} {number:3d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00"
        )
    Path("membrane.pdb").write_text("\n".join(lines) + "\n")
    calculation = tripeptide(
        structure="membrane.pdb",
        chain=" ",
        clean_pdb=True,
        pbc_dimensions=2,
        lipid_definition={"POPC": "POP", "cholesterol": "CHO"},
        run="PB",
    )
    solver = calculation._solver
    residues = [
        solver.atinf[i].value.decode()[6:10].strip() for i in range(solver.natoms)
    ]
    membrane = np.isin(residues, ["CHL", "PJ2", "POX", "CHO"])
    assert np.count_nonzero(membrane) == len(lipids)
    assert np.all(coulomb[0].radii[membrane] > 0)
    charges = np.array(calculation.config.delphi_params.reference_charges)[membrane]
    assert np.count_nonzero(charges) > 10
    # The cholesterol charges in the database add up to 0.01.
    assert charges.sum() == pytest.approx(0, abs=0.02)


@pytest.mark.parametrize("state", [0, 1, 2])
def test_fixed_site_keeps_the_charges_of_its_state(coulomb, tripeptide, state):
    calculation = tripeptide(sites=["1N", "2C"], fixed_sites={"A": {"1": state}})
    assert [site.res_name for site in calculation] == ["NTR", "CTR"]
    # The background of the remaining sites includes the fixed charges.
    check_energies(calculation)
    prepared = {
        calculation._solver.atinf[i].value.decode()[:5].strip(): charge
        for i, charge in enumerate(calculation.config.delphi_params.reference_charges)
        if f"TY{state}" in calculation._solver.atinf[i].value.decode()
    }
    _, charges = read_states(calculation.config.pypka_params.sts_path, "TYR")[state]
    assert {name: prepared[name] for name in charges} == pytest.approx(charges)


def _two_chains():
    lines = KTP_PDB.read_text().splitlines()
    atoms = [line for line in lines if line.startswith("ATOM")]
    return {
        name: [
            f"{line[:21]}{name}{line[22:30]}{float(line[30:38]) + x:8.3f}{line[38:]}"
            for line in atoms
        ]
        for name, x in (("A", 0), ("B", 300))
    }


def test_multichain_fixed_sidechain(coulomb, tmp_path):
    chains = _two_chains()
    source = tmp_path / "chains.pdb"
    source.write_text("\n".join(chains["A"] + chains["B"]))
    run = Titration(
        dict(structure=str(source), ncpus=1, epsin=2, pH="7", mcsteps=100),
        sites={"A": ["1N", "2C"], "B": ["1N", "1", "2C"]},
        fixed_sites={"A": {1: 1}},
    )
    assert run.preprocessing_report["excluded"] == [(SiteID("A", 1), "fixed")]
    assert [(s.molecule.chain, s.res_name) for s in run] == [
        ("A", "NTR"),
        ("A", "CTR"),
        ("B", "NTR"),
        ("B", "TYR"),
        ("B", "CTR"),
    ]
    records = run._solver_input.decode().splitlines()[:-2]
    assert [int(line[6:11]) for line in records] == list(range(len(records)))
    assert [line[21] for line in records] == sorted(line[21] for line in records)
    assert {line[21] for line in records if "TY1" in line} == {"A"}
    check_energies(run)


def test_unselected_chain_before_fixed_sites(coulomb, tmp_path):
    source = tmp_path / "background.pdb"
    peptide = FIXTURES / "ktp/ktp_pdb_allsites_noclean/ktp_noclean.pdb"
    atoms = [
        line for line in peptide.read_text().splitlines() if line.startswith("ATOM")
    ]
    # Same number on opposite sides of the chain boundary, no TER and no final newline.
    source.write_text(
        "ATOM     44 CA   ALA B   1     120.590  22.390   8.780\n" + "\n".join(atoms)
    )
    run = Titration(
        dict(structure=str(source), clean_pdb=False, ncpus=1, epsin=2),
        sites={" ": ["1N", "2C"]},
        fixed_sites={" ": {1: 1}},
        run="preprocess",
    )
    assert run.sequence["B"] == {1: "ALA"}
    assert run._solver_input.splitlines()[0][17:22] == b"ALA B"
    assert [site.res_name for site in run] == ["NTR", "CTR"]


def test_cleaned_blank_chain_keeps_fixed_terminal_identity(coulomb):
    run = Titration(
        dict(structure=str(KTP_PDB), ncpus=1, epsin=2),
        sites={" ": ["1", "2C"]},
        fixed_sites={" ": {"1N": 1}},
        run="preprocess",
    )
    assert run.preprocessing_report["excluded"] == [
        (SiteID(" ", 1, terminal="NTR"), "fixed")
    ]
    assert [site.res_name for site in run] == ["TYR", "CTR"]
    assert b"NT1 " in run._solver_input


def test_preparation_keeps_settings_separate_from_runtime(
    coulomb, tripeptide, tmp_path
):
    run = tripeptide(box=BOX, scaleP=0.5, save_pdb="output.pdb", run="preprocess")
    settings = run.config.settings
    assert settings.pypka_params.f_in == "tripeptide.gro"
    assert settings.pypka_params.save_pdb == "output.pdb"
    assert settings.pypka_params.box == []
    assert settings.delphi_params.scaleP == 0.5
    assert settings.delphi_params.reference_charges is None
    assert run.config.pypka_params.box == [40, 40, 80]
    assert run.config.delphi_params.scaleP == 2
    assert run._solver_input == (tmp_path / "output.pdb").read_bytes()
    assert not list(tmp_path.glob("pypka-*"))


def test_chain_order_and_distant_chains_do_not_matter(coulomb, tripeptide):
    chains = _two_chains()

    def titrate(names):
        structure = Path(f"{names}.pdb")
        structure.write_text("\n".join(sum((chains[name] for name in names), [])))
        params = dict(
            structure=str(structure),
            clean_pdb=True,
            epsin=2,
            ionicstr=0.1,
            pbc_dimensions=0,
            ncpus=1,
            pH="7",
            mcsteps=100,
        )
        calculation = Titration(
            params, sites={name: ["1N", "1", "2C"] for name in names}
        )
        return {
            (site.molecule.chain, site.res_name): [
                tautomer.pKint
                for tautomer in site.getOrderedTautomersList()
                if not tautomer.isRefTautomer()
            ]
            for site in calculation
        }

    alone = {**titrate("A"), **titrate("B")}
    for names in ("AB", "BA"):
        together = titrate(names)
        assert together.keys() == alone.keys()
        for key, values in together.items():
            assert values == pytest.approx(alone[key], abs=1e-3)


def test_fixed_terminal_report_and_lookup(coulomb, tripeptide):
    run = tripeptide(sites=["1", "2C"], fixed_sites={"A": {"1N": 1}})
    report = run.preprocessing_report
    assert report["requested"] == {"A": ["1", "2C"]}
    assert report["excluded"] == [(SiteID("A", 1, terminal="NTR"), "fixed")]
    assert report["accepted"] == [SiteID("A", 1), SiteID("A", 2, terminal="CTR")]
    assert SiteID.from_site(run["A"]["CTR"]) == report["accepted"][1]
    with pytest.raises(ValueError, match="NTR"):
        run["A"]["NTR"]


def test_quiet_solver_skips_debug_serialization(coulomb, tripeptide, monkeypatch):
    def unexpected(*args, **kwargs):
        pytest.fail("Non-debug calculations should not format solver PDB records")

    monkeypatch.setattr("pypka.tautomer.new_pdb_line", unexpected)
    tripeptide()


def test_debug_does_not_change_the_result(coulomb, tripeptide, tmp_path, capsys):
    quiet = tripeptide()
    before = set(tmp_path.iterdir())
    verbose = tripeptide(debug=True)
    capsys.readouterr()
    assert pkints(verbose) == pkints(quiet)
    assert [site.pK for site in verbose] == [site.pK for site in quiet]
    assert set(tmp_path.iterdir()) != before


def test_interleaved_calculations_keep_their_configuration(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    params = {
        "structure": str(FIXTURES / "ktp/ktp_pdb_allsites_noclean/ktp_noclean.pdb"),
        "clean_pdb": False,
        "epsin": 2,
        "ncpus": 2,
        "pH": "7",
        "mcsteps": 200,
        "gsize": 41,
        "scaleM": 2,
    }
    first = Titration(params, run="preprocess")
    other = Titration(dict(params, epsin=8, pH="5"), run="preprocess")
    assert first.getParametersDict()[1]["epsin"] == 2
    first.DelPhiLaunch()
    first.calcSiteInteractionsParallel()
    first.run_mc()
    assert list(first.getTotalProtonationCurve()) == [7]
    assert other.getParametersDict()[1]["epsin"] == 8
    assert other.getSiteInteractions() == (None, None, None, None)
    assert not list(tmp_path.iterdir())


def test_workspace_preserves_inputs(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    settings = FIXTURES / "ktp/ktp_pdb_allsites/parameters.dat"
    _, _, params = read_settings(settings)
    original = (settings.parent / params["structure"]).read_bytes()
    Path("input.pdb").write_bytes(original)
    Path("TMP.pdb").write_text("keep")
    params.update(
        structure="input.pdb",
        ncpus=1,
        save_pdb="prepared.pdb",
        pdb2pqr_inputfile=str(tmp_path / "TMP.pdb"),
    )
    Titration(params, run="preprocess")
    assert Path.cwd() == tmp_path
    assert Path("input.pdb").read_bytes() == original
    assert Path("TMP.pdb").read_text() == "keep"
    assert Path("prepared.pdb").stat().st_size > 0
    assert set(tmp_path.iterdir()) == {
        tmp_path / name for name in ("input.pdb", "TMP.pdb", "prepared.pdb")
    }
    Path("alias.pdb").symlink_to("input.pdb")
    params["save_pdb"] = "alias.pdb"
    with pytest.raises(ValueError, match="overwrite input"):
        Titration(params, run="preprocess")
    assert Path("input.pdb").read_bytes() == original


def test_workspace_cleanup_after_failure(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    _, _, params = read_settings(FIXTURES / "ktp/ktp_gro/parameters.dat")
    workspaces = []

    def fail(*args):
        workspaces.append(Path.cwd())
        Path("partial.pdb").touch()
        raise RuntimeError("preprocessing failed")

    monkeypatch.setattr(Titration, "preprocessing", fail)
    with pytest.raises(RuntimeError, match="preprocessing failed"):
        Titration(params)
    assert Path.cwd() == tmp_path
    assert not workspaces[0].exists()
