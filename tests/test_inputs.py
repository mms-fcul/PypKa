import csv
import json
import os
import sys
from pathlib import Path

import pytest

from pypka.cli import CLI, check_cli_args, read_settings
from pypka.config import Config, validate_fixed_sites


def configure(**params):
    return Config({"structure": "model.pdb", "ncpus": 1, **params}, "all")


def test_validate_structure_without_solver(tmp_path, monkeypatch, capsys):
    source = Path(__file__).parent / "ktp/ktp_pdb_allsites/ktp.pdb"
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", ["pypka", "validate", str(source)])
    monkeypatch.setattr("pypka.main.create_solver", lambda *args: pytest.fail("started PB"))
    CLI()
    assert "validation passed" in capsys.readouterr().out
    assert not list(tmp_path.iterdir())
    monkeypatch.setattr(sys, "argv", ["pypka", "validate", "missing.pdb"])
    with pytest.raises(SystemExit, match="pypka validate: .*missing.pdb"):
        CLI()


@pytest.mark.parametrize("filename, text", [("bad.pdb", "ATOM      1"), ("bad.gro", "")])
def test_validate_truncated_coordinates(filename, text, tmp_path, monkeypatch):
    source = tmp_path / filename
    source.write_text(text)
    monkeypatch.setattr(sys, "argv", ["pypka", "validate", str(source)])
    with pytest.raises(SystemExit, match="pypka validate: Incomplete"):
        CLI()


def test_predict_replay_exports(tmp_path, monkeypatch):
    energies = Path(__file__).parent / "proteins/2A25_decoupledmc/energies.json"
    monkeypatch.chdir(tmp_path)
    Path("params.dat").write_text(
        f"structure = model.pdb\nsites = all\nload_mc_energies = {energies}\n"
        "mcsteps = 100\npH = 4,10\n"
    )
    monkeypatch.setattr(sys, "argv", [
        "pypka", "predict", "--settings", "params.dat", "--ph", "7", "--workers", "1",
        "--quiet", "--json", "results.json", "--csv", "sites.csv", "--manifest", "run.json",
    ])
    CLI()
    results = json.loads(Path("results.json").read_text())
    rows = list(csv.DictReader(Path("sites.csv").read_text().splitlines()))
    assert len(rows) == len(results["sites"]) > 0
    assert {float(row["ph"]) for row in rows} == {7}
    assert json.loads(Path("run.json").read_text())["settings"]["ncpus"] == 1
    with pytest.raises(SystemExit, match="Refusing to overwrite"):
        CLI()


@pytest.mark.parametrize(
    "token, expected",
    [
        (False, False),
        (True, True),
        (" NO ", False),
        ("FaLSe", False),
        ("yes", True),
        ("TRUE", True),
    ],
)
def test_boolean_flags(token, expected):
    config = configure(clean=token, pbx=token)
    assert config.pypka_params.clean_pdb is expected
    assert config.delphi_params.pbx is expected


@pytest.mark.parametrize("invalid", ["", "maybe", "flase", "0", 1, None, []])
def test_invalid_boolean_is_not_truthy(invalid):
    with pytest.raises(ValueError, match="clean_pdb"):
        configure(clean=invalid)


@pytest.mark.parametrize(
    "name, value",
    [
        ("temp", float("nan")),
        ("epsin", "inf"),
        ("ionicstr", -1),
        ("pH", "-inf,7"),
        ("pH", "nan"),
        ("pH", "8,7"),
        ("pHstep", float("inf")),
        ("pHstep", 1e-100),
        ("structure_output", "out.pdb,nan,amber"),
        ("mcsteps", 1.1),
        ("seed", 2**31),
        ("eqsteps", True),
        ("ncpus", 0),
        ("ncpus", -2),
        ("nonit", -1),
        ("gsize", 80),
        ("grid_fill", 1.2),
        ("relfac", -0.1),
        ("relpar", 3),
        ("cutoff", -2),
        ("slice", 0),
        ("box", [1, float("inf"), 1]),
        ("box", "0, 1, 1"),
        ("couple_min", -1),
    ],
)
def test_invalid_numbers(name, value):
    with pytest.raises(ValueError, match=name.split("_output")[0]):
        configure(**{name: value})


def test_legacy_ranges_and_sentinels():
    config = configure(pH="-10-25", pHstep=1, seed=-5, relfac=0, nonit=0, cutoff=-1)
    assert config.mc_params.pH_values == list(range(-10, 26))
    assert configure(pH="1e-2").mc_params.pH_values == [0.01]


@pytest.mark.parametrize(
    "params",
    [
        dict(clean=True, clean_pdb=False),
        dict(pH="7", pHmax=9),
        dict(load_mc_energies="a.json", load_mc_energies_dict={}),
        dict(structure_output="a.pdb,7,amber", f_structure_out="b.pdb"),
    ],
)
def test_conflicts(params):
    with pytest.raises(ValueError, match="Conflicting|Cannot combine"):
        configure(**params)


def test_output_aliases(tmp_path):
    target = tmp_path / "output.pdb"
    alias = tmp_path / "alias.pdb"
    alias.symlink_to(target)
    with pytest.raises(ValueError, match="overwrite output"):
        configure(save_pdb=target, structure_output=(alias.as_posix(), 7, "amber"))
    alias.unlink()
    target.write_text("keep")
    os.link(target, alias)
    with pytest.raises(ValueError, match="overwrite input"):
        configure(structure=target, output=alias)
    assert target.read_text() == "keep"


def test_strict_is_optional(tmp_path, monkeypatch, caplog):
    configure(typo=3)
    assert "typo is not a valid parameter" in caplog.text
    settings = tmp_path / "parameters.dat"
    settings.write_text("sites = all\ntypo = 3\n")
    monkeypatch.setattr(sys, "argv", ["pypka", "--strict", str(settings)])
    _, _, params, _ = check_cli_args()
    with pytest.raises(ValueError, match="typo"):
        configure(**params)
    with pytest.raises(ValueError, match="sites_typo"):
        configure(strict="yes", sites_typo="all")


@pytest.mark.parametrize(
    "line",
    [
        "sites_A = 5",
        "sites = 5",
        "sites_B = all",
        "sites_B = 3, 03",
        "sites_B = 2, ",
        "sites_B = 1, all",
        "output = a\noutput = b",
        "lipid_definition = ABC",
        "lipid_definition = A:B\nlipid_definition = A:C",
        "fixed_sites_A = {1: 3}",
        "fixed_sites_A = {2: 1, '2': 4}",
        "fixed_sites_A = {'2N': 4}",
        "fixed_sites_A = {2: -1}",
        "fixed_sites_A = {2: True}",
        "fixed_sites_A = {2: 1 + 1}",
        "fixed_sites_A = [2, 3]",
        "fixed_sites_A = dict()",
    ],
)
def test_invalid_cli_settings(tmp_path, line):
    settings = tmp_path / "settings.dat"
    settings.write_text(f"sites_A = 1\n{line}\n")
    with pytest.raises(ValueError):
        read_settings(settings)


def test_fixed_sites_and_lipids(tmp_path):
    settings = tmp_path / "settings.dat"
    settings.write_text(
        "sites = 1N, 3\nfixed_sites = {1: 2, '4C': 4,}\n"
        "lipid_definition = A: B\nlipid_definition = C:D\n"
    )
    sites, fixed, params = read_settings(settings)
    assert sites == {" ": ["1N", "3"]}
    assert fixed == {" ": {1: 2, "4C": 4}}
    assert params["lipid_definition"] == {"A": "B", "C": "D"}
    fixture = Path(__file__).parent / "cphmd/parameters.dat"
    sites, fixed, params = read_settings(fixture)
    assert fixed["A"]["306C"] == 4
    assert Config(params, sites).pypka_params.CpHMD_mode is True


def test_api_fixed_sites():
    states = {"A": {"2": 0, "2N": 1}}
    assert validate_fixed_sites(states, {"A": [3]}) == {"A": {2: 0, "2N": 1}}
    assert "2" in states["A"]
    with pytest.raises(ValueError, match="fixed_sites"):
        validate_fixed_sites(states, {"A": [2]})
    with pytest.raises(ValueError, match="fixed_sites"):
        validate_fixed_sites({"A": {2: False}}, {"A": [3]})
