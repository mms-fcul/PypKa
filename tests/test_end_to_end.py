import importlib.util
import re
import shutil
import subprocess
import sys
from multiprocessing import get_all_start_methods, get_context
from pathlib import Path

import pytest

from pypka import Titration
from pypka.cli import read_settings
from tests.reference import pkints

FIXTURES = Path(__file__).resolve().parent
ncpus = 4


# Reference values are stored with full precision, but the underlying
# Poisson-Boltzmann/Monte Carlo pipeline is only reproducible up to a few
# decimal places across dependency and platform updates, so numbers are
# compared with a tolerance instead of as exact strings.
NUMERIC_TOLERANCE = 1e-3


def check_output(actual, reference):
    rows = actual.read_text().splitlines()
    expected = reference.read_text().splitlines()
    assert len(rows) == len(expected)
    for row, target in zip(rows, expected):
        fields = row.split()
        wanted = target.split()
        if not wanted or "None" in wanted or "None" in fields:
            assert fields == wanted
            continue
        index = 3 if target.startswith("Predicted Isoelectric Point:") else 2
        assert fields[:index] == wanted[:index]
        assert fields[index + 1 :] == wanted[index + 1 :]
        assert float(fields[index]) == pytest.approx(
            float(wanted[index]), abs=NUMERIC_TOLERANCE, rel=0
        ), row


def check_cli_case(case, tmp_path):
    reference = FIXTURES / case
    settings = reference / "parameters.dat"
    _, _, params = read_settings(settings)
    shutil.copy(reference / params["structure"], tmp_path)
    # The CLI and API reference outputs were generated with fixed-length chains.
    (tmp_path / settings.name).write_text(
        re.sub(r"(?m)^ncpus\s*=.*$", f"ncpus = {ncpus}", settings.read_text())
        + "\nmc_convergence = disabled\n"
    )
    subprocess.run(
        [sys.executable, "-m", "pypka", settings.name], cwd=tmp_path, check=True
    )
    check_output(tmp_path / "pKas.out", reference / "pKas.out")
    if "structure_output" in params:
        filename = params["structure_output"].split(",")[0]
        assert (tmp_path / filename).read_bytes() == (reference / filename).read_bytes()


def test_pka_reference_comparison(tmp_path):
    reference = tmp_path / "expected"
    actual = tmp_path / "actual"
    reference.write_text("118 CYS 10.440724 A\n")
    actual.write_text("118 CYS 10.44081 A\n")
    check_output(actual, reference)
    for row in ("118 CYS 10.448529 A", "118 CYS 10.440724 B", "118 CYS None A"):
        actual.write_text(row + "\n")
        with pytest.raises(AssertionError):
            check_output(actual, reference)


@pytest.mark.parametrize("case", ["ktp/ktp_pdb_allsites", "proteins/5J6W"])
def test_cli(case, tmp_path):
    check_cli_case(case, tmp_path)


def test_periodic_translation_with_delphi(tripeptide):
    # On invalid geometries DelPhi ends its process with status 0, which in this
    # process would end pytest as if it had succeeded. In a worker it is an error.
    options = dict(box=(4, 4, 8), run="PB", gsize=41, scaleM=2, ncpus=2)
    centered = pkints(tripeptide(**options))
    moved = pkints(tripeptide(shift=(3.0, 2.2, 0), **options))
    assert moved == pytest.approx(centered, abs=NUMERIC_TOLERANCE)


PARALLEL_PARAMS = {
    "structure": str(FIXTURES / "ktp/ktp_pdb_allsites_noclean/ktp_noclean.pdb"),
    "clean_pdb": False,
    "epsin": 2,
    "ncpus": 1,
    "pH": "3,10",
    "pHstep": 1,
    "mcsteps": 2000,
    "eqsteps": 50,
    "gsize": 41,
    "scaleM": 2,
}


@pytest.fixture(scope="module")
def serial():
    return Titration(PARALLEL_PARAMS)


def test_interactions_average_both_directions(serial):
    sites, _, _, interactions = serial.getSiteInteractions()
    for i, site in enumerate(sites):
        for other in sites[i + 1 :]:
            directed = {
                (a, b): energy
                for a, b, energy, _ in site.calc_interaction_between(other)
            }
            for (a, b), energy in directed.items():
                assert interactions[a][b] == (energy + directed[b, a]) / 2


@pytest.mark.parametrize(
    "method", [m for m in ("spawn", "forkserver") if m in get_all_start_methods()]
)
def test_parallel_matches_serial(method, serial, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    parallel = Titration(dict(PARALLEL_PARAMS, ncpus=2), mp_context=get_context(method))
    assert parallel.getSiteInteractions()[1:] == serial.getSiteInteractions()[1:]
    assert [site.pK for site in parallel] == [site.pK for site in serial]
    assert [site.getTitrationCurve() for site in parallel] == [
        site.getTitrationCurve() for site in serial
    ]
    assert [site.getFinalState(7) for site in parallel] == [
        site.getFinalState(7) for site in serial
    ]
    assert not list(tmp_path.iterdir())


@pytest.mark.skipif(
    importlib.util.find_spec("nextgenpb_lite") is None,
    reason="nextgenpb_lite is not installed",
)
def test_ngpb_lite_ktp_gro_matches_delphi4py(tmp_path):
    reference = FIXTURES / "ktp/ktp_gro"
    settings = reference / "parameters.dat"
    _, _, params = read_settings(settings)
    shutil.copy(reference / params["structure"], tmp_path)
    # The solvers are not expected to give identical results, only equivalent
    # ones.
    (tmp_path / settings.name).write_text(
        re.sub(r"(?m)^ncpus\s*=.*$", f"ncpus = {ncpus}", settings.read_text())
        + "\nmc_convergence = disabled\npb_solver = ngpb_lite\n"
    )
    subprocess.run(
        [sys.executable, "-m", "pypka", settings.name], cwd=tmp_path, check=True
    )

    def read(path):
        return {line.split()[1]: float(line.split()[2]) for line in path.open()}

    assert read(tmp_path / "pKas.out") == pytest.approx(
        read(reference / "pKas.out"), abs=0.15
    )
