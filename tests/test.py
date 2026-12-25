import importlib.util
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from multiprocessing import get_all_start_methods, get_context
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from pypka import Titration
from pypka.cli import read_settings
from pypka.config import MCConfig, PypKaConfig
from pypka.mc.mc import interaction_rows, prepare_mc, sample_chunks, sample_mc
from pypka.mc.run_mc import MonteCarlo
from pypka.titsite import Titsite

FIXTURES = Path(__file__).resolve().parent
ncpus = 4

# Reference values are stored with full precision, but the underlying
# Poisson-Boltzmann/Monte Carlo pipeline is only reproducible up to a few
# decimal places across dependency and platform updates, so numbers are
# compared with a tolerance instead of as exact strings.
NUMERIC_TOLERANCE = 1e-3


def check_api_result(calculation, expected):
    sites = list(calculation)
    assert len(sites) == len(expected)
    for site, (name, number, pka, state, probability) in zip(sites, expected):
        assert (site.res_name, site.res_number) == (name, number)
        assert site.pK == pytest.approx(pka, abs=NUMERIC_TOLERANCE)
        label, value = site.getProtState(7)
        assert label == state
        assert value == pytest.approx(probability, abs=NUMERIC_TOLERANCE)


def check_single_ph(calculation, expected, pH):
    sites = list(calculation)
    assert len(sites) == len(expected)
    for site, (name, number, tautomer, probabilities, final, mean) in zip(
        sites, expected
    ):
        assert (site.res_name, site.res_number) == (name, number)
        assert site.pK is None
        assert site.getProtState(pH) == ("undefined", "pk Not In Range")
        index, values = site.getMostProbTaut(pH)
        assert index == tautomer
        assert values == pytest.approx(probabilities, abs=NUMERIC_TOLERANCE)
        assert site.getFinalState(pH) == final
        assert site.getTitrationCurve() == pytest.approx(
            {pH: mean}, abs=NUMERIC_TOLERANCE
        )


CLI_CASES = [
    "ktp/ktp_gro",
    "ktp/ktp_pdb_allsites",
    "ktp/ktp_pdb_allsites_noclean",
    "ktp/ktp_pdb_onlytermini",
    "ktp/ktp_pdb_onlytermini_noclean",
    "lyso/lyso_gro",
    "lyso/lyso_pdb_sites",
    "lyso/lyso_pdb_sites_noclean",
    "lyso/lyso_pdb_all",
    "lyso/lyso_pdb_all_noclean",
    "lyso/lyso_multichain_all",
    "lyso/lyso_multichain_sites",
    "pHLIP/pHLIP_gro",
    "pHLIP/pHLIP_pdb_all",
    "nucleic_acids/nucleosome",
    "nucleic_acids/crispr",
    "isoletric_point/P00698",
    "isoletric_point/P00921",
    "proteins/2A25",
    "proteins/4A60",
    "proteins/4ZKS",
    "proteins/5J6W",
    "proteins/1S5M",
    "proteins/4NU1",
]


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


@pytest.mark.parametrize("case", CLI_CASES)
def test_cli(case, tmp_path):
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


class TestPKADR:
    benchmark = FIXTURES.parent / "benchmarks" / "pkad-r"

    @pytest.mark.parametrize(
        "script, expected",
        [("benchmark.py", "metrics.csv"), ("shift_metrics.py", "shift_metrics.csv")],
    )
    def test_frozen_scores(self, script, expected):
        output = subprocess.check_output([sys.executable, str(self.benchmark / script)])
        assert output == (self.benchmark / expected).read_bytes()

    def test_shift_boundaries_and_missing_predictions(self, monkeypatch):
        monkeypatch.syspath_prepend(str(self.benchmark))
        from shift_metrics import profile

        rows = [
            {"experiment": "6.54", "null": "6.54", "partial": "7.54"},
            {"experiment": "5.54", "null": "6.54", "partial": ""},
            {"experiment": "8.54", "null": "6.54", "partial": ""},
        ]
        perfect = profile("smoke", "unflagged", rows, "experiment")
        assert perfect["small_n"] == perfect["medium_n"] == perfect["large_n"] == 1
        assert float(perfect["shift_skill_pct"]) == 100
        assert float(perfect["shift_response"]) == 1

        null = profile("smoke", "unflagged", rows, "null")
        assert float(null["shift_skill_pct"]) == float(null["shift_response"]) == 0

        partial = profile("smoke", "unflagged", rows, "partial")
        assert partial["n"] == 1
        assert float(partial["rmse"]) == 1
        assert partial["shift_skill_pct"] == partial["shift_response"] == ""


def test_decimal_grid():
    params = MCConfig()
    params["pHstep"] = 0.2
    params.set_pH_values({"pH": "-5,15"})
    assert len(params.pH_values) == 101
    assert params.pH_values[-1] == 15
    params.set_pH_values({"pH": "0,0.35"})
    assert params.pH_values == [0, 0.2, 0.4]


def test_structure_pH_interpolation():
    params = MCConfig()
    params.set_pH_values({"pH": "7,7.25"})
    config = PypKaConfig("all")
    config["structure_output"] = "model.pdb, 7.1, amber"
    config.set_structure_output(params.pH_values)
    site = Titsite(1, SimpleNamespace(chain="A", icodes={}))
    mc = MonteCarlo.__new__(MonteCarlo)
    mc.config = SimpleNamespace(mc_params=params)
    mc.sites = [site]
    mc.nsites = 1
    mc.pH_values = params.pH_values
    mc.steps = [60000, 105000, 200000]
    mc.avgs_all = np.array([[0.6], [0.4], [0.2]]) * np.array(mc.steps)[:, None]
    mc.get_pkas()
    assert site.pK == pytest.approx(7.05)


def test_saved_mc_sweep_prepares_once(tmp_path, monkeypatch):
    import pypka.concurrency as concurrency

    monkeypatch.chdir(tmp_path)
    prepared_inputs = []

    def record_preparation(**kwargs):
        prepared = prepare_mc(**kwargs)
        prepared_inputs.append(prepared)
        return prepared

    monkeypatch.setattr(concurrency, "prepare_mc", record_preparation)
    folder = FIXTURES / "proteins/2A25_decoupledmc"
    _, _, params = read_settings(folder / "parameters.dat")
    params.update(
        structure=str(folder / params["structure"]),
        load_mc_energies=str(folder / "energies.json"),
        ncpus=2,
        pH="6,7",
        mcsteps=500,
        eqsteps=50,
    )
    calculation = Titration(params)
    assert list(calculation.getTotalProtonationCurve()) == [6, 6.25, 6.5, 6.75, 7]
    assert len(prepared_inputs) == 1
    assert set(calculation.mc_steps_by_ph.values()) == {500}
    assert all(not array.flags.writeable for array in prepared_inputs[0])


@pytest.mark.parametrize(
    "mode, expected_steps",
    [
        ("conservative", [145000, 140000, 160000]),
        (None, [100000, 95000, 95000]),
        ("balanced", [100000, 95000, 95000]),
        ("fast", [70000, 65000, 75000]),
    ],
)
def test_adaptive_mc_matches_calibration(mode, expected_steps, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    folder = FIXTURES / "proteins/2A25_decoupledmc"
    settings = (folder / "parameters.dat").read_text()
    if mode is not None:
        settings += f"\nmc_convergence = {mode}\n"
    Path("settings.dat").write_text(settings)
    _, _, params = read_settings("settings.dat")
    params.update(
        structure=str(folder / params["structure"]),
        load_mc_energies=str(folder / "energies.json"),
        ncpus=2,
        pH="6.75,7.25",
    )
    calculation = Titration(params)
    # Independent full-length calibration replay, seed 1234567.
    assert calculation.mc_steps_by_ph == dict(zip([6.75, 7, 7.25], expected_steps))
    fixed = Titration(
        dict(
            params,
            ncpus=1,
            pH="7",
            mc_convergence="disabled",
            mcsteps=expected_steps[1],
        )
    )
    assert (
        calculation.getTotalProtonationCurve()[7] == fixed.getTotalProtonationCurve()[7]
    )
    for site, reference in zip(calculation, fixed):
        assert site.states_prob[7] == reference.states_prob[7]
        assert site.getTitrationCurve()[7] == reference.getTitrationCurve()[7]
        assert site.getFinalState(7) == reference.getFinalState(7)


def test_mc_convergence_limits_and_validation():
    from pypka.concurrency import run_mc

    params = MCConfig()
    with pytest.raises(ValueError, match="mc_convergence"):
        params["mc_convergence"] = "unknown"
    params["mc_convergence"] = 0.004
    params.pH_values = [0]
    config = SimpleNamespace(mc_params=params, pypka_params=SimpleNamespace(ncpus=1))
    energies = dict(
        npossible_states=[1],
        possible_states_g=[[0]],
        possible_states_occ=[[1]],
        interactions=[[0]],
        interactions_look=[[0]],
    )
    for limit, expected in [(59001, 59001), (100000, 60000)]:
        params.mcsteps = limit
        results, _ = run_mc(config, energies)
        assert results[0][1][0, 0] == expected
    params["mc_convergence"] = "disabled"
    results, _ = run_mc(config, energies)
    assert results[0][1][0, 0] == 100000


def test_prepared_mc_is_reusable():
    matrix = np.zeros((5, 5))
    matrix[1, 4] = matrix[4, 1] = -5
    args = (
        [2, 3],
        [[1, 0, None], [2, 1, 0]],
        [[1, 0, -500], [1, 1, 0]],
        matrix,
        [[0, 1, -500], [2, 3, 4]],
    )
    prepared = prepare_mc(*args, couple_min=2)
    assert list(zip(prepared.pair1, prepared.pair2)) == [(0, 1)]
    assert prepare_mc(*args, couple_min=3).pair1.size == 0
    first = sample_mc(prepared, 200, 10, 123, 0)
    snapshots = list(sample_chunks(prepared, 200, 10, 123, 0, 77, snapshots=True))
    assert len(snapshots) == 3
    for steps, snapshot in zip((77, 154, 200), snapshots):
        reference = sample_mc(prepared, steps, 10, 123, 0)
        for observed, expected in zip(snapshot, reference):
            np.testing.assert_array_equal(observed, expected)
    other = sample_mc(prepared, 200, 10, 123, 10)
    repeated = sample_mc(prepared, 200, 10, 123, 0)
    assert not np.array_equal(first[0], other[0])
    for before, after in zip(first, repeated):
        np.testing.assert_array_equal(before, after)
        assert not np.shares_memory(before, after)
    np.testing.assert_array_equal(first[1].sum(axis=1), [200, 200])
    # Counts from the original libc srand48/drand48 sampler, including pair moves.
    expected = {
        123: [[240, 1760, 0], [72, 183, 1745]],
        -1: [[304, 1696, 0], [95, 215, 1690]],
        0: [[267, 1733, 0], [78, 198, 1724]],
    }
    seeds = list(expected) * 4
    with ThreadPoolExecutor(max_workers=4) as pool:
        runs = pool.map(lambda seed: sample_mc(prepared, 2000, 100, seed, -1), seeds)
        for seed, (_, counts, _) in zip(seeds, runs):
            np.testing.assert_array_equal(counts, expected[seed])
    with pytest.raises(ValueError, match="invalid state index"):
        prepare_mc(*args[:4], [[0, -500, -500], [2, 3, 4]], couple_min=2)


def test_uneven_mc_sweep_preserves_coupled_trajectories():
    from pypka.concurrency import run_mc

    matrix = np.zeros((7, 7))
    matrix[2, 1] = matrix[1, 2] = -3
    matrix[0, 3] = matrix[3, 0] = 1.5
    matrix[5, 4] = matrix[4, 5] = -1.6
    matrix[3, 6] = matrix[6, 3] = 2.1
    energies = dict(
        npossible_states=[2, 3, 2],
        possible_states_g=[[1, 0, None], [2, 1, 0], [2, 0, None]],
        possible_states_occ=[[1, 0, -500], [1, 1, 0], [1, 0, -500]],
        interactions=matrix,
        interactions_look=[[2, 0, -500], [1, 5, 3], [6, 4, -500]],
    )
    params = SimpleNamespace(
        pH_values=[-1, 0, 1],
        mcsteps=17003,
        eqsteps=77,
        seed=-5,
        couple_min=1,
        mc_target=None,
    )
    config = SimpleNamespace(mc_params=params, pypka_params=SimpleNamespace(ncpus=2))
    runs, coupled = run_mc(config, energies)
    assert list(coupled) == [(0, 1)]
    # Unsliced reference with non-contiguous state indices and a partial last slice.
    np.testing.assert_array_equal(
        [avg for avg, _, _ in runs],
        [[15746, 16745, 7689], [8345, 14714, 845], [1903, 7743, 41]],
    )
    np.testing.assert_array_equal(
        [states for _, _, states in runs], [[0, 1, 0], [1, 1, 1], [1, 0, 1]]
    )
    np.testing.assert_array_equal(
        [counts[1] for _, counts, _ in runs],
        [[11501, 5244, 258], [4864, 9850, 2289], [885, 6858, 9260]],
    )


def test_threaded_interactions_preserve_row_order():
    import pypka.concurrency as concurrency

    rng = np.random.default_rng(42)
    signs = rng.choice([-1, 1], size=500).astype(np.intc)
    blocks = [(s, rng.random((4, 9)), rng.random((500, 9))) for s in signs[::4]]
    config = SimpleNamespace(pypka_params=SimpleNamespace(ncpus=4, temp=300))
    rows = concurrency._interaction_rows(config, signs, blocks)
    assert len(rows) == len(blocks)
    k = concurrency.KBOLTZ
    for row, (sign, q, phi) in zip(rows, blocks):
        values = np.cumsum(q[:, None, :] * phi, axis=2)[:, :, -1]
        expected = sign * signs * np.abs(values * k * 300) / (k * 300)
        np.testing.assert_array_equal(row, expected)
    with pytest.raises(ValueError, match="atom and target"):
        interaction_rows(signs, k, 300, 1, q, phi[:-1])


@pytest.mark.parametrize(
    "method", [m for m in ("spawn", "forkserver") if m in get_all_start_methods()]
)
def test_parallel_matches_serial(method, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    params = {
        "structure": str(FIXTURES / "ktp/ktp_pdb_allsites_noclean/ktp_noclean.pdb"),
        "clean_pdb": False,
        "epsin": 2,
        "ncpus": 1,
        "pH": "3,10",
        "pHstep": 1,
        "mcsteps": 2000,
        "eqsteps": 50,
    }
    serial = Titration(params)
    sites, _, _, interactions = serial.getSiteInteractions()
    for i, site in enumerate(sites):
        for other in sites[i + 1 :]:
            directed = {
                (a, b): energy
                for a, b, energy, _ in site.calc_interaction_between(other)
            }
            for (a, b), energy in directed.items():
                assert interactions[a][b] == (energy + directed[b, a]) / 2
    parallel = Titration(dict(params, ncpus=2), mp_context=get_context(method))
    assert parallel.getSiteInteractions()[1:] == serial.getSiteInteractions()[1:]
    assert [site.pK for site in parallel] == [site.pK for site in serial]
    assert [site.getTitrationCurve() for site in parallel] == [
        site.getTitrationCurve() for site in serial
    ]
    assert [site.getFinalState(7) for site in parallel] == [
        site.getFinalState(7) for site in serial
    ]
    assert not list(tmp_path.iterdir())


def test_interleaved_calculations_keep_their_configuration(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    params = {
        "structure": str(FIXTURES / "ktp/ktp_pdb_allsites_noclean/ktp_noclean.pdb"),
        "clean_pdb": False,
        "epsin": 2,
        "ncpus": 2,
        "pH": "7",
        "mcsteps": 2000,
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


@pytest.fixture
def delphi_backend():
    from pypka.config import DelPhiConfig
    from pypka.pb_backends.delphi import DelPhiBackend

    config = SimpleNamespace(delphi_params=DelPhiConfig(), debug=False)
    return DelPhiBackend(config)


@pytest.mark.parametrize(
    "reach, scales",
    [
        (36.0, (1, 4)),
        (36.1, (0.5, 1, 4)),
        (72.0, (0.5, 1, 4)),
        (100.0, (0.36, 1, 4)),
    ],
)
def test_site_centered_grids(monkeypatch, tmp_path, delphi_backend, reach, scales):
    from delphi4py import DelPhi4py

    monkeypatch.chdir(tmp_path)

    def read_files(molecule):
        molecule.p_atpos[0][1] = 10 - reach + 1.5
        molecule.p_rad3[0] = 1.5
        Path(molecule.outputfile).touch()

    calls = []

    def record_stage(molecule, **kwargs):
        calls.append(kwargs)
        warning = "WARNING: part of system outside the box!"
        Path(kwargs["outputfile"]).write_text(warning if len(calls) > 1 else "")
        molecule.p_sitpot_list = [0.0]

    monkeypatch.setattr(DelPhi4py, "readFiles", read_files)
    monkeypatch.setattr(DelPhi4py, "runDelPhi", record_stage)
    Path("input.pdb").write_text("ATOM  1\n")
    molecule = delphi_backend.create_molecule("crg", "siz", "input.pdb", "LOG_read")
    delphi_backend.adapt_grid(molecule, [[0, 0, 0], [0, 10, 0]])
    delphi_backend.solve_titrating_molecule(molecule, [0, 0, 0], "site", "LOG_site")

    params = delphi_backend.config.delphi_params
    assert molecule.igrid == params["gsize"] == 81
    scales = pytest.approx(scales)
    assert params.focusing_scales == scales
    assert [c["scale"] for c in calls] == scales
    used = params.focusing_scales
    assert [c["scale_prefocus"] for c in calls] == [used[0], *used[:-1]]
    assert [c["ibctyp"] for c in calls] == [4] + [3] * (len(used) - 1)
    assert [c["out_phi"] for c in calls] == [True] * (len(used) - 1) + [False]
    assert not list(tmp_path.glob("LOG*"))


def test_nlit_fine_only_applies_to_the_finest_runs(tmp_path, delphi_backend):
    from unittest.mock import Mock

    params = delphi_backend.config.delphi_params
    assert params["nlit"] == params["nlit_fine"] == 500
    params["nlit"] = 300
    params["nlit_fine"] = 700
    logfile = str(tmp_path / "LOG_site")

    for scales, expected in (((1, 4), [300, 700]), ((0.5, 1, 4), [300, 300, 700])):
        params.focusing_scales = scales
        for suffix in ("", "_intermediate", "_focusing"):
            Path(logfile + suffix).touch()
        molecule = Mock()
        delphi_backend.solve_titrating_molecule(molecule, [0, 0, 0], "site", logfile)
        stages = molecule.runFocusing.call_args.kwargs["params"]
        assert [stage["nlit"] for stage in stages] == expected

    molecule = Mock()
    (tmp_path / "LOG_model").touch()
    delphi_backend.solve_model_compound(
        molecule, [0, 0, 0], "model", str(tmp_path / "LOG_model")
    )
    assert molecule.runDelPhi.call_args.kwargs["nlit"] == 700


def test_outer_grid_clipping_is_not_ignored(tmp_path, delphi_backend):
    from unittest.mock import Mock

    delphi_backend.config.delphi_params.focusing_scales = (0.5, 1, 4)
    logfile = tmp_path / "LOG_site"
    logfile.write_text("WARNING: part of system outside the box!")
    with pytest.raises(Exception, match="part of system outside the box"):
        delphi_backend.solve_titrating_molecule(Mock(), [0, 0, 0], "site", str(logfile))


@pytest.mark.parametrize(
    "option, value",
    [("pbc_dim", 2), ("truncated_grid", True), ("adaptive_focusing", False)],
)
def test_fixed_grids(delphi_backend, option, value):
    params = delphi_backend.config.delphi_params
    params[option] = value
    molecule = SimpleNamespace(igrid=81)
    delphi_backend.adapt_grid(molecule, [[0, 0, 0]])
    assert params.focusing_scales is None
    assert molecule.igrid == params["gsize"] == 81


def test_grid_fill_and_limit(delphi_backend):
    params = delphi_backend.config.delphi_params
    molecule = SimpleNamespace(igrid=81, p_atpos=[[0, 0, 80]], p_rad3=[0])
    params["grid_fill"] = 0.8
    params["scaleP"] = 0.5
    delphi_backend.adapt_grid(molecule, [[0, 0, 0]])
    assert molecule.igrid == params["gsize"] == 81
    assert params.focusing_scales == pytest.approx((0.4, 0.5, 4))
    params["grid_fill"] = 0.1
    with pytest.raises(ValueError, match="gsize >= 161"):
        delphi_backend.adapt_grid(molecule, [[0, 0, 0]])
    molecule.igrid = 161
    delphi_backend.adapt_grid(molecule, [[0, 0, 0]])
    assert params.focusing_scales == pytest.approx((0.1, 0.5, 4))


def test_ngpb_lite_rejects_periodic_boundaries():
    from pypka.config import DelPhiConfig

    params = DelPhiConfig()
    params["pb_solver"] = "ngpb_lite"
    params["pbc_dim"] = 2
    with pytest.raises(ValueError, match="periodic"):
        params.check_solver_support()


def test_ngpb_lite_local_box_too_small_is_an_error():
    from ctypes import c_double

    from pypka.config import DelPhiConfig
    from pypka.pb_backends.ngpb import NGPBBackend, NGPBMolecule

    molecule = NGPBMolecule.__new__(NGPBMolecule)
    molecule.float_type = c_double
    molecule.natoms = 2
    molecule.reset_data()
    for i, x in enumerate((0.0, 100.0)):
        molecule.p_atpos[i][0] = x
        molecule.p_rad3[i] = 1.5

    params = DelPhiConfig()
    params["scaleM"] = 4.0
    backend = NGPBBackend.__new__(NGPBBackend)
    backend.config = SimpleNamespace(delphi_params=params)

    # the outer box is 2^12 spacings wide and can be halved 5 times only,
    # so the local box needs at least 2^7 spacings
    params["gsize"] = 127
    with pytest.raises(ValueError, match="gsize >= 129"):
        backend.check_local_box(molecule)

    params["gsize"] = 129
    backend.check_local_box(molecule)


def test_ngpb_lite_degenerate_mesh_is_an_error(tmp_path, monkeypatch):
    from ctypes import c_double

    from pypka.pb_backends.ngpb import NGPBBackend, NGPBMolecule

    monkeypatch.chdir(tmp_path)
    molecule = NGPBMolecule.__new__(NGPBMolecule)
    molecule.float_type = c_double
    molecule.natoms = 0
    molecule.reset_data()

    backend = NGPBBackend.__new__(NGPBBackend)
    backend.config = SimpleNamespace(debug=False)
    backend.get_options = lambda acent, pqr_name: None
    backend.ngpb = SimpleNamespace(
        run=lambda **kwargs: SimpleNamespace(
            returncode=0, polarization_energy=0.0, num_quadrants=1
        )
    )

    with pytest.raises(Exception, match="degenerate mesh"):
        backend.solve(molecule, (0.0, 0.0, 0.0), "x.prm", "LOG_x")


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


class TestAPI(object):
    @pytest.mark.parametrize("value", ["8,2", "7,8,9"])
    def test_invalid_ph_range(self, value):
        with pytest.raises(ValueError, match="pH can be a single value or a range"):
            MCConfig().set_pH_values({"pH": value})

    @pytest.fixture(autouse=True)
    def isolated_directory(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)

    def test_api_ktp_gro(self):
        results = [
            ("NTR", 5001, 7.932515230635335, "undefined", 0.8954064318344567),
            ("TYR", 1, 9.884779718110096, "protonated", 0.9986978698182121),
            ("CTR", 5002, 2.8373655675051106, "deprotonated", 6.875997409570579e-05),
        ]
        parameters = {
            "structure": str(FIXTURES / "ktp/ktp_gro/ktp.gro"),
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "temp": 310,
            "grid_fill": 0.8,
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "pH": "-5,15",
            "pHstep": 0.2,
            "logfile": "LOGFILE",
            "scaleM": 4,
            "scaleP": 1,
            "gsize": 81,
            "convergence": 0.01,
            "nlit": 500,
            "cutoff": -1,
            "relfac": 0.0,
            "output": "pKas.out",
            "clean_pdb": False,
        }
        sites = {"A": ("1N", "1", "2C")}
        pKa = Titration(parameters, sites=sites)
        check_api_result(pKa, results)

    def test_api_ktp_pdb_allsites_clean(self):
        results = [
            ("NTR", 5001, 7.933422352784083, "undefined", 0.8959021976401332),
            ("TYR", 1, 9.78407854584052, "protonated", 0.9983475157921265),
            ("CTR", 5002, 3.010253456221198, "deprotonated", 0.00010237855405755827),
        ]
        parameters = {
            "structure": str(FIXTURES / "ktp/ktp_pdb_allsites/ktp.pdb"),
            "clean_pdb": "yes",
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "temp": 310,
            "grid_fill": 0.8,
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "pH": "0,15",
            "pHstep": 0.2,
            "logfile": "LOGFILE",
            "scaleM": 4,
            "scaleP": 1,
            "gsize": 81,
            "convergence": 0.01,
            "nlit": 300,
            "cutoff": -1,
            "relfac": 0.0,
            "output": "pKas.out",
            "clean_pdb": True,
            "remove_hs": False,
        }
        sites = "all"
        pKa = Titration(parameters, sites=sites)
        check_api_result(pKa, results)

    def test_api_ktp_pdb_allsites_noclean(self):
        results = [
            ("NTR", 5001, 7.932515230635335, "undefined", 0.8954064318344567),
            ("TYR", 1, 9.884779718110096, "protonated", 0.9986978698182121),
            ("CTR", 5002, 2.8373655675051106, "deprotonated", 6.875997409570579e-05),
        ]
        parameters = {
            "structure": str(
                FIXTURES / "ktp/ktp_pdb_allsites_noclean/ktp_noclean.pdb"
            ),  # MANDATORY
            "clean_pdb": "no",
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "temp": 310,
            "grid_fill": 0.8,
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "pH": "-5,15",
            "pHstep": 0.2,
            "logfile": "LOGFILE",
            "scaleM": 4,
            "scaleP": 1,
            "gsize": 81,
            "convergence": 0.01,
            "nlit": 500,
            "cutoff": -1,
            "relfac": 0.0,
            "output": "pKas.out",
            "clean_pdb": False,
        }
        sites = "all"
        pKa = Titration(parameters, sites=sites)
        check_api_result(pKa, results)

    def test_api_ktp_pdb_onlytermini(self):
        results = [
            ("NTR", 5001, 7.929893672651211, "undefined", 0.8950914882162796),
            ("CTR", 5002, 3.0073796144818266, "deprotonated", 0.00010170339324314826),
        ]
        parameters = {
            "structure": str(FIXTURES / "ktp/ktp_pdb_onlytermini/ktp.pdb"),  # MANDATORY
            "clean_pdb": "yes",
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "temp": 310,
            "grid_fill": 0.8,
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "pH": "0,15",
            "pHstep": 0.25,
            "logfile": "LOGFILE",
            "scaleM": 4,
            "scaleP": 1,
            "gsize": 81,
            "convergence": 0.01,
            "nlit": 300,
            "cutoff": -1,
            "relfac": 0.0,
            "output": "pKas.out",
            "clean_pdb": True,
            "remove_hs": False,
        }
        sites = {" ": ("1N", "2C")}
        pKa = Titration(parameters, sites=sites)
        check_api_result(pKa, results)

    def test_api_ktp_pdb_onlytermini_noclean(self):
        results = [
            ("NTR", 5001, 8.199054937290231, "protonated", 0.9405274528487423),
            ("CTR", 5002, 3.099830508474576, "deprotonated", 0.00012582758427877238),
        ]
        parameters = {
            "structure": str(
                FIXTURES / "ktp/ktp_pdb_onlytermini_noclean/ktp_noclean.pdb"
            ),  # MANDATORY
            "clean_pdb": "no",
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "temp": 310,
            "grid_fill": 0.8,
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "pH": "0,15",
            "pHstep": 0.25,
            "logfile": "LOGFILE",
            "scaleM": 4,
            "scaleP": 1,
            "gsize": 81,
            "convergence": 0.01,
            "nlit": 300,
            "cutoff": -1,
            "relfac": 0.0,
            "output": "pKas.out",
            "clean_pdb": False,
        }
        sites = {" ": ("1N", "2C")}
        pKa = Titration(parameters, sites=sites)

        check_api_result(pKa, results)

    def test_api_antibody(self):
        results = [
            ("NTR", 5001, 4, (0.89484, 0.89484), 3, 0.89484),
            ("GLU", 6, 5, (0.998755, 0.998755), 4, 0.001245),
            ("SER", 7, 3, (1.0, 0.45977), 2, 1.0),
            ("SER", 17, 3, (1.0, 0.340465), 1, 1.0),
            ("SER", 21, 3, (1.0, 0.460155), 2, 1.0),
            ("CYS", 22, 2, (0.9967, 0.35786), 0, 0.9967),
            ("SER", 25, 2, (1.0, 0.459765), 1, 1.0),
            ("LYS", 218, 4, (0.999955, 0.999955), 3, 0.999955),
            ("SER", 219, 1, (1.0, 0.44847), 1, 1.0),
            ("CTR", 5220, 5, (0.99986, 0.99986), 4, 0.00014),
            ("CYS", 220, 3, (0.99885, 0.37077), 2, 0.99885),
            ("NTR", 5001, 4, (0.89283, 0.89283), 3, 0.89283),
            ("THR", 5, 3, (1.0, 0.5011), 2, 1.0),
            ("SER", 7, 1, (1.0, 0.43981), 0, 1.0),
            ("SER", 9, 3, (1.0, 0.416365), 2, 1.0),
            ("SER", 12, 3, (1.0, 0.362985), 2, 1.0),
            ("SER", 14, 2, (1.0, 0.37886), 2, 1.0),
            ("ASP", 17, 5, (0.99971, 0.99971), 4, 0.00029),
            ("THR", 20, 3, (1.0, 0.400005), 1, 1.0),
            ("THR", 22, 3, (1.0, 0.35929), 0, 1.0),
            ("CYS", 23, 2, (0.991315, 0.35865), 1, 0.991315),
            ("GLU", 214, 5, (0.9982, 0.9982), 4, 0.0018),
            ("CTR", 5215, 5, (0.999845, 0.999845), 4, 0.000155),
            ("CYS", 215, 2, (0.998865, 0.37661), 0, 0.998865),
            ("NTR", 5332, 4, (0.855265, 0.855265), 3, 0.855265),
            ("HIS", 332, 2, (0.884845, 0.720805), 0, 0.115155),
            ("THR", 333, 2, (1.0, 0.474225), 1, 1.0),
            ("CYS", 336, 3, (0.98516, 0.333275), 1, 0.98516),
            ("GLU", 340, 5, (0.998305, 0.998305), 4, 0.001695),
            ("CYS", 525, 1, (0.958745, 0.33892), 0, 0.958745),
            ("CTR", 5527, 5, (0.999955, 0.999955), 4, 4.5e-05),
            ("LYS", 527, 4, (0.99988, 0.99988), 3, 0.99988),
        ]
        params = {
            "structure": str(FIXTURES / "proteins/Ab269/Ab269-RBD.pdb"),
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "epsin": 15,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "pH": "7",
            "structure_output": ("Ab269-RBD_7.pdb", 7, "AMBER"),
        }
        pKa = Titration(params)

        check_single_ph(pKa, results, pH=7)
        assert (
            Path("Ab269-RBD_7.pdb").read_bytes()
            == (FIXTURES / "proteins/Ab269/Ab269-RBD_7.pdb").read_bytes()
        )

    def test_api_penta_asp(self):
        results = [
            ("ASP", 4, 5, (0.879815, 0.879815), 4, 0.120185),
        ]
        params = {
            "structure": str(FIXTURES / "penta/ASP/asp1.gro"),
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "pH": "4.2",
            "clean_pdb": False,
            "sts": "sts_cphmd",
        }
        sites = {"A": [4]}
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=4.2)

        results = [
            ("ASP", 4, 1, (0.56113, 0.337105), 0, 0.56113),
        ]
        params["structure"] = str(FIXTURES / "penta/ASP/asp2.gro")
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=4.2)

    def test_api_penta_ctr(self):
        results = [
            ("CTR", 5006, 5, (0.886665, 0.886665), 4, 0.113335),
        ]
        params = {
            "structure": str(FIXTURES / "penta/CTR/ctr1.gro"),
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "pH": "4.0",
            "clean_pdb": False,
            "sts": "sts_cphmd",
        }
        sites = {"A": ["6C"]}
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=4.0)

        results = [
            ("CTR", 5006, 5, (0.572545, 0.572545), 4, 0.427455),
        ]
        params["structure"] = str(FIXTURES / "penta/CTR/ctr2.gro")
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=4.0)

    def test_api_penta_cys(self):
        results = [
            ("CYS", 4, 3, (0.9261, 0.47957), 1, 0.9261),
        ]
        params = {
            "structure": str(FIXTURES / "penta/CYS/protein_000.gro"),
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "pH": "8.2",
            "clean_pdb": False,
            "sts": "sts_cphmd",
        }
        sites = {"A": ["4"]}
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=8.2)

        results = [
            ("CYS", 4, 2, (0.61002, 0.288565), 0, 0.61002),
        ]
        params["structure"] = str(FIXTURES / "penta/CYS/protein_001.gro")
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=8.2)

    def test_api_penta_glu(self):
        results = [
            ("GLU", 4, 5, (0.732755, 0.732755), 4, 0.267245),
        ]
        params = {
            "structure": str(FIXTURES / "penta/GLU/protein_000.gro"),
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "pH": "4.5",
            "clean_pdb": False,
            "sts": "sts_cphmd",
        }
        sites = {"A": ["4"]}
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=4.5)

        results = [
            ("GLU", 4, 5, (0.55146, 0.55146), 0, 0.44854),
        ]
        params["structure"] = str(FIXTURES / "penta/GLU/protein_003.gro")
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=4.5)

    def test_api_penta_his(self):
        results = [
            ("HIS", 4, 3, (0.861285, 0.861285), 2, 0.861285),
        ]
        params = {
            "structure": str(FIXTURES / "penta/HIS/protein_000.gro"),
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "pH": "6.2",
            "clean_pdb": False,
            "sts": "sts_cphmd",
        }
        sites = {"A": ["4"]}
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=6.2)

        results = [
            ("HIS", 4, 2, (0.933485, 0.900285), 1, 0.066515),
        ]
        params["structure"] = str(FIXTURES / "penta/HIS/protein_003.gro")
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=6.2)

    def test_api_penta_lys(self):
        results = [
            ("LYS", 4, 2, (0.6518, 0.219305), 2, 0.3482),
        ]
        params = {
            "structure": str(FIXTURES / "penta/LYS/protein_000.gro"),
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "pH": "10.7",
            "clean_pdb": False,
            "sts": "sts_cphmd",
        }
        sites = {"A": ["4"]}
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=10.7)

        results = [
            ("LYS", 4, 2, (0.89732, 0.71311), 1, 0.10268),
        ]
        params["structure"] = str(FIXTURES / "penta/LYS/protein_006.gro")
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=10.7)

    def test_api_penta_ntr(self):
        results = [
            ("NTR", 5001, 4, (0.60819, 0.60819), 3, 0.60819),
        ]
        params = {
            "structure": str(FIXTURES / "penta/NTR/protein_000.gro"),
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "pH": "7.7",
            "clean_pdb": False,
            "sts": "sts_cphmd",
        }
        sites = {"A": ["1N"]}
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=7.7)

        results = [
            ("NTR", 5001, 2, (0.73494, 0.445705), 3, 0.26506),
        ]
        params["structure"] = str(FIXTURES / "penta/NTR/protein_007.gro")
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=7.7)

    def test_api_penta_tyr(self):
        results = [
            ("TYR", 4, 3, (0.52735, 0.52735), 2, 0.47265),
        ]
        params = {
            "structure": str(FIXTURES / "penta/TYR/protein_001.gro"),
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "pH": "9.5",
            "clean_pdb": False,
            "sts": "sts_cphmd",
        }
        sites = {"A": ["4"]}
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=9.5)

        results = [
            ("TYR", 4, 2, (0.76505, 0.391005), 2, 0.76505),
        ]
        params["structure"] = str(FIXTURES / "penta/TYR/protein_005.gro")
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=9.5)


# class TestBuilder(object):
#    def test_lyso_pH0(self):
#        outfile = "amber1.pdb"
#
#        parameters = {
#            "structure": "builder/4lzt.pdb",
#            "epsin": 15,
#            "ionicstr": 0.1,
#            "pbc_dimensions": 0,
#            "ncpus": ncpus,
#            "output": "pKas.out",
#            "titration_output": "titration.out",
#            "structure_output": (outfile, 1, "amber"),
#        }
#        pKa = Titration(parameters)
#        checkStructureOutput(outfile)
#
#    def test_lyso_pH7(self):
#        outfile = "amber7.pdb"
#
#        parameters = {
#            "structure": "builder/4lzt.pdb",
#            "epsin": 15,
#            "ionicstr": 0.1,
#            "pbc_dimensions": 0,
#            "ncpus": ncpus,
#            "output": "pKas.out",
#            "titration_output": "titration.out",
#            "structure_output": (outfile, 7, "amber"),
#        }
#        pKa = Titration(parameters)
#        checkStructureOutput(outfile)
#
#    def test_lyso_pH12(self):
#        outfile = "amber12.pdb"
#
#        parameters = {
#            "structure": "builder/4lzt.pdb",
#            "epsin": 15,
#            "ionicstr": 0.1,
#            "pbc_dimensions": 0,
#            "ncpus": ncpus,
#            "output": "pKas.out",
#            "titration_output": "titration.out",
#            "structure_output": (outfile, 12, "amber"),
#        }
#        pKa = Titration(parameters)
#        checkStructureOutput(outfile)
#
#    def test_lyso_pH12_gromos(self):
#        outfile = "gromos12.pdb"
#
#        parameters = {
#            "structure": "builder/4lzt.pdb",
#            "epsin": 15,
#            "ionicstr": 0.1,
#            "pbc_dimensions": 0,
#            "ncpus": ncpus,
#            "output": "pKas.out",
#            "titration_output": "titration.out",
#            "structure_output": (outfile, 12, "gromos_CpH"),
#        }
#        pKa = Titration(parameters)
#        checkStructureOutput(outfile)
