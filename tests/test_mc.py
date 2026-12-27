from concurrent.futures import ThreadPoolExecutor
from contextlib import redirect_stderr
from io import StringIO
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from pypka import Titration
from pypka.cli import read_settings
from pypka.concurrency import _schedule_chains, run_jobs
from pypka.config import MCConfig, PypKaConfig
from pypka.mc.exact import exact_mc
from pypka.mc.mc import prepare_mc, sample_chunks, sample_mc
from pypka.mc.run_mc import MonteCarlo
from pypka.titsite import Titsite

FIXTURES = Path(__file__).resolve().parent


@pytest.mark.parametrize("workers", [1, 2])
@pytest.mark.parametrize("interactive, enabled", [(True, True), (True, False), (False, True)])
def test_job_progress(workers, interactive, enabled, monkeypatch):
    monkeypatch.setenv("TERM", "xterm")
    stream = StringIO()
    monkeypatch.setattr(stream, "isatty", lambda: interactive)
    config = SimpleNamespace(pypka_params=SimpleNamespace(ncpus=workers, progress=enabled))
    with redirect_stderr(stream):
        assert run_jobs(config, abs, [-3, -2], "PB jobs") == [3, 2]
        chains = [iter([None, None, 3]), iter([2])]
        assert _schedule_chains(chains, workers, enabled) == [3, 2]
    output = stream.getvalue()
    if interactive and enabled:
        assert "PB jobs" in output and "MC pH points" in output
        assert "100%" in output and "150%" not in output
    else:
        assert not output


def test_decimal_grid():
    params = MCConfig()
    params["pHstep"] = 0.2
    params.set_pH_values({"pH": "-5,15"})
    assert len(params.pH_values) == 101
    assert params.pH_values[-1] == 15
    params.set_pH_values({"pH": "0,0.35"})
    assert params.pH_values == [0, 0.2, 0.4]


@pytest.mark.parametrize("value", ["8,2", "7,8,9"])
def test_invalid_ph_range(value):
    with pytest.raises(ValueError, match="pH can be a single value or a range"):
        MCConfig().set_pH_values({"pH": value})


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


def random_system(rng, spread):
    sizes = rng.integers(2, 6, rng.integers(2, 5))
    width, total = sizes.max(), sizes.sum()
    energies = np.zeros((len(sizes), width))
    protons = np.full((len(sizes), width), -500)
    lookup = np.full((len(sizes), width), -500)
    matrix = rng.normal(0, spread, (total, total))
    offset = 0
    for i, size in enumerate(sizes):
        acid = rng.integers(2)
        protons[i, :size] = [acid] * (size - 1) + [1 - acid]
        # Neutral states of an acid gain a proton, those of a base lose it.
        energies[i, : size - 1] = rng.normal(0, 2, size - 1)
        lookup[i, :size] = np.arange(offset, offset + size)
        offset += size
    return prepare_mc(
        sizes.tolist(),
        energies.tolist(),
        protons.tolist(),
        (matrix + matrix.T) / 2,
        lookup.tolist(),
        couple_min=2,
    )


def test_sampler_converges_to_exact_distribution():
    rng = np.random.default_rng(1)
    steps = 100_000
    for _ in range(40):
        prepared = random_system(rng, spread=0.5)
        pH = rng.uniform(-1, 1)
        exact = exact_mc(prepared, pH)
        averages, counts, _ = sample_mc(prepared, steps, 1000, 99, pH)
        np.testing.assert_allclose(averages / steps, exact.mean_occupancy, atol=0.02)
        np.testing.assert_allclose(counts / steps, exact.state_probabilities, atol=0.02)


@pytest.mark.parametrize("coupling", [-6, 6])
def test_pair_moves_sample_strongly_coupled_sites(coupling):
    matrix = np.zeros((4, 4))
    matrix[0, 2] = matrix[2, 0] = coupling
    prepared = prepare_mc(
        [2, 2],
        [[-coupling / 2, 0], [-coupling / 2, 0]],
        [[1, 0], [1, 0]],
        matrix,
        [[0, 1], [2, 3]],
        couple_min=2,
    )
    exact = exact_mc(prepared, 0)
    _, counts, _ = sample_mc(prepared, 200_000, 1000, 5, 0)
    np.testing.assert_allclose(counts / 200_000, exact.state_probabilities, atol=0.02)
