from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from pypka import Titration
from pypka.concurrency import run_mc
from pypka.mc.mc import prepare_mc, sample_mc


def test_fixed_batch_error_uses_only_complete_batches():
    energies = dict(
        npossible_states=[1, 2],
        possible_states_g=[[0, None], [0, 0]],
        possible_states_occ=[[1, -500], [1, 1]],
        interactions=np.zeros((3, 3)),
        interactions_look=[[0, -500], [1, 2]],
    )
    params = SimpleNamespace(
        pH_values=[0], mcsteps=7751, eqsteps=15, seed=31, couple_min=2, mc_target=None
    )
    config = SimpleNamespace(
        mc_params=params,
        pypka_params=SimpleNamespace(ncpus=1),
        parallel_params=SimpleNamespace(),
    )
    runs, _ = run_mc(config, energies)
    info = config.parallel_params.mc_diagnostics[0]
    prepared = prepare_mc(**energies, couple_min=2)
    for actual, expected in zip(runs[0], sample_mc(prepared, 7751, 15, 31, 0)):
        np.testing.assert_array_equal(actual, expected)
    totals = [sample_mc(prepared, n, 15, 31, 0)[1][1, 0] for n in (2500, 5000, 7500)]
    means = np.diff([0, *totals]) / 2500
    assert info["max_mcse"] == pytest.approx(means.std(ddof=1) / np.sqrt(3))
    assert info["limiting_site_index"] == 1
    assert info["limiting_state"] in (0, 1)
    assert info["status"] == "fixed"
    assert info["steps"] == 7751

    # A constant chain ties every observable at zero; protonation comes first.
    params.pH_values = [30]
    energies["possible_states_occ"][1] = [0, 1]
    params.mcsteps = 5000
    run_mc(config, energies)
    info = config.parallel_params.mc_diagnostics[30]
    assert info["max_mcse"] == 0
    assert info["limiting_site_index"] == 0
    assert info["limiting_state"] == "protonation"


def test_adaptive_status_at_cap():
    folder = Path(__file__).resolve().parent / "proteins/2A25_decoupledmc"
    run = Titration(
        dict(
            structure=str(folder / "2A25.pdb"),
            load_mc_energies=str(folder / "energies.json"),
            epsin=15,
            ionicstr=0.1,
            pbc_dimensions=0,
            pH="6.75,7.25",
            ncpus=2,
            mcsteps=70000,
            mc_convergence="fast",
        )
    )
    assert list(run.mc_diagnostics) == [6.75, 7, 7.25]
    for ph, status, steps in (
        (6.75, "converged", 70000),
        (7, "converged", 65000),
        (7.25, "capped", 70000),
    ):
        info = run.mc_diagnostics[ph]
        assert info["steps"] == run.mc_steps_by_ph[ph] == steps
        assert info["reached_cap"] == (steps == 70000)
        assert info["status"] == status
        assert info["max_mcse"] >= 0
        assert 0 <= info["limiting_site_index"] < len(list(run))

    run.config.mc_params.mcsteps = 4999
    run.run_mc()
    for info in run.mc_diagnostics.values():
        assert info["status"] == "capped"
        assert info["max_mcse"] is None
        assert info["limiting_site_index"] is None
        assert info["limiting_state"] is None
