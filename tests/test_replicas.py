import json
from pathlib import Path

import numpy as np
import pytest

from pypka import Titration
from pypka.mc.replicas import run_replicas

FOLDER = Path(__file__).resolve().parent / "proteins/2A25_decoupledmc"
PARAMS = dict(
    structure=str(FOLDER / "2A25.pdb"),
    epsin=15,
    ionicstr=0.1,
    pbc_dimensions=0,
    ncpus=1,
    pH="6,7",
    mcsteps=500,
    eqsteps=50,
)


def check_spread(summary, values):
    assert summary["values"] == values
    present = [v for v in values if v is not None]
    assert summary["count"] == len(present)
    if present:
        assert summary["mean"] == pytest.approx(np.mean(present))
    else:
        assert summary["mean"] is None
    if len(present) > 1:
        assert summary["stdev"] == pytest.approx(np.std(present, ddof=1))
    else:
        assert summary["stdev"] is None


def test_replicas_match_individual_replays():
    params = dict(PARAMS, load_mc_energies=str(FOLDER / "energies.json"), seed=31)
    seeds = [-1, 5, 17]
    report = run_replicas(params, seeds)
    assert params["seed"] == 31
    assert json.loads(json.dumps(report, allow_nan=False)) == report
    expected = [Titration(dict(params, seed=s)).to_dict() for s in seeds]
    assert report["runs"] == [
        {
            "seed": seed,
            "mc_diagnostics": [
                {"ph": sample["ph"], **sample["mc_diagnostics"]}
                for sample in run["samples"]
            ],
        }
        for seed, run in zip(seeds, expected)
    ]
    assert len(report["sites"]) == len(expected[0]["sites"])
    for i, result in enumerate(report["sites"]):
        sites = [run["sites"][i] for run in expected]
        assert result["site_id"] == sites[0]["site_id"]
        check_spread(result["pka"], [s["pka"] for s in sites])
        assert len(result["samples"]) == len(sites[0]["samples"])
        for j, sample in enumerate(result["samples"]):
            rows = [s["samples"][j] for s in sites]
            assert sample["ph"] == rows[0]["ph"]
            check_spread(
                sample["sampled_protonation"], [r["sampled_protonation"] for r in rows]
            )
            states = sample["tautomer_probabilities"]
            assert len(states) == len(rows[0]["tautomer_probabilities"])
            for k, state in enumerate(states):
                check_spread(state, [r["tautomer_probabilities"][k] for r in rows])


def test_dictionary_replay_adaptive_cap():
    data = json.loads((FOLDER / "energies.json").read_text())
    params = dict(
        PARAMS, pH=7, mcsteps=5000, load_mc_energies_dict=data, mc_convergence="fast"
    )
    report = run_replicas(params, [-(2**31), 2**31 - 1])
    for run in report["runs"]:
        (info,) = run["mc_diagnostics"]
        assert info["status"] == "capped"
        assert info["steps"] == params["mcsteps"]
        assert info["max_mcse"] is not None
    assert all(s["pka"]["mean"] is None for s in report["sites"])


@pytest.mark.parametrize(
    "seeds",
    [
        None,
        4,
        "12",
        {1, 2},
        [],
        [1],
        [1, 1],
        [False, 1],
        [1.0, 2],
        ["1", 2],
        [-1, 2**32 - 1],
        [0, -(2**32)],
        [1, 2**31],
    ],
)
def test_invalid_seeds(seeds):
    with pytest.raises(ValueError, match="seed"):
        run_replicas(PARAMS, seeds)


def test_requires_saved_inputs_and_rejects_outputs(tmp_path):
    with pytest.raises(ValueError, match="saved MC energies"):
        run_replicas(PARAMS, [1, 2])
    output = tmp_path / "existing"
    output.write_text("keep")
    for key in ("output", "f_prot_out", "save_mc_energies", "coupled_sites_output"):
        params = dict(PARAMS, load_mc_energies=str(FOLDER / "energies.json"))
        params[key] = str(output)
        with pytest.raises(ValueError, match="output paths"):
            run_replicas(params, [1, 2])
        assert output.read_text() == "keep"
