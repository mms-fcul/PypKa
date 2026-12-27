import json
from pathlib import Path

import pytest

from pypka import Titration
from pypka.site_id import SiteID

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


def test_legacy_order_and_charge_errors(capsys):
    data = json.loads((FOLDER / "energies.json").read_text())
    data["all_sites"][0] = "A_TYR_6000"
    data["all_sites"] = [
        s.replace("A_", "long_chain_", 1) if s.startswith("A_") else s
        for s in data["all_sites"]
    ]
    params = dict(PARAMS, load_mc_energies_dict=data, progress=False)
    run = Titration(params)
    assert not capsys.readouterr().out
    # The fixture has a CTR immediately before a titrating side chain.
    assert [f"{s.molecule.chain}_{s.res_name}_{s.res_number}" for s in run] == data[
        "all_sites"
    ]
    assert run.getTotalProtonationCurve()
    with pytest.raises(ValueError, match="sequence metadata"):
        run.getTitrationCurve()
    with pytest.raises(ValueError, match="sequence metadata"):
        run.getIsoelectricPoint()
    with pytest.raises(ValueError, match="sequence metadata"):
        Titration(dict(params, isoelectric_point=True))


@pytest.mark.parametrize("extension", ["json", "npz"])
def test_replay_charge_and_site_metadata(tmp_path, extension):
    path = tmp_path / f"energies.{extension}"
    data = json.loads((FOLDER / "energies.json").read_text())
    data["sequence"] = {"A": {1: "ARG"}, "B": {1: "ARG"}}
    run = Titration(dict(PARAMS, load_mc_energies_dict=data))
    run.molecules["A"].icodes[282] = (280, "A")
    run.config.pypka_params.save_mc_energies = str(path)
    run.run_mc()
    replay = Titration(dict(PARAMS, load_mc_energies=str(path), isoelectric_point=True))
    assert [SiteID.from_site(s) for s in run] == [SiteID.from_site(s) for s in replay]
    assert replay.sequence == data["sequence"]
    assert replay.getTitrationCurve() == run.getTitrationCurve()
    assert replay.getIsoelectricPoint() == run.getIsoelectricPoint()
    assert [s.states_prob for s in replay] == [s.states_prob for s in run]


def test_reject_unknown_version():
    with pytest.raises(ValueError, match="schema version"):
        Titration(dict(PARAMS, load_mc_energies_dict={"schema_version": 100}))


def test_save_from_pb_and_replay(tmp_path):
    path = tmp_path / "ktp.json"
    params = dict(
        PARAMS,
        structure=str(FOLDER.parents[1] / "ktp/ktp_pdb_allsites/ktp.pdb"),
        epsin=2,
        pH="0,14",
        pHstep=1,
        gsize=41,
        scaleM=2,
        isoelectric_point=True,
    )
    original = Titration(dict(params, save_mc_energies=str(path)))
    data = json.loads(path.read_text())
    assert data["provenance"]["pb_solver"] == "ngpb_lite"
    assert data["provenance"]["delphi"]["epsin"] == 2
    assert data["mc"]["pH_values"] == list(original.getTotalProtonationCurve())
    replay = Titration(dict(params, load_mc_energies_dict=data))
    assert list(replay.molecules) == list(original.molecules)
    assert replay.getTitrationCurve() == original.getTitrationCurve()
    assert replay.getIsoelectricPoint() == original.getIsoelectricPoint()
