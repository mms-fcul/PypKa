import csv
import json
from io import StringIO
from types import SimpleNamespace

import numpy as np
import pytest

from pypka import Titration, Titsite
from pypka.mc.run_mc import MonteCarlo


def calculation():
    run = Titration.__new__(Titration)
    run.isoelectric_point = run.isoelectric_point_limit = None
    run.mc_steps_by_ph = {}
    run.config = SimpleNamespace(pypka_params={"sites": "all"})
    run.sequence = {"A": {1: "ASP", 2: "LYS"}}
    molecule = SimpleNamespace(chain="A", icodes={2: (1, "B")})
    acid, base = Titsite(1, molecule), Titsite(2, molecule)
    acid.type, acid.res_name = "a", "ASP"
    base.type, base.res_name = "c", "LYS"
    molecule.getSitesOrdered = lambda: [acid, base]
    run.molecules = {"A": molecule}
    return run


@pytest.mark.parametrize(
    "curve, expected",
    [
        ({5: 1, 6: 0.5, 7: -1.5}, 6.25),
        ({0: 0, 1: -1}, 0),
        ({-1: 1, 0: 0}, 0),
        ({-1: 1, 1: -1}, 0),
        ({2: -1, 3: -2}, (2, "-", -1)),
        ({2: 2, 3: 1}, (3, "+", 1)),
    ],
)
def test_pi_boundaries(curve, expected):
    run = calculation()
    run.getTitrationCurve = lambda: curve
    assert run.getIsoelectricPoint() == expected
    if expected == 0:
        curve.clear()
        assert run.getIsoelectricPoint() == 0
        assert "Predicted Isoelectric Point: 0" in str(run)


def test_independent_iterators():
    run = calculation()
    a, b = run
    assert [(x, y) for x in run for y in run] == [(a, a), (a, b), (b, a), (b, b)]


def test_results_and_exports(tmp_path):
    run = calculation()
    mc = MonteCarlo.__new__(MonteCarlo)
    mc.sites = list(run)
    mc.nsites = 2
    for site in mc.sites:
        site.tautomers = {"test": None}
    mc.pH_values = [-1, 1, 2, 3, 4]
    mc.steps = [20] * 5
    mc.avgs_all = np.array([[15, 18], [5, 18], [15, 18], [5, 18], [15, 18]])
    mc.counts_all = np.array([[[a, 20 - a, 0], [2, 18, 0]] for a, _ in mc.avgs_all])
    mc.final_states = np.array([[0, 1]] * 5)
    mc.get_pkas()
    mc.get_tit_states()
    run.tit_curve = mc.total_tit_curve
    run.mc_steps_by_ph = dict(zip(mc.pH_values, mc.steps))
    run.mc_diagnostics = {ph: {"steps": 20, "status": "fixed"} for ph in mc.pH_values}
    acid, base = run
    assert acid.getpK() == 0
    assert acid.getpKs() == pytest.approx([0, 1.5, 2.5, 3.5])
    assert acid.getAverageProt(0) == 0.5
    assert "0.00" in str(run)
    assert base.getSampledProt(1) == 0.9
    assert base.getAnalyticalProt(1) is None
    assert base.getAverageProt(1) == "pk Not In Range"
    with pytest.raises(KeyError):
        acid.getSampledProt(0)

    results = run.results
    assert results.sites[0].samples[0].sampled_protonation == 0.75
    assert results.sites[0].samples[0].analytical_protonation == pytest.approx(10 / 11)
    assert results.samples[0].charge == pytest.approx(0.65)
    assert results.samples[0].mc_diagnostics["status"] == "fixed"
    assert results.sites[1].site_id.insertion_code == "B"
    assert results.sites[1].samples[0].tautomer_probabilities == [0.1, 0.9]
    assert results.sites[1].pka is None
    path = tmp_path / "results.json"
    assert (
        json.loads(run.to_json(path)) == run.to_dict() == json.loads(path.read_text())
    )
    rows = list(csv.DictReader(StringIO(run.to_csv(tmp_path / "results.csv"))))
    assert len(rows) == 10
    assert float(rows[0]["pka"]) == 0
    assert json.loads(rows[0]["transitions"]) == list(acid.getpKs())
    assert json.loads(rows[0]["mc_diagnostics"]) == run.mc_diagnostics[-1]
    assert rows[-1]["pka"] == rows[-1]["analytical_protonation"] == ""
    run._missing_charge_metadata = True
    assert run.results.samples[0].charge is None
    with pytest.raises(ValueError, match="sequence metadata"):
        run.getIsoelectricPoint()
    acid.tit_curve.clear()
    assert results.sites[0].samples[0].sampled_protonation == 0.75
