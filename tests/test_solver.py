import math
import platform
import sys
from multiprocessing import get_context
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock

import pytest

from pypka.config import Config, DelPhiConfig
from pypka.pb_backends.delphi import DelPhiBackend

COULOMB = 560.7  # e^2 / (4 pi eps0 kT) in Angstrom
RADIUS = 2.0


@pytest.fixture
def solve_ion(tmp_path, monkeypatch):
    """Solve a unit ion with probes at 6 and 10 A, through the real backend."""
    pytest.importorskip("delphi4py")
    monkeypatch.chdir(tmp_path)
    atoms = [("NA", "ION", 0), ("H", "PRB", 6), ("H", "PRB", 10)]
    (tmp_path / "ion.crg").write_text(
        "!crg\natom__resnumbc_charge_\n"
        "NA    ION      1.000 \nH     PRB      0.000 \n"
    )
    (tmp_path / "ion.siz").write_text(
        f"!siz\natom__res_radius_\nNA    ION  {RADIUS:.3f} \nH     PRB  0.000 \n"
    )
    (tmp_path / "ion.pdb").write_text(
        "".join(
            f"ATOM  {i:5d} {name:<4s} {residue} A{i:4d}    {x:8.3f}{0:8.3f}{0:8.3f}\n"
            for i, (name, residue, x) in enumerate(atoms, 1)
        )
    )

    def solve(method, center=(0, 0, 0), **params):
        config = DelPhiConfig()
        config["pb_solver"] = "delphi4py"
        settings = dict(epsin=2, gsize=65, scaleM=2, scaleP=1, maxc=1e-5)
        for name, value in dict(settings, **params).items():
            config[name] = value
        backend = DelPhiBackend(SimpleNamespace(delphi_params=config, debug=False))
        molecule = backend.create_molecule("ion.crg", "ion.siz", "ion.pdb", "LOG_read")
        energy, potential = getattr(backend, method)(
            molecule, list(center), "ion.prm", "LOG_run"
        )
        return energy, list(potential)[1:3]

    return solve


@pytest.mark.parametrize("ionic_strength", [1e-6, 0.1])
@pytest.mark.parametrize(
    "method, bndcon, tolerance",
    [
        ("solve_model_compound", 4, 0.03),
        # The coarse run of focusing limits the accuracy.
        ("solve_titrating_molecule", 3, 0.07),
        ("solve_titrating_molecule", 2, 0.03),
        ("solve_titrating_molecule", 4, 0.03),
    ],
    ids=["model", "focusing", "dipolar", "coulombic"],
)
def test_delphi_matches_analytic_ion(
    solve_ion, ionic_strength, method, bndcon, tolerance
):
    energy, potential = solve_ion(method, ionicstr=ionic_strength, bndcon=bndcon)
    kappa = math.sqrt(ionic_strength) / 3.04
    exclusion = RADIUS + 2  # ions stay one 2 A Stern layer away
    screening = [
        math.exp(-kappa * (r - exclusion)) / (1 + kappa * exclusion) for r in (6, 10)
    ]
    coulomb = [COULOMB / 80 / r for r in (6, 10)]
    assert potential == pytest.approx(
        [v * s for v, s in zip(coulomb, screening)], rel=tolerance
    )
    born = -COULOMB / 2 / RADIUS * (1 / 2 - 1 / 80)
    assert energy == pytest.approx(born, rel=0.02)


@pytest.mark.parametrize("center, status", [(0, 0), (100, 1)])
def test_process_fails_when_delphi_stops_it(solve_ion, center, status):
    # DelPhi stops the process, with status 0, when no atom is inside the grid.
    process = get_context("fork").Process(
        target=solve_ion, args=("solve_model_compound", [center] * 3)
    )
    process.start()
    process.join()
    assert process.exitcode == status


@pytest.fixture
def delphi_backend():
    config = SimpleNamespace(delphi_params=DelPhiConfig(), debug=False)
    config.delphi_params["pb_solver"] = "delphi4py"
    return DelPhiBackend(config)


def test_missing_delphi_requests_extra(delphi_backend, monkeypatch):
    monkeypatch.setitem(sys.modules, "delphi4py", None)
    with pytest.raises(ImportError, match=r"pip install .*pypka\[delphi\]"):
        delphi_backend.create_molecule("crg", "siz", "input.pdb", "LOG_read")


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
    DelPhi4py = pytest.importorskip("delphi4py").DelPhi4py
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


@pytest.mark.parametrize(
    "machine, hint",
    [
        ("x86_64", r"pypka\[delphi\].*pb_solver = delphi4py"),
        ("aarch64", r"pb_solver = delphi4py\) is only available on x86-64 Linux"),
    ],
)
@pytest.mark.parametrize("setting, value", [("pbc_dim", 2), ("nonit", 1)])
def test_default_solver_requires_explicit_delphi_for_unsupported_modes(
    setting, value, machine, hint, monkeypatch
):
    monkeypatch.setattr(sys, "platform", "linux")
    monkeypatch.setattr(platform, "machine", lambda: machine)
    params = DelPhiConfig()
    params[setting] = value
    with pytest.raises(ValueError, match=hint):
        params.check_solver_support()
    params["pb_solver"] = "delphi4py"
    params.check_solver_support()


@pytest.mark.parametrize(
    "machine, hint",
    [("x86_64", r'pip install "pypka\[delphi\]"'), ("aarch64", "only available on x86-64 Linux")],
)
def test_missing_delphi_hint_depends_on_platform(machine, hint, monkeypatch):
    monkeypatch.setattr(sys, "platform", "linux")
    monkeypatch.setattr(platform, "machine", lambda: machine)
    monkeypatch.setitem(sys.modules, "delphi4py", None)
    backend = DelPhiBackend(SimpleNamespace(delphi_params=DelPhiConfig(), debug=False))
    with pytest.raises(ImportError, match=hint):
        backend.create_molecule("in.crg", "in.siz", "in.pdb", "LOG")


@pytest.mark.parametrize("settings, expected", [({}, 1e-4), ({"convergence": "1e-6"}, 1e-6)])
def test_ngpb_lite_residual_tolerance(settings, expected):
    from pypka.pb_backends.ngpb import GRADED_RADII, NGPBBackend

    config = Config({"structure": "model.pdb", "ncpus": 1, **settings}, "all")
    options = NGPBBackend(config).get_options((0, 0, 0), "system.pqr", GRADED_RADII)
    assert options.tolerance == expected


def test_ngpb_lite_local_box_too_small_is_an_error():
    from ctypes import c_double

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
    backend.get_options = lambda acent, pqr_name, radii: None
    backend.ngpb = SimpleNamespace(
        prepare=lambda **kwargs: SimpleNamespace(
            solve_many=lambda charge_sets: [
                SimpleNamespace(polarization_energy=0.0, num_quadrants=1)
            ]
        )
    )

    with pytest.raises(Exception, match="degenerate mesh"):
        backend.solve(molecule, (0.0, 0.0, 0.0), "x.prm", "LOG_x")


def test_ngpb_lite_prepares_each_geometry_once(tmp_path, monkeypatch):
    from ctypes import c_double

    from pypka.pb_backends.ngpb import NGPBBackend, NGPBMolecule

    monkeypatch.chdir(tmp_path)
    systems = []

    class System:
        def __init__(self, workdir, **kwargs):
            self.workdir = Path(workdir)
            self.charges = []
            self.reloads = 0
            self.closed = False
            systems.append(self)

        def reload(self, options):
            self.reloads += 1

        def solve_many(self, charge_sets):
            self.charges.append(charge_sets)
            results = []
            for i, (charge,) in enumerate(charge_sets):
                phi = self.workdir / f"phi_{i}.txt"
                phi.write_text(f"       1   0.000   0.000   0.000  {2 * charge}\n")
                results.append(
                    SimpleNamespace(
                        polarization_energy=-charge,
                        num_quadrants=10000,
                        output_files={"phi_on_atoms": phi},
                    )
                )
            return results

        def close(self):
            self.closed = True

    molecule = NGPBMolecule.__new__(NGPBMolecule)
    molecule.float_type = c_double
    molecule.natoms = 1
    molecule.reset_data()
    molecule.p_rad3[0] = 1.5

    backend = NGPBBackend.__new__(NGPBBackend)
    backend.config = SimpleNamespace(debug=False)
    backend.get_options = lambda acent, pqr_name, radii: acent
    backend.ngpb = SimpleNamespace(prepare=System)

    site = [{0: 1.0}, {0: -0.5}, {0: 1.0}]
    for x, charge, charged, charge_sets in (
        (0.0, 1.0, [0], site),
        (0.0, -0.5, [0], site),
        (0.0, 0.25, [0], site[:1]),
        (0.0, 0.0, [], []),
        (3.0, -0.5, [0], []),
    ):
        molecule.p_atpos[0][0] = x
        molecule.charged_atoms = charged
        molecule.charge_sets = charge_sets
        molecule.p_chrgv4[0] = charge
        result = backend.solve(molecule, [0, 0, 0], "x.prm", "LOG_x")
        assert result == (-charge, [2 * charge])

    # the tautomers of a site are solved together, and only once
    assert [system.charges for system in systems] == [
        [[(1.0,), (-0.5,)], [(0.25,), (1.0,)], [(0.0,)]],
        [[(-0.5,)]],
    ]
    assert [system.reloads for system in systems] == [1, 0]
    assert [system.closed for system in systems] == [True, False]
    backend.close()
    assert systems[1].closed
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize(
    "solver, ncpus, batches",
    [
        ("ngpb_lite", 1, [[2, 3, 4, 5], [0, 1]]),
        ("ngpb_lite", 3, [[0, 1], [2, 3], [4, 5]]),
        ("delphi4py", 1, [[0], [1], [2], [3], [4], [5]]),
    ],
)
def test_pb_runs_are_grouped_by_site(monkeypatch, solver, ncpus, batches):
    from pypka import concurrency

    seen = []

    def run_jobs(config, job, arguments, label, processes):
        seen.extend(arguments)
        return [[(name, i) for i in batch] for name, batch in arguments]

    monkeypatch.setattr(concurrency, "run_jobs", run_jobs)
    monkeypatch.setattr(concurrency, "get_backend", Mock())
    config = SimpleNamespace(
        pypka_params=SimpleNamespace(ncpus=ncpus), delphi_params={"pb_solver": solver}
    )
    tautomers = [SimpleNamespace(site=site) for site in "AABBBB"]
    model, whole = "CalcPotentialTautomer", "CalcPotentialTitratingMolecule"
    assert concurrency.run_pb(config, tautomers, b"", None) == [
        (model, i, whole, i) for i in range(6)
    ]
    # the whole molecule takes longer, as do the sites with more tautomers
    assert seen == [(name, batch) for name in (whole, model) for batch in batches]


def test_charged_atoms_are_those_of_all_the_tautomers():
    from pypka.titsite import Titsite

    site = Titsite(1, None)
    site.tautomers = {
        "AS1": SimpleNamespace(charge_set={"CB": 0.0, "OD1": -0.4, "HD1": 0.4}),
        "AS2": SimpleNamespace(charge_set={"CB": 0.0, "OD1": 0.0, "HD1": 0.0}),
    }
    site.ref_tautomer = SimpleNamespace(charge_set={"CB": 0.0, "OD2": -0.6})
    assert site.getChargedAtomNames() == {"OD1", "HD1", "OD2"}


@pytest.mark.parametrize("mesh", ["graded", "local"])
def test_ngpb_lite_reused_system_matches_fresh_ones(tmp_path, monkeypatch, mesh):
    from ctypes import c_double

    import nextgenpb_lite as ngpb
    from pypka.pb_backends.ngpb import NGPBBackend, NGPBMolecule

    monkeypatch.chdir(tmp_path)
    prepare = Mock(wraps=ngpb.prepare)
    monkeypatch.setattr(ngpb, "prepare", prepare)

    params = DelPhiConfig()
    params["pb_solver"] = "ngpb_lite"
    params["ngpb_mesh"] = mesh
    params["scaleM"] = 2.0
    params["gsize"] = 33
    params["ionicstr"] = 0.1
    backend = NGPBBackend(SimpleNamespace(delphi_params=params, debug=False))

    # a carboxylic acid and its two protonated tautomers
    atoms = [(0, 0, 0), (1.2, 0.3, 0), (-0.7, 1.1, 0), (1.9, -0.4, 0), (-1.6, 0.9, 0)]
    tautomers = [
        (0.27, -0.635, -0.635, 0.0, 0.0),
        (0.53, -0.548, -0.38, 0.398, 0.0),
        (0.53, -0.38, -0.548, 0.0, 0.398),
        (1.0, 0.0, 0.0, 0.0, 0.0),
    ]
    molecule = NGPBMolecule.__new__(NGPBMolecule)
    molecule.float_type = c_double
    molecule.natoms = len(atoms)
    molecule.reset_data()
    for i, position in enumerate(atoms):
        molecule.p_atpos[i][:] = position
        molecule.p_rad3[i] = 1.5

    def solve(charges):
        # the last ones are those of another site, with another mesh
        site = [0] if charges == tautomers[-1] else list(range(len(atoms)))
        molecule.charged_atoms = site
        molecule.charge_sets = [
            dict(enumerate(q)) for q in tautomers[:-1] if len(site) > 1
        ]
        molecule.p_chrgv4[:] = charges
        return backend.solve(molecule, [0.5 * len(site), 0, 0], "x.prm", "LOG_x")

    reused = [solve(charges) for charges in tautomers]
    assert prepare.call_count == 1

    fresh = []
    for charges in tautomers:
        backend.close()
        fresh.append(solve(charges))
    backend.close()
    assert prepare.call_count == 5

    # the potentials are written with a few digits
    for (energy, potential), (ref_energy, ref_potential) in zip(reused, fresh):
        assert energy == pytest.approx(ref_energy, rel=1e-5)
        assert potential == pytest.approx(ref_potential, rel=1e-4, abs=1e-3)
    assert len({energy for energy, _ in fresh}) == 4
    assert all(any(potential) for _, potential in fresh)
