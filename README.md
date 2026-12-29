[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/mms-fcul/PypKa/blob/master/examples/notebook/pypka.ipynb) [![PypKa CI](https://github.com/mms-fcul/PypKa/actions/workflows/ci.yml/badge.svg)](https://github.com/mms-fcul/PypKa/actions/workflows/ci.yml) [![Documentation Status](https://readthedocs.org/projects/pypka/badge/?version=latest)](https://pypka.readthedocs.io/en/latest/?badge=latest)

[![PyPI version](https://badge.fury.io/py/pypka.svg)](https://badge.fury.io/py/pypka)  [![PyPI - Downloads](https://img.shields.io/pypi/dm/pypKa)](https://badge.fury.io/py/pypKa)

# PypKa

A python module for flexible Poisson-Boltzmann based pKa calculations with proton tautomerism
DOI: <a href="https://doi.org/10.1021/acs.jcim.0c00718">10.1021/acs.jcim.0c00718</a>

```bibtex
@article{reis2020jcim,
author = {Reis, Pedro B. P. S. and Vila-Viçosa, Diogo and Rocchia, Walter and Machuqueiro, Miguel},
title = {PypKa: A Flexible Python Module for Poisson–Boltzmann-Based pKa Calculations},
journal = {Journal of Chemical Information and Modeling},
volume = {60},
number = {10},
pages = {4442-4448},
year = {2020},
doi = {10.1021/acs.jcim.0c00718}
}
```

## Documentation

Documentation can be found [here](https://pypka.readthedocs.io/en/latest/)

Starting templates for the the API and CLI usage can be found [here](https://pypka.readthedocs.io/en/latest/example.html) while a online notebook is hosted at [Google Colab](https://colab.research.google.com/github/mms-fcul/PypKa/blob/master/pypka/example/notebook/pypka.ipynb)

## Installing v3

Use CPython 3.9–3.14 on x86-64 Linux with glibc 2.28 or newer, including
Linux under WSL2. Other platforms are best effort.

Run `pixi run pypka doctor` from a v3 checkout. Pixi installs the
NextGenPB Lite wheel from PyPI. For a local PypKa wheel
installation see the [installation guide](docs/source/getting_started/installation.rst).

Once PypKa v3 is released, use `python -m pip install pypka`
for NextGenPB Lite or `python -m pip install "pypka[delphi]"` for both solvers.
Run `pypka doctor` to check your installation.

## Development

This repository is managed with [Pixi](https://pixi.sh). PDB2PQR and
PypKa's tautomer generator run in the same Python 3 environment. The
wheel includes the preparation tables and atom naming rules:

```bash
pixi install
pixi run test           # default suite without DelPhi
pixi run -e delphi test # include DelPhi-specific tests
pixi run -e delphi test_old_fast  # previous end-to-end regressions on small systems
pixi run -e delphi test_old_full  # all previous end-to-end regressions, slow
pixi run lint           # mypy and Ruff, also run by GitHub Actions
pixi run format         # sort imports and format with Ruff
```

PypKa supports CPython 3.9 through 3.14. One Pixi environment is provided per
supported version, so the test suite can be run against any of them:

```bash
pixi run -e py314 test
```

CLI tests run in temporary directories and compare against the checked-in
`pKas.ngpb_lite.out` (NextGenPB Lite), `pKas.out` (DelPhi) and structure
files beside each case's `parameters.dat`. Review
changes to those references separately from changes to the calculation.

## Running calculations

```bash
pypka doctor
pypka validate protein.cif
pypka predict protein.cif --workers 4 --json results.json --csv sites.csv --manifest run.json
pypka predict --settings parameters.dat --ph 4,10
pypka parameters.dat   # original syntax
```

Direct structure input selects all sites and one worker by default. Use
`--settings` for custom parameters. `validate` runs structure preparation
or reads saved energies without starting PB or MC. Export paths must be new.
Use `pypka predict --help` for options.

By default, PDB2PQR repairs missing atoms and optimizes hydrogens without
debumping or flipping His, Asn or Gln side chains. Set
`preserve_heavy_atoms = False` to restore the previous v3 preparation.

Each `Titration` owns its parameters and results. Parallel solver runs use
`forkserver` by default, or `spawn` where it is not available. In Python scripts, put the calculation under
`if __name__ == "__main__":` as in the [API example](examples/API/run.py).
Use `ncpus=1` for serial execution, or pass `mp_context` to `Titration`
to use another multiprocessing context for the solver.

PypKa 3 uses
[NextGenPB Lite](https://github.com/concept-lab/NextGenPB/tree/nextgenpb-lite)
by default (`pb_solver = ngpb_lite`).

For periodic boundaries or nonlinear PB, obtain a DelPhi license, set
`pb_solver = delphi4py` and run `pixi run -e delphi pypka parameters.dat`.
The `pypka[delphi]` extra adds DelPhi without changing the default.
PypKa never switches solvers automatically. Results can differ between solvers.

Interaction and Monte Carlo kernels release the GIL and use up to `ncpus`
threads sharing read-only numerical inputs. Small interaction workloads run
serially to avoid thread overhead. Monte Carlo prepares state arrays and
coupled pairs once per sweep, including when replaying saved energies. Each
pH starts its own random number stream from the configured seed. When pH
values do not divide evenly among workers, long simulations can pause and
resume on another thread without repeating equilibration or resetting the
random stream. The sampler caches current interaction indices, not energy
sums, to preserve floating-point accumulation order. New saved-energy files
include site identities and calculation metadata. Both JSON and compressed
NPZ are supported; legacy JSON remains readable for MC sampling.

### Monte Carlo early stopping

The CLI and Python API default to `balanced` (0.004). Choose `conservative`
(0.003) for a tighter target or `fast` (0.005) for a looser one. These are
absolute Monte Carlo standard error targets, not pKa error bounds. The
corresponding numeric values are also accepted.

To reproduce fixed-length runs, set `mc_convergence = disabled` in the CLI
settings or pass `"mc_convergence": "disabled"` in the Python parameters.
This runs exactly `mcsteps` samples at every pH.

With a mode enabled, each pH stops independently after three successful
checks or at `mcsteps`, whichever comes first. Inspect
`calculation.mc_steps_by_ph` for actual sample counts excluding equilibration.
Early stopping can change probabilities, final states and pKa estimates.

### Calibrating MC early stopping (experiment)

Run [calibrate_mc.py](examples/API/calibrate_mc.py) on one or more saved
energy files, for example:

```sh
python examples/API/calibrate_mc.py --workers 4 tests/proteins/2A25_decoupledmc/energies.json
```

The experiment replays hypothetical stopping decisions on three 200,000-step
trajectories per pH (0 to 14 in steps of 0.25). After 1,000 equilibration
steps, it estimates Monte Carlo standard errors from non-overlapping batches
of 2,500 samples. Starting at 50,000 samples, every 5,000 steps it checks
whether all site protonation and tautomer probabilities meet the target.
Three consecutive passes allow stopping, at 60,000 samples or later.

The reference averages three separate 400,000-step runs per pH with different
seeds. The table reports potential sampling steps saved (not elapsed time),
the fraction reaching the cap, maximum absolute probability errors, and
95th-percentile and maximum absolute errors for the first pKa reported in
both runs. `crossings_changed` counts cases where only one run found a pKa.
The reference is itself an estimate. Batch errors cannot rule out a trapped
chain or guarantee pKa accuracy.

Input and output paths are relative to the caller's working directory.
Each calculation uses a private temporary directory for intermediate files.
Debug mode keeps it in a `pypka-*` subdirectory and logs its location.
Because the external tools use the process working directory, use separate
processes for concurrent calculations and distinct paths for requested outputs.

## PKAD-R benchmark

Use the [PKAD-R benchmark](./benchmarks/pkad-r/) to check changes against
experimental pKa values and the frozen PypKa 2.10.0 predictions. The tiers
are cumulative. The 2.10.0 baseline below includes unflagged side chains
and termini.

| Tier | Structures | Sites scored | RMSE | Shift skill |
| --- | --- | ---: | ---: | ---: |
| Smoke | 4LZT | 21 | 0.889 | +30.54% |
| Development | Smoke + 3EBX, 4PTI, 1ERT, 2RN2 | 77 | 1.029 | +20.87% |
| Validation | All 104 structures | 575 of 615 | 1.107 | +2.89% |

Shift skill gives small, medium and large experimental pKa shifts equal
weight so the many small shifts do not dominate the comparison. The
[benchmark guide](./benchmarks/pkad-r/README.rst) explains how to rerun just
the checkout, interpret shift response and compare with PROPKA, pKAI, pKAI+,
DelPhiPKa, MCCE and a model-compound baseline on the same sites.

## Contributing

Contributions are encouraged, and they are greatly appreciated!

You can contribute in many ways:

* Report Bugs
* Fix Bugs
* Implement Features
* Write Documentation
* Submit Feedback

For more info check [CONTRIBUTING](./CONTRIBUTING.rst)

## License

  pypka is distributed under a [LGPL-3.0](./LICENSE), however delphi4py depends on
  DelPhi which is proprietary. To use DelPhi the user is required to
  download the DelPhi license
  [here](https://honiglab.c2b2.columbia.edu/software/cgi-bin/software.pl?input=DelPhi)

  nextgenpb-lite, the default solver, is distributed under the
  GPL-3.0-or-later.

## Contacts

  Please submit a github issue to report bugs and to request new features.
  Alternatively you may find the developer [here](mailto:pdreis@fc.ul.pt). Please visit ou [website](https://mms.rd.ciencias.ulisboa.pt/) for more information.
