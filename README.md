[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/mms-fcul/PypKa/blob/master/examples/notebook/pypka.ipynb) [![CircleCI](https://circleci.com/gh/mms-fcul/PypKa.svg?style=svg)](https://circleci.com/gh/mms-fcul/PypKa) [![Documentation Status](https://readthedocs.org/projects/pypka/badge/?version=latest)](https://pypka.readthedocs.io/en/latest/?badge=latest)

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

## Development

This repository is managed with [Pixi](https://pixi.sh). The integration
tests need `/usr/bin/gawk` and PDBmender's legacy `python2.7` helper. Pixi
can supply the helper separately from the Python 3 test environment:

```bash
pixi install
pixi run test_fast  # CircleCI subset
pixi run test       # full regression suite
pixi run lint       # mypy and flake8, also run by CircleCI
```

PypKa supports CPython 3.9 through 3.14. One Pixi environment is provided per
supported version, so the test suite can be run against any of them:

```bash
pixi exec --spec 'python=2.7' -- pixi run -e py314 test
```

CLI tests run in temporary directories and compare against the checked-in
`pKas.out` and structure files beside each case's `parameters.dat`. Review
changes to those references separately from changes to the calculation.

## Running calculations

Each `Titration` owns its parameters and results. Parallel DelPhi runs use
`spawn` by default. In Python scripts, put the calculation under
`if __name__ == "__main__":` as in the [API example](examples/API/run.py).
Use `ncpus=1` for serial execution, or pass `mp_context` to `Titration`
to use another multiprocessing context for DelPhi.

Interaction and Monte Carlo kernels release the GIL and use up to `ncpus`
threads sharing read-only numerical inputs. Small interaction workloads run
serially to avoid thread overhead. Monte Carlo prepares state arrays and
coupled pairs once per sweep, including when replaying saved energies. Each
pH starts its own random number stream from the configured seed. When pH
values do not divide evenly among workers, long simulations can pause and
resume on another thread without repeating equilibration or resetting the
random stream. The sampler caches current interaction indices, not energy
sums, to preserve floating-point accumulation order. The saved-energy JSON
format is unchanged.

Input and output paths are relative to the caller's working directory.
Each calculation uses a private temporary directory for intermediate files.
Debug mode keeps it in a `pypka-*` subdirectory and logs its location.
Because the external tools use the process working directory, use separate
processes for concurrent calculations and distinct paths for requested outputs.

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

## Contacts

  Please submit a github issue to report bugs and to request new features.
  Alternatively you may find the developer [here](mailto:pdreis@fc.ul.pt). Please visit ou [website](https://mms.rd.ciencias.ulisboa.pt/) for more information.
