[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/mms-fcul/PypKa/blob/master/examples/notebook/pypka.ipynb) [![CircleCI](https://circleci.com/gh/mms-fcul/PypKa.svg?style=svg)](https://circleci.com/gh/mms-fcul/PypKa) [![Codacy Badge](https://app.codacy.com/project/badge/Grade/59a058e4bf0846f18d9d1f6b16a4a0e5)](https://www.codacy.com/gh/mms-fcul/PypKa/dashboard?utm_source=github.com&amp;utm_medium=referral&amp;utm_content=mms-fcul/PypKa&amp;utm_campaign=Badge_Grade) [![Documentation Status](https://readthedocs.org/projects/pypka/badge/?version=latest)](https://pypka.readthedocs.io/en/latest/?badge=latest)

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

This repository is managed with [Pixi](https://pixi.sh).

```bash
pixi install
pixi run test
```

PypKa supports CPython 3.9 through 3.14. One Pixi environment is provided per
supported version, so the test suite can be run against any of them:

```bash
pixi run -e py314 test
```

### PKAD-R benchmark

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

## Contacts

  Please submit a github issue to report bugs and to request new features.
  Alternatively you may find the developer [here](mailto:pdreis@fc.ul.pt). Please visit ou [website](https://mms.rd.ciencias.ulisboa.pt/) for more information.
