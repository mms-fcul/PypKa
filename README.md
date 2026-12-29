<h1 align="center">PypKa</h1>

<p align="center">
  <strong>Predict protein pK<sub>a</sub> values and protonation states</strong><br>
  From the command line (CLI) or the Python API
</p>

<p align="center">
  <a href="https://github.com/mms-fcul/PypKa/actions/workflows/ci.yml?query=branch%3Apy39-py314-support-3.0.0a1"><img alt="PypKa v3 CI" src="https://github.com/mms-fcul/PypKa/actions/workflows/ci.yml/badge.svg?branch=py39-py314-support-3.0.0a1"></a>
  <a href="docs/source/getting_started/installation.rst"><img alt="Python 3.9–3.14" src="https://img.shields.io/badge/Python-3.9%E2%80%933.14-3776AB?logo=python&amp;logoColor=white"></a>
  <a href="LICENSE"><img alt="License: LGPL-3.0-only" src="https://img.shields.io/badge/License-LGPL--3.0--only-08665E"></a>
  <a href="https://colab.research.google.com/github/mms-fcul/PypKa/blob/py39-py314-support-3.0.0a1/examples/notebook/pypka.ipynb"><img alt="Open in Colab" src="https://colab.research.google.com/assets/colab-badge.svg"></a>
</p>

<p align="center">
  <a href="https://pypka.readthedocs.io/">Documentation</a> ·
  <a href="https://pypka.org/">Web server</a> ·
  <a href="docs/source/getting_started/migration.rst">Moving from v2</a> ·
  <a href="https://doi.org/10.1021/acs.jcim.0c00718">Paper</a>
</p>

PypKa combines Poisson–Boltzmann electrostatics with Monte Carlo sampling
of interacting sites and their proton tautomers.

## Quick start

Until v3 is released on PyPI, use [Pixi](https://pixi.sh/) from a v3
checkout on x86-64 Linux or WSL2. Both examples use the bundled lysozyme structure (4LZT).

### Command-line interface (CLI)

```bash
pixi run pypka doctor
pixi run pypka predict examples/API/4lzt.pdb --workers 4 --json results.json
```

The terminal shows a pKa for each site where the titration curve crosses
half protonation. The JSON also contains the sampled probabilities at each pH.
Use a new output filename for each run.

### Python API

Run `pixi run python` from the same directory:

```python
from pypka import Titration

calculation = Titration({"structure": "examples/API/4lzt.pdb", "ncpus": 1})
for site in calculation.results.sites:
    print(site.site_id, site.pka, site.transitions)
```

## What can I do with PypKa?

| Task | Result |
| --- | --- |
| **Predict residue pKa values** | [Site-specific predictions](docs/source/getting_started/example_basic.rst) from PDB, [mmCIF](docs/source/usage/mmcif.rst) or GROMACS structures |
| **Estimate protonation states** | [Protonated fractions and tautomer probabilities](docs/source/usage/methods.rst) at a chosen pH |
| **Calculate titration curves** | Site populations, [protein net charge and isoelectric point (pI)](docs/source/usage/methods.rst) |
| **Prepare molecular dynamics inputs** | A [protonated structure](docs/source/getting_started/example_structureoutput.rst) at the target pH |
| **Resample a pH range** | New populations from [saved energies](docs/source/usage/replay.rst) without repeating electrostatics |
| **Share a calculation** | [JSON and CSV exports](docs/source/usage/methods.rst) plus a [run manifest](docs/source/usage/manifest.rst) with settings and software versions |

## Installation and solvers

Supported: CPython 3.9–3.14 on x86-64 Linux with glibc 2.28 or newer.
Preparation preserves deposited heavy-atom positions by default.
NextGenPB Lite is the default. Periodic boundaries and nonlinear calculations
require a licensed DelPhi installation and `pb_solver = delphi4py`.
See [installation options](docs/source/getting_started/installation.rst).

## Citation and development

Reis et al. *J. Chem. Inf. Model.* **2020**, 60, 4442–4448.
[DOI: 10.1021/acs.jcim.0c00718](https://doi.org/10.1021/acs.jcim.0c00718)

[Contributing](CONTRIBUTING.rst) ·
[Report an issue](https://github.com/mms-fcul/PypKa/issues)

PypKa is [LGPL-3.0-only](LICENSE). NextGenPB Lite is GPL-3.0-or-later.
DelPhi is [proprietary](https://honiglab.c2b2.columbia.edu/software/cgi-bin/software.pl?input=DelPhi).
