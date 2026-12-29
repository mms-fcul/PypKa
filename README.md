# PypKa

**Predict protein pKa values and protonation states from the command line (CLI) or the Python API.**

PypKa combines Poisson–Boltzmann electrostatics with Monte Carlo sampling
of interacting sites and their proton tautomers.

[Try in Colab](https://colab.research.google.com/github/mms-fcul/PypKa/blob/py39-py314-support-3.0.0a1/examples/notebook/pypka.ipynb) ·
[Documentation](https://pypka.readthedocs.io/) ·
[Moving from v2](docs/source/getting_started/migration.rst) ·
[Web server](https://pypka.org/)

## Command-line interface (CLI)

Until v3 is released on PyPI, use [Pixi](https://pixi.sh/) from a v3
checkout. On x86-64 Linux (including WSL2), run this bundled lysozyme example:

```bash
pixi run pypka doctor
pixi run pypka predict examples/API/4lzt.pdb --workers 4 --json results.json
```

The terminal shows a pKa for each site where the titration curve crosses
half protonation. The JSON also contains the sampled probabilities at each pH.
Use a new output filename for each run.

## Python API

Run `pixi run python` from the same directory:

```python
from pypka import Titration

calculation = Titration({"structure": "examples/API/4lzt.pdb", "ncpus": 1})
for site in calculation.results.sites:
    print(site.site_id, site.pka, site.transitions)
```

## What can I do with PypKa?

- **Predict residue pKa values** from PDB, [mmCIF](docs/source/usage/mmcif.rst)
  or GROMACS structures. Preparation preserves deposited heavy-atom positions by default.
- **Estimate protonation states** and tautomer probabilities at a chosen pH.
- **Calculate titration curves** for individual sites or the whole protein
  and estimate its isoelectric point (pI).
- **Prepare a simulation.** [Write a protonated structure](docs/source/getting_started/example_structureoutput.rst)
  for molecular dynamics.
- **Explore another pH range.** [Reuse electrostatic energies](docs/source/usage/replay.rst)
  without repeating the Poisson–Boltzmann calculation.
- **Share a calculation.** Export JSON, CSV and a [run manifest](docs/source/usage/manifest.rst)
  with the settings and software versions.

## Installation and solvers

Supported: CPython 3.9–3.14 on x86-64 Linux with glibc 2.28 or newer.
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
