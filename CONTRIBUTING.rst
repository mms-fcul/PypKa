.. highlight:: shell

============
Contributing
============

Contributions are welcome, and they are greatly appreciated! Every little bit
helps, and credit will always be given.

You can contribute in many ways:

Types of Contributions
----------------------

Report Bugs
~~~~~~~~~~~

Report bugs at https://github.com/mms-fcul/pypka/issues.

If you are reporting a bug, please include:

* Your operating system name and version.
* PypKa's version and parameters used for the calculation
* Origin of the input structure:  Protein Data Bank or simulation (please specify the FF)

Fix Bugs
~~~~~~~~

Look through the GitHub issues for bugs. Anything tagged with "bug" and "help
wanted" is open to whoever wants to implement it.

Implement Features
~~~~~~~~~~~~~~~~~~

Look through the GitHub issues for features. Anything tagged with "enhancement"
and "help wanted" is open to whoever wants to implement it.

Write Documentation
~~~~~~~~~~~~~~~~~~~

PypKa could always use more documentation, whether as part of the
official PypKa docs, in docstrings, or even on the web in blog posts,
articles, and such.

Submit Feedback
~~~~~~~~~~~~~~~

The best way to send feedback is to file an issue at https://github.com/mms-fcul/pypka/issues.

If you are proposing a feature:

* Explain in detail how it would work.
* Keep the scope as narrow as possible, to make it easier to implement.

Scientific conventions
----------------------

* **Identity and order.** Use ``SiteID`` for the author chain, residue
  number, insertion code and optional NTR/CTR. A blank chain is a space.
  Translate selectors with ``SiteID.from_legacy`` and ``to_internal`` using
  the chain's insertion map. Only use ``terminal_key`` and ``terminal_number``
  on known termini, never infer a terminus from a large number. The legacy
  key cannot distinguish both termini on one residue: reject collisions.
  Preserve site order across preparation, energy arrays and replay.
* **Geometry.** Solver coordinates and radii are in angstroms. For 2D
  periodic systems, unwrap atoms and hydrogens in x and y relative to the
  first site atom, leaving z unchanged. The focusing center is the midpoint
  of the atom bounding box, not a mean. The hydrogen center is an arithmetic
  mean. ``Titsite.addCenter`` applies the periodic grid translation separately.
* **Energy signs.** Backends return solvation energy in kT and potentials
  in kT/e. For each non-reference tautomer subtract its energies from the
  reference energies. Combine these differences as whole molecule minus
  model compound plus background, then divide by ln(10) to obtain the shift
  in pKa units. Add it to the model pKa for anionic sites (``a``), subtract
  it for cationic sites (``c``). Preserve the operation order in
  ``Tautomer.calcpKint`` when refactoring.
* **Sampling.** ``MonteCarlo.init_mc_vars`` divides ``dg`` by kT. The
  reference state comes last, with zero intrinsic energy and occupancy
  0 for anionic sites or 1 for cationic sites. ``interactions_look[i][a]``
  maps state ``a`` of site ``i`` into the symmetric pair matrix in kT.
  Only valid states of different sites contribute. Keep the seed, pH grid
  and stopping mode fixed for comparisons; use ``mc_convergence = disabled``
  for fixed-length references. Do not regenerate references during a refactor.
* **Provenance.** Snapshot inputs before conversion. Register file parameters
  in ``INPUT_PATHS`` or ``OUTPUT_PATHS`` in ``pypka/config.py`` so validation,
  workspace resolution and replica output checks use the same definitions.
  Debug files must not affect solver inputs: charges and radii describe the
  original atoms before truncation; the whole-molecule PDB shows the final grid.

Calculation boundaries
----------------------

``Config.filter_params`` canonicalizes aliases and checks conflicts before
resolving defaults. ``config.settings`` records those validated parameter
groups before the run. Treat them as read-only. Use the effective groups on
``config`` for absolute paths, detected box dimensions, periodic scales,
adaptive focusing and solver arrays. In-memory replay data is shared with the
snapshot to avoid copying the interaction matrix; do not mutate it.

``pypka.clean.pipeline.prepare`` runs in the calculation's private workspace:

1. Convert and normalize the input, recording the mapping to author IDs.
2. Select sites, including fixed sites for charge assignment. Record the
   candidates before repairing the structure or removing disulfides.
3. Validate each contiguous residue block independently by chain and number.
   Register atoms in solver order and compute site centers. Remove fixed
   sites from sampling only after assigning their background charges.
4. Return ``PreparedStructure`` with the ordered molecules, sequence, solver
   input bytes and report. The initial solver reads the workspace file;
   subsequent workers rebuild it from the bytes. Do not retain scratch paths.

Keep input aliases, preparation names, solver residue names and output
protomers separate in ``pypka/clean/forcefield.py``. They are not inverses:
for example, AMBER uses HIP in preparation and HI2 for the unfixed solver
histidine. ``ffconverter`` preserves historical tables for older callers.

``Titration`` controls the stage stops. ``run="preprocess"`` includes solver
initialization, ``run="PB"`` also computes intrinsic energies, and a full run
adds pair interactions and sampling. Saved-energy replay skips preparation
and the PB solver. Test both paths when changing site order or metadata.

Get Started!
------------

Ready to contribute? Here's how to set up `pypka` for local development.

1. Fork the `pypka` repo on GitHub.
2. Clone your fork locally::

    $ git clone git@github.com:your_name_here/pypka.git

3. Install the project with Pixi::

    $ cd pypka/
    $ pixi install

   Pixi installs the pinned NextGenPB Lite wheel from PyPI.
   The ``delphi`` environment also installs the optional DelPhi backend
   and is only available on x86-64 Linux.

4. Create a branch for local development::

    $ git checkout -b name-of-your-bugfix-or-feature

   Now you can make your changes locally.

5. When you're done making changes, check that your changes pass the linters
   and the tests::

    $ pixi run lint
    $ pixi run test

   GitHub Actions runs the same tests on Python 3.9 through 3.14 on x86-64
   and ARM64 (aarch64) Linux; the ``delphi`` job runs on x86-64 only. To reproduce one
   job, run ``pixi run --locked -e py312 test``. Run
   ``pixi run --locked -e delphi test`` to include the DelPhi regressions.
   Each job also checks the installed wheel with
   ``pixi run --locked -e py312 python .github/check_wheel.py`` (substitute
   the environment being tested).

   The combined suites check each stage against an independent answer:
   DelPhi against the analytic potential of an ion, the Monte Carlo sampler
   against exact enumeration, and the energies against a direct sum over atoms.
   For the last one, the ``coulomb`` fixture replaces the PB solver by the closed-form
   solver in ``tests/reference.py``, so a complete titration takes well under a
   second. Prefer it for new tests and only add a DelPhi run when the solver
   itself matters. Known bugs are strict ``xfail`` tests: remove the marker
   when fixing them.

   ``pixi run -e delphi test_old_full`` runs all the previous end-to-end regressions in
   ``tests/old``, including large and slow systems. ``pixi run -e delphi test_old_fast``
   skips the ones marked as ``slow``.

   ``lint`` runs mypy and Ruff with the settings in ``.mypy.ini`` and
   ``pyproject.toml``. Use ``pixi run format`` to sort imports and format
   code with Ruff. Mypy requires annotated CLI functions and checks
   unannotated Python function bodies in
   ``pypka/mc``, ``pypka/pb_backends``, results, manifests, the preparation pipeline,
   site checks and force-field rules. To reproduce the GitHub Actions job, run
   ``pixi run --locked -e py312 lint``.

6. Commit your changes and push your branch to GitHub::

    $ git add .
    $ git commit -m "Your detailed description of your changes."
    $ git push origin name-of-your-bugfix-or-feature

7. Submit a pull request through the GitHub website.

Pull Request Guidelines
-----------------------

Before you submit a pull request, check that it meets these guidelines:

1. The pull request should include tests.
2. If the pull request adds functionality, the docs should be updated. Put
   your new functionality into a function with a docstring, and add the
   feature to the list in README.rst.
3. The pull request should work in the Pixi environment defined by the repository.


Checking Monte Carlo stopping
-----------------------------

From the checkout, replay the calibration experiment on saved energies::

    pixi run python examples/API/calibrate_mc.py --workers 4 tests/proteins/2A25_decoupledmc/energies.json

The experiment tests stopping decisions on three 200,000-step trajectories
per pH against three independent 400,000-step runs. Inspect probability
errors, pKa deviations and ``crossings_changed`` (a crossing found in only
one run). Steps saved are not wall-clock savings. Neither the reference
nor the estimated standard error guarantees mixing.

Deploying
---------

The ``PypKa distribution`` workflow builds one sdist and six x86-64 Linux
wheels from it, then six ARM64 (aarch64) Linux wheels from the same sdist
on an ARM64 runner. On each architecture it checks the default installation
in clean Python 3.9-3.14 containers outside the source tree; x86-64 also
checks the optional DelPhi installation. Run it manually without publishing or
push a matching version tag (e.g. ``v3.1.0``) for a dry run.

To reproduce locally, start with an empty ``dist/`` and Docker running::

    $ bash .github/build-release.sh
    $ bash .github/check-release.sh 3.12

Both scripts target the host architecture. Pass an sdist to
``build-release.sh`` to build only the wheels from it, as the workflow does
on ARM64. Set ``RELEASE_ARCH=aarch64`` or ``RELEASE_ARCH=x86_64`` to build
and check the other architecture under emulation, which needs QEMU
registered with Docker.

The release checks install the local PypKa wheel with binary dependencies
from PyPI and test the default and, on x86-64, the optional DelPhi installations.

For publication, configure a protected ``pypi`` GitHub environment with
required reviewers and register ``distribution.yml`` as a PyPI Trusted
Publisher for that environment. Dispatch the workflow **on the version tag**
with ``publish`` enabled. Approve only after checking the install matrix and
the solver-specific reference results. The publish job uploads those exact
artifacts without rebuilding; the final job installs that version from PyPI.

