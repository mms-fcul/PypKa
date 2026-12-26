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

Get Started!
------------

Ready to contribute? Here's how to set up `pypka` for local development.

1. Fork the `pypka` repo on GitHub.
2. Clone your fork locally::

    $ git clone git@github.com:your_name_here/pypka.git

3. Install the project with Pixi::

    $ cd pypka/
    $ pixi install

   Structure preparation runs entirely in Python 3. The ``py314`` environment
   builds delphi4py from source, requiring a C++ compiler and GNU Fortran
   10 or newer. CircleCI provides these tools outside the Python 3 Pixi
   environment.

4. Create a branch for local development::

    $ git checkout -b name-of-your-bugfix-or-feature

   Now you can make your changes locally.

5. When you're done making changes, check that your changes pass the linters
   and the tests::

    $ pixi run lint
    $ pixi run test

   CircleCI runs the same tests on Python 3.9 through 3.14. To reproduce one
   job, run ``pixi run --locked -e py312 test``.

   The default tests check each stage against an independent answer:
   DelPhi against the analytic potential of an ion, the Monte Carlo sampler
   against exact enumeration, and the energies against a direct sum over atoms.
   For the last one, the ``coulomb`` fixture replaces DelPhi by the closed-form
   solver in ``tests/reference.py``, so a complete titration takes well under a
   second. Prefer it for new tests and only add a DelPhi run when the solver
   itself matters. Known bugs are strict ``xfail`` tests: remove the marker
   when fixing them.

   ``pixi run test_old_full`` runs all the previous end-to-end regressions in
   ``tests/old``, including large and slow systems. ``pixi run test_old_fast``
   skips the ones marked as ``slow``.

   ``lint`` runs mypy and flake8 with the settings in ``.mypy.ini`` and
   ``.flake8``. To reproduce the CircleCI job, run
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


Deploying
---------

A reminder for the maintainers on how to deploy.
Make sure all your changes are committed.
Then run::

$ bump2version patch # possible: major / minor / patch
$ git push
$ git push --tags
$ pixi run build
$ pixi run publish

