Installation
============

PypKa 3 supports CPython 3.9 through 3.14 on x86-64 and ARM64 (aarch64)
Linux with glibc 2.28 or newer. On Windows use a compatible Linux
distribution inside WSL2. Other platforms are best effort. The optional
DelPhi solver is only available on x86-64 Linux.

From PyPI
---------

In a fresh virtual environment, install PypKa with NextGenPB Lite::

   python -m pip install pypka==3.1.0
   pypka doctor

On x86-64, install ``"pypka[delphi]==3.1.0"`` instead for both solvers.
See the licensing requirements below before using DelPhi.

From a v3 checkout
------------------

`NextGenPB Lite <https://pypi.org/project/nextgenpb-lite/>`_
is the default solver (GPL-3.0-or-later). From a v3 checkout,
`Pixi <https://pixi.sh>`_ builds PypKa and installs the solver wheel from PyPI::

   pixi install
   pixi run pypka doctor
   pixi run pypka parameters.dat

From local wheels
-----------------

Place the PypKa release wheels in ``wheelhouse/``. pip downloads the solver
automatically from PyPI. In a fresh virtual environment
run the following, substituting the version of your PypKa build::

   python -m pip install --only-binary=:all: --find-links=wheelhouse "pypka==3.1.0"
   python -m pip check
   pypka doctor

On x86-64, use ``pypka[delphi]==3.1.0`` instead to install both solvers.
No compiler or Pixi installation is needed for this route.

Optional: DelPhi
----------------

DelPhi is only available on x86-64 Linux. For periodic boundaries or
nonlinear PB, obtain a
`DelPhi license <https://honiglab.c2b2.columbia.edu/software/cgi-bin/software.pl?input=DelPhi>`_,
set ``pb_solver = delphi4py`` in the settings and run::

   pixi run -e delphi pypka parameters.dat

Installing DelPhi does not change the default. PypKa does not fall back to
another solver automatically.

Troubleshooting
---------------

If pip reports no matching binary distribution, check ``python --version``,
``uname -m`` and ``ldd --version``. Upgrade pip in your virtual environment
and, for local installs, check that the PypKa wheel matches your Python
version. On WSL2 run these commands inside Linux.
