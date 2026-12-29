Installation
============

PypKa 3 supports CPython 3.9 through 3.14 on x86-64 Linux with glibc 2.28
or newer. On Windows use a compatible Linux distribution inside WSL2.
Other platforms are best effort.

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

   python -m pip install --only-binary=:all: --find-links=wheelhouse "pypka==3.0.0a1"
   python -m pip check
   pypka doctor

Use ``pypka[delphi]==3.0.0a1`` instead to install both solvers.
No compiler or Pixi installation is needed for this route.

Optional: DelPhi
----------------

For periodic boundaries or nonlinear PB, obtain a
`DelPhi license <https://honiglab.c2b2.columbia.edu/software/cgi-bin/software.pl?input=DelPhi>`_,
set ``pb_solver = delphi4py`` in the settings and run::

   pixi run -e delphi pypka parameters.dat

Installing DelPhi does not change the default. PypKa does not fall back to
another solver automatically.

Via pip
-------

Once PypKa v3 is released, choose one of::

   python -m pip install pypka
   python -m pip install "pypka[delphi]"

The first installs NextGenPB Lite. The second installs both solvers.

Troubleshooting
---------------

If pip reports no matching binary distribution, check ``python --version``,
``uname -m`` and ``ldd --version``. Upgrade pip in your virtual environment
and, for local installs, check that the PypKa wheel matches your Python
version. On WSL2 run these commands inside Linux.
