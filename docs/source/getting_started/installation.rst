Installation
============

PypKa 3 supports CPython 3.9 through 3.14 on x86-64 Linux with glibc 2.28
or newer. On Windows use a compatible Linux distribution inside WSL2.
Other platforms are best effort.

From a v3 checkout
------------------

`NextGenPB Lite <https://github.com/concept-lab/NextGenPB/tree/nextgenpb-lite>`_
is the default solver (GPL-3.0-or-later). Until its wheels are published,
use `Pixi <https://pixi.sh>`_ from the v3 checkout. Pixi supplies the build
tools and builds the pinned solver on first installation::

   pixi install
   pixi run pypka doctor
   pixi run pypka parameters.dat

From local wheels
-----------------

If you have the PypKa release artifacts and the NextGenPB Lite wheel,
place the wheels together in ``wheelhouse/``. In a fresh virtual environment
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

Once v3 and its solver wheels are published, choose one of::

   python -m pip install pypka
   python -m pip install "pypka[delphi]"

The first installs NextGenPB Lite. The second installs both solvers.

Troubleshooting
---------------

If pip reports no matching binary distribution, check ``python --version``,
``uname -m`` and ``ldd --version``. Upgrade pip in your virtual environment
and check that the wheel directory contains the solver and a PypKa wheel
matching your Python version. On WSL2 run these commands inside Linux.
