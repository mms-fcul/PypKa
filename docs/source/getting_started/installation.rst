Installation
============

There are three ways to install pypka:

- with pip. Preferred for Linux & Windows (with WSL) users.

- with Docker.

- with no installation, by using the online server at `pypka.org <https://pypka.org>`_. Recommended when only a few calculations are going to be performed.




Via pip
-------

To install the latest stable release with pip do::

   pip3 install pypka


Required Software
~~~~~~~~~~~~~~~~~

Pypka depends on the following software:

* python3.9 up to python3.14
* libgfortran4
* PDB2PQR (installed automatically: 3.6.2 on Python 3.9, 3.8.0 on Python 3.10+)
* a C compiler (only required when building from source)

On Debian-based systems the build dependencies can be installed with::

  apt install gcc gfortran libgfortran4

Optional: ngpb-lite
~~~~~~~~~~~~~~~~~~~

PypKa can use `NextGenPB Lite <https://github.com/concept-lab/NextGenPB/tree/nextgenpb-lite>`_
instead of delphi4py as Poisson-Boltzmann solver (:py:data:`pb_solver` = ngpb_lite).
It is not available on PyPI and requires a C++ toolchain with CGAL and Boost
(Python 3.10 to 3.13), so the easiest way to install it is with
`Pixi <https://pixi.sh>`_ from a clone of the PypKa repository::

   pixi install -e ngpb
   pixi run -e ngpb pypka <PARAMETERS_FILE>

The Pixi environment installs nextgenpb-lite from the
`pedrishi/NextGenPB <https://github.com/pedrishi/NextGenPB/tree/nextgenpb-lite-pypka>`_
fork, which only adds a performance fix to the upstream ``nextgenpb-lite`` branch.
nextgenpb-lite is distributed under the GPL-3.0-or-later.

Via Docker
----------

Run the following command on a local directory which contains the cli parameters file (<PARAMETERS_FILE>) and input structure::

   docker run -v ${PWD}:/home/ -w /home -t pedrishi/pypka:latest python3 -m pypka <PARAMETERS_FILE>
