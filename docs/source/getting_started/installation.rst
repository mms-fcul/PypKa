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
* gawk at ``/usr/bin/gawk``
* PDB2PQR (installed automatically: 3.6.2 on Python 3.9, 3.8.0 on Python 3.10+)
* a C compiler (only required when building from source)

On Debian-based systems the build and awk dependencies can be installed with::

  apt install gawk gcc gfortran libgfortran4

Via Docker
----------

Run the following command on a local directory which contains the cli parameters file (<PARAMETERS_FILE>) and input structure::

   docker run -v ${PWD}:/home/ -w /home -t pedrishi/pypka:latest python3 -m pypka <PARAMETERS_FILE>
