p\ :emphasis:`K`\ \ :sub:`a`\  Calculation
==========================================

In this example we are estimating the p\ :emphasis:`K`\ \ :sub:`a`\  values for all titrable sites of a hen egg-white lysozyme.

The structure may be downloaded from the Protein Data Bank::

   wget https://files.rcsb.org/download/4lzt.pdb


PypKa features a API and a CLI. Both interfaces provide the same amount of features.

API
---

.. code-block:: python
   
   from pypka import Titration
   
   params = {
    'structure'     : '4lzt.pdb', # Input structure file name
    'ncpus'         : -1,         # Maximum workers (-1 for physical CPU count)
    'epsin'         : 15,         # Dielectric constant of the protein
    'ionicstr'      : 0.1,        # Ionic strength of the medium (M)
    'pbc_dimensions': 0           # PB periodic boundary conditions (0 for solvated proteins and 2 for lipidic systems)
   }
   
   if __name__ == "__main__":
       tit = Titration(params)
       pH = 7.0
       for site in tit:
           state = site.getProtState(pH)[0]
           print(site.res_name, site.res_number, site.pK, state)

Parallel calculations start new Python interpreters by default. Keep the
calculation under the main guard in scripts so that workers can import the
script without starting another calculation. Use ``ncpus=1`` for serial
execution in environments without an importable main module.
   
   
Try the `lysozyme notebook in Google Colab
<https://colab.research.google.com/github/mms-fcul/PypKa/blob/py39-py314-support-3.0.0a1/examples/notebook/pypka.ipynb>`_.



CLI
---

For a quick run with the default settings, pass a structure directly::

   pypka doctor
   pypka validate 4lzt.pdb
   pypka predict 4lzt.pdb --workers 4 --json results.json --csv sites.csv --manifest run.json

``doctor`` checks package versions and imports, not solver licensing or
numerical accuracy. ``validate`` prepares the structure or loads saved
energies without running PB or Monte Carlo. Direct input selects all sites,
uses one worker and the library defaults (including ``epsin = 20``).
Use a parameter file to match the API example above::

   pypka validate --settings parameters.dat --strict
   pypka predict --settings parameters.dat

``--workers`` and ``--ph`` override file settings. Use ``--ph 4,10`` for
a range or ``--ph 7`` for one sample point, not a full pKa estimate.
JSON contains the results, CSV has one row per site and pH, and the
manifest records inputs and settings. Choose distinct new export paths.
Relative paths are resolved from the working directory.

Run ``pypka --help`` or ``pypka predict --help`` for formatted help.
In an interactive terminal, Rich displays completed PB jobs and Monte Carlo
pH points, with counts, percentages and estimated time remaining. The bars
use standard error and are disabled when that stream is redirected.

Use ``--quiet`` to suppress progress and summaries, ``--strict`` to
reject unknown parameters, or ``--debug`` to retain the workspace and
see tracebacks. Invalid command syntax exits with status 2; input and
calculation errors return a nonzero status.

.. code-block:: text
   :caption: parameters.dat
      
   structure       = 4lzt.pdb      # Input structure file name
   ncpus           = -1            # Maximum workers (-1 for physical CPU count)
   epsin           = 15            # Dielectric constant of the protein
   ionicstr        = 0.1           # Ionic strength of the medium (M)
   pbc_dimensions  = 0             # PB periodic boundary conditions (0 for solvated proteins and 2 for lipidic systems)
   sites           = all           # Titrate all available sites
   output          = pKas.out      # pKa values output file

To run the simulation execute the following command:

.. code-block:: bash

   python3 -m pypka parameters.dat

