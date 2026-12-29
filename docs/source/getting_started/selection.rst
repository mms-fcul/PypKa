Selecting sites and fixing states
=================================

To **report** just Glu35 and Asp52 without changing their environment,
filter an all-sites result as in :doc:`example_basic`. To **model**
only those two sites as titrating, pass an explicit selection instead:

.. testcode::

   from pypka import Titration

   params = {"structure": "examples/API/4lzt.pdb", "ncpus": 1, "progress": False}
   pair = Titration(params, sites={"A": [35, 52]})
   print(sorted(s.site_id.residue_number for s in pair.results.sites))

.. testoutput::

   [35, 52]

Now hold Asp52 in state 0 and titrate only Glu35. This is a different
physical model, not a shortcut to the same pKa:

.. testcode::

   fixed = Titration(params, sites={"A": [35]}, fixed_sites={"A": {52: 0}})
   print([s.site_id.residue_number for s in fixed.results.sites])

.. testoutput::

   [35]

.. raw:: html
   :file: ../figures/selection.html

Compare the last two midpoints. Fixing Asp52 removes its ability to
respond to Glu35. To reproduce this comparison, keep the all-sites
run from :doc:`example_basic` and inspect ``s.pka`` for Glu35 in
each run. Filtering the output alone leaves its midpoint unchanged.

State numbers refer to the residue's tautomer definitions, not formal
charges. Check the selected force field before choosing one. Do not
include a fixed site in the titrating selection or use ``sites = all``
with fixed states. The equivalent settings file is::

   structure = examples/API/4lzt.pdb
   ncpus = 1
   sites_A = 35
   fixed_sites_A = {52: 0}

For a terminus use ``1N`` or ``129C`` in the chain selection. For
insertion codes prefer :doc:`SiteID <../usage/mmcif>` in Python.
