Getting started
===============

Start with a protein structure. For a first run, use the bundled lysozyme
and keep the default solver. If you already use PypKa 2, check the
changes to preparation and sampling before comparing results.

.. toctree::
   :maxdepth: 1

   getting_started/installation
   First calculation and results <getting_started/example_basic>
   getting_started/migration

.. raw:: html
   :file: figures/sites.html

Find titratable sites without running the solver
------------------------------------------------

From the repository root, inspect the candidate sites in the bundled
structure. Chain A includes Glu35 and Asp52. Preparation can still exclude
sites, for example cysteines in disulfide bonds.

.. doctest::

   >>> from pypka import getTitrableSites
   >>> sites, names = getTitrableSites("examples/API/4lzt.pdb")
   >>> names["A"][35], names["A"][52]
   ('GLU', 'ASP')

Next, choose a :doc:`tutorial <tutorials>` or look up a
:doc:`setting <usage/parameters>`.
