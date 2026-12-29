Prepare a protonated structure at pH 7
======================================

For a molecular dynamics starting structure you can sample a single pH.
From the repository root, save this as ``prepare.dat``:

.. code-block:: text

   structure = examples/API/4lzt.pdb
   ncpus = 4
   sites = all
   pH = 7
   structure_output = lysozyme-pH7.pdb, 7, amber

.. code-block:: bash

   pypka validate --settings prepare.dat --strict
   pypka predict --settings prepare.dat --json populations.json

The output setting specifies a filename, pH and naming scheme
(``amber``, ``charmm`` or ``gromos_cph``). It does not select the charge
and radius database. The calculation uses G54A7 unless you change ``ffID``.

.. raw:: html
   :file: ../figures/states.html

Find the N-terminus and Lys1 separately in the JSON. They share a
residue number, but the amino terminus and the lysine side chain can
have very different populations. Check ``site_id.terminal`` to tell
them apart.

Review sites with competing states in ``populations.json`` before using the
structure. A single assignment does not represent an ensemble. Verify
termini, disulfides, names and compatibility with the topology builder;
the PDB is not a simulation topology. For pKa values, repeat with a pH
range as in :doc:`example_basic`.
