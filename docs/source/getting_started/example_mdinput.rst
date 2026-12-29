MD snapshots and membrane proteins
==================================

For a soluble protein snapshot, make molecules whole before export.
Set ``ffinput`` to match the input names; ``ffID`` independently chooses
the electrostatic parameters. For example, for AMBER names and AMBER14SB
parameters, use::

   structure = snapshot.pdb
   ncpus = 4
   sites = all
   ffinput = AMBER
   ffID = AMBER14SB
   pbc_dimensions = 0

Run ``pypka validate --settings snapshot.dat --strict`` before prediction.
Check the selected chains and repaired atoms. A snapshot is a single
conformation, not a trajectory average.

Periodic membranes
------------------

For periodicity in the bilayer plane, install and select licensed
:doc:`DelPhi <installation>`. Check the box dimensions and align the
membrane normal with z. Use lipid names supported by the chosen tables.
Do not apply a periodic membrane setup to an isolated soluble protein.

.. raw:: html
   :file: ../figures/membrane.html

Try the bundled pHLIP example from the repository root. Save the following
as ``membrane.dat``:

.. code-block:: text

   structure = tests/pHLIP/pHLIP_gro/pHLIP.gro
   clean_pdb = no
   ncpus = 4
   sites_A = 769N, 770, 771, 782, 793, 799, 801, 802, 804C
   pb_solver = delphi4py
   pbc_dimensions = 2
   pbx = yes
   pby = yes
   gsize = 131
   pH = 7

.. code-block:: bash

   pixi run -e delphi pypka validate --settings membrane.dat --strict
   pixi run -e delphi pypka predict --settings membrane.dat --manifest membrane.json

This particular GRO file already contains PypKa tautomer names. Repeating
PDB2PQR preparation would discard sites. Check that all nine selected sites
appear; do not skip cleaning for an unprepared experimental structure.
This is an input example, not a calibrated membrane protocol. For two
periodic dimensions the defaults change to ``nonit = 5``, ``relfac = 0.2``
and ``cutoff = 5`` unless explicitly overridden. Record your box, grid,
dielectrics and salt concentration before comparing systems.
