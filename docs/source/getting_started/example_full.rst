Settings file template
======================

For a minimal all-sites calculation use ``structure``, ``ncpus`` and
``sites = all``. The example below makes the v3 defaults explicit,
selects four workers and requests additional outputs. Copy it to a fresh
directory containing ``4lzt.pdb``. Save it as ``parameters.dat``.

.. literalinclude:: ../../../examples/CLI/all_paramaters.dat
   :language: text

Check the file with ``pypka validate --settings parameters.dat --strict``,
then run ``pypka predict --settings parameters.dat``. See
:doc:`../usage/cli` for structured exports.

For licensed DelPhi, replace the solver and mesh lines with the following.
Do not append duplicate keys::

   pb_solver = delphi4py
   adaptive_focusing = True
   grid_fill = 0.9
   gsize = 81
   scaleP = 1
   bndcon = 3
   nlit = 500
   nlit_fine = 500

``convergence`` has different meanings across solvers. See
:doc:`../usage/parameters` before comparing runs.
