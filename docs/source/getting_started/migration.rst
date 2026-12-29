Migrating from PypKa 2 to 3
===========================

Start in a fresh environment. Keep the v2 environment and input files if
you need to reproduce published results. PypKa 3 runs PDB2PQR and tautomer
generation in Python 3; it does not need a separate Python 2 installation.
See :doc:`installation` for supported platforms and installation options.

From a v3 checkout, check the installation and validate your existing
settings before starting a calculation::

   pixi run pypka doctor
   pixi run pypka validate --settings parameters.dat
   pixi run pypka predict --settings parameters.dat --manifest run.json

The old ``pypka parameters.dat`` command still works. Python scripts can
still call ``Titration(params)``. Put parallel calculations inside
``if __name__ == "__main__":`` so worker processes can import the script
safely. Use ``ncpus=1`` in notebooks. See :doc:`example_basic`.

Why predictions can change
--------------------------

* **Solver.** NextGenPB Lite replaces DelPhi as the default. It uses a
  graded mesh. For periodic boundaries or nonlinear PB, install the DelPhi
  extra and select ``pb_solver = delphi4py`` explicitly.
* **Convergence.** The default changes from ``1e-2`` to ``1e-4``.
  NextGenPB Lite tests the residual 1-norm; DelPhi tests the maximum
  potential change. Equal thresholds do not imply equal accuracy.
  DelPhi now uses adaptive focusing by default.
* **Preparation.** PDB2PQR still repairs missing atoms and optimizes
  hydrogens, but skips debumping and His, Asn and Gln flips by default.
  Turning off ``preserve_heavy_atoms`` enables those operations; it does
  not restore the v2 preparation pipeline.
* **Sampling.** With ``mc_convergence = balanced``, ``mcsteps`` is a
  ceiling. Sampling can stop early at each pH. This setting is independent
  of the PB solver threshold.

Comparing with a v2 calculation
-------------------------------

To approximate the v2 solver and sampling defaults, set the following in
your parameters file and run ``pixi run -e delphi pypka parameters.dat``
after following the DelPhi licensing instructions in :doc:`installation`::

   pb_solver = delphi4py
   adaptive_focusing = False
   convergence = 1e-2
   mc_convergence = disabled

Compare the same structures, sites, force field, dielectric constants and
pH grid. These settings do not guarantee identical pKa values. Save the
:doc:`run manifest <../usage/manifest>` with the results to record the
solver, preparation and sampling settings.
