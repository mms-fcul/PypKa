Checking convergence
====================

Three separate questions matter: did the solver settle on its mesh,
is the mesh adequate, and did Monte Carlo explore the relevant states?
None of these tests measures agreement with experiment.

1. Check the PB iteration threshold
-----------------------------------

Keep the structure, charge tables, dielectric, grid and MC protocol
fixed. Compare ``convergence = 1e-4`` and ``1e-6``. NextGenPB Lite tests
the residual 1-norm; DelPhi tests the maximum change in potential.
The same number is not an equivalent accuracy guarantee. For DelPhi,
inspect iteration counts and repeat with larger ``nlit`` and
``nlit_fine`` if a stage hits its limit.

2. Check spatial resolution
----------------------------

At the tighter threshold, vary the mesh separately. For NextGenPB Lite
compare graded and local refinement at the same ``scaleM``. For DelPhi,
ensure outer-grid coverage before refining the inner spacing. If you
increase ``scaleM`` at fixed ``gsize``, a local box also shrinks.
Compare intrinsic energies, site interactions and final pKas: opposing
energy errors can cancel in the final prediction.

3. Check sampling
-----------------

Reuse the same energies and compare :doc:`several seeds <../usage/replicas>`.
Look at :doc:`per-pH diagnostics <../usage/diagnostics>`, especially
near transitions. The balanced target of 0.004 is an estimated standard
error on probabilities, not a pKa tolerance. A flat curve near half
protonation converts a small change in probability into a large change
in the interpolated crossing.

.. raw:: html
   :file: ../figures/errors.html

Repeat with ``mc_convergence = disabled`` and a larger ``mcsteps`` if
estimates vary or many pH points hit the cap. For a narrow transition,
resample with a smaller ``pHstep``. More steps at the same pH cannot
fill gaps in the grid.

Reporting a calculation
-----------------------

Record the structure and assembly, retained chains, repaired atoms,
selected and fixed sites, force field, temperature, ionic strength,
dielectrics, solver, mesh, stopping criteria, pH grid and random seeds.
Save the :doc:`manifest <../usage/manifest>` and, for replay, the
original energy file. Report changes in coverage as well as numerical
differences. See :doc:`../science/validation` for a worked comparison.
