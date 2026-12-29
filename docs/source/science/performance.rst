Runtime and sampling
====================

Wall time at equal core counts
------------------------------

The two :doc:`default workflows <../development/benchmark>` used the
same input coordinates and site selections for each protein. Each time
is one run on AMD EPYC hardware, pinned to physical cores. The comparison
includes preparation, PB, interactions and MC. The ratios are not
universal speedups or estimates of scaling on a different computer.

.. figure:: speed.svg
   :alt: At 32 cores, v2 divided by v3 wall time was 1.95 for 1MUT, 2.63 for 1EX3, 2.38 for 1YPI and 7.14 for 1DP0.
   :width: 100%

   End-to-end speedup at 32 cores, calculated from unrounded times.
   A value above one means v3 finished sooner.

.. list-table:: Wall seconds at 8 / 16 / 32 cores
   :header-rows: 1

   * - Protein, chains
     - Residues
     - Sites
     - v2
     - v3
   * - 1MUT A
     - 129
     - 42
     - 17.2 / 10.1 / 6.9
     - 7.1 / 4.4 / 3.5
   * - 1EX3 A
     - 245
     - 87
     - 56.7 / 32.9 / 19.9
     - 18.3 / 10.8 / 7.6
   * - 1YPI AB
     - 494
     - 188
     - 227.3 / 124.7 / 73.2
     - 71.5 / 44.8 / 30.8
   * - 1DP0 A
     - 1,011
     - 341
     - 1972.7 / 1018.3 / 671.6
     - 266.6 / 133.9 / 94.1

Separate instrumented 32-core runs measured individual phases. On
1DP0, PB **including site interactions** took 375.4 s in v2 and 58.3 s
in v3 (6.44×). MC took 291.1 s and 32.2 s (9.05×). Phase times exclude
startup and preparation; they should not be summed to reconstruct the
separate wall-time runs.

To compare on your machine, use a fresh process per run, the same
physical cores, pH grid, sampling policy and structure for each repeat.
Check that the same sites were modelled. Report repeated wall times
and software versions; a different solver, grid or stopping policy
changes the work, not just the implementation speed.

Adaptive Monte Carlo
--------------------

To isolate stopping from PB, the v3 development study replayed saved
energies from 92 proteins at 57 pH points each with the same seed.
Balanced sampling stopped early on 5,235 of 5,244 protein/pH runs.
It used 500,705,000 production steps versus 1,048,800,000 at a fixed
200,000 per pH: **52.3% fewer steps**, not 52.3% less elapsed time.

Across 572 common predictions the mean absolute change was 0.0031
pKa and the maximum was 0.0154. This comparison is not a bound on
sampling error. For a new system check :doc:`../usage/diagnostics`
and :doc:`repeat with different seeds <../usage/replicas>`.
