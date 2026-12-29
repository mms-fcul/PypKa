Numerical agreement across solvers
==================================

At the default protein dielectric
---------------------------------

Two sites sensitive to focusing, 1FEZ Lys53 and 1DE3 Glu96, were compared
with adaptive DelPhi at a potential-change threshold of ``1e-6``.
The mean absolute differences in pKa were:

.. list-table::
   :header-rows: 1

   * - Calculation
     - Threshold
     - Mean absolute difference
   * - v2 DelPhi, fixed
     - 1e-2
     - 1.742
   * - v3 DelPhi, adaptive
     - 1e-2
     - 0.162
   * - v3 DelPhi, adaptive
     - 1e-4
     - 0.026
   * - v3 NextGenPB Lite, graded
     - 1e-4
     - 0.673

Adaptive DelPhi came closest to its tighter counterpart. The v3 default
also reduced the gap relative to v2 without using focusing. These were
**two selected sites**, not a population estimate. The configurations also
differ in preparation or version; the differences are not estimates of
the isolated effect of one setting.

At a protein dielectric of 2
----------------------------

For 1ERT, 4LZT, 1DE3 and 1FEZ, all four runs used identical prepared
coordinates, standard G54A7 states and 200,000 production steps per pH
with early stopping disabled. The calculations used ``epsin = 2``,
``epssol = 80``, 298 K, 0.1 M salt and pH 0–14 in steps of 0.25.
This tests a low dielectric in static structures, **not** a CpHMD simulation.

* **A:** v2 DelPhi, fixed focusing, ``1e-2``.
* **H:** v3 NextGenPB Lite, graded mesh, ``1e-4``.
* **R1:** v3 DelPhi, adaptive focusing, ``1e-6`` and 2,000 iterations
  allowed per stage.
* **R2:** v3 NextGenPB Lite, ``1e-6`` and local refinement with
  ``gsize = 81``, ``scaleM = 4``. H versus R2 changes both mesh and
  tolerance.

.. list-table:: Mean absolute differences, pooled over the four proteins
   :header-rows: 1

   * - Quantity
     - A–R1
     - H–R1
     - A–R2
     - H–R2
     - R1–R2
   * - Intrinsic pKa
     - 1.006
     - 1.522
     - 1.036
     - 0.125
     - 1.448
   * - Interactions (kT)
     - 0.0664
     - 0.0765
     - 0.0468
     - 0.0066
     - 0.0756
   * - Final pKa
     - 0.290
     - 0.255
     - 0.294
     - 0.089
     - 0.222

.. raw:: html
   :file: ../figures/reference.html

The rows use 830 non-reference states, 96,057 intersite state pairs
and 149 of 258 sites with a pKa in range in all four runs, respectively.
H had smaller mean final differences to both references. For intrinsic
pKas and interactions, each solver agreed better with its own reference.
The two references differed by 3.29 pKa units for 1FEZ Glu225.

Doubling the DelPhi iteration budget to 4,000 and tightening the local
NextGenPB Lite tolerance to ``1e-7`` changed intrinsic pKas by less than
0.00005 in both checks. This does **not** guarantee stable final crossings:
the largest final change on doubling the iteration budget was 0.132
for 1FEZ Asp222. Neither reference establishes experimental accuracy.
