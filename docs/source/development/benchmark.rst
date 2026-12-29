Validation and performance
==========================

* **Experimental accuracy:** how far is a prediction from a measurement?
* **Numerical agreement:** how much does a prediction move when the solver
  or its numerical settings change?
* **Performance:** how much time or sampling work does the calculation take?

The answers can move in different directions. The following results
describe development runs, not a guarantee for a new structure or machine.

.. toctree::
   :maxdepth: 1

   ../science/validation
   ../science/performance
   protocol

Comparing the two defaults
--------------------------

The PKAD-R benchmark contains 615 candidate measurements across 104
structures. Excluding 40 flagged records leaves 575 measurements from
92 structures. Both versions processed all 104 structures. The metrics
below use only the **572 measurements with a numerical result in both
runs**, including termini. Each measurement has equal weight.

.. list-table:: Errors against experiment in pKa units
   :header-rows: 1

   * - Calculation
     - Coverage
     - RMSE
     - MAE
     - Bias
   * - v2.10.0, DelPhi
     - 575/575
     - 1.077
     - 0.741
     - −0.166
   * - v3, NextGenPB Lite
     - 572/575
     - 1.186
     - 0.825
     - −0.262

V2 had lower root mean squared error (RMSE) and mean absolute error
(MAE) on these sites. Negative bias means underprediction on average.
Three measurements lacked a numerical v3 result: 1A2P Asp75, 1PRW Lys75
and 1QH7 Glu178. Do not compare a matched RMSE directly to the frozen
v2 score of 1.107 on all 575 sites. Neither aggregate is a confidence
interval for an individual prediction.

**Protocol.** V2 used ``d99a569``, delphi4py 1.3.0, fixed focusing,
``convergence = 1e-2`` and fixed-length MC. The v3 development snapshot
used ``e4cd0c1`` with the heavy-atom-preserving preparation subsequently
merged in ``9d52d68``, NextGenPB Lite 1.0.0, graded mesh, residual target
``1e-4`` and balanced MC. Both used G54A7, the original model pKa tables,
dielectrics 20/80, 298 K, 0.1 M salt, no periodicity, Ser/Thr enabled,
pH 0–14 in steps of 0.25, seed 1234567, 1,000 equilibration steps and
a 200,000-step production budget per pH. This compares workflows, not
just solvers.

Recalculate with your checkout
------------------------------

From the repository root, choose a new output directory. Start with
``smoke`` for 4LZT; ``validation`` runs all structures:

.. code-block:: bash

   pixi run python benchmarks/pkad-r/benchmark.py --rerun smoke --cpus 2 --out build/pkad-smoke

Use the generated file, not the frozen ``predictions.csv`` in the
repository. The following computes both scores on one common subset:

.. code-block:: python

   import csv
   from math import sqrt
   from statistics import mean

   with open("build/pkad-smoke/predictions.csv", newline="") as stream:
       eligible = [row for row in csv.DictReader(stream) if not row["flag"]]
   paired = [r for r in eligible if r["pypka_ref"] and r["pypka_dev"]]
   print("Matched", len(paired), "of", len(eligible))
   for key in ("pypka_ref", "pypka_dev"):
       errors = [float(r[key]) - float(r["experiment"]) for r in paired]
       print(key, sqrt(mean(e**2 for e in errors)), mean(map(abs, errors)), mean(errors))

The smoke tier has 21 unflagged sites. A new checkout can change both
coverage and errors. For comparisons across several runs, intersect
``pkadr_id`` values before scoring. See :doc:`protocol` for input
hashes, exclusion flags, shift magnitude bins and frozen predictors.
