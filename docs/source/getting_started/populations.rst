Protonation, charge curves and isoelectric point
================================================

Start from the repository root. One all-sites calculation gives both
the protonated fraction of an individual site and the net charge of
the protein. These quantities have different units and ranges.

.. raw:: html
   :file: ../figures/pi.html

Read down the figure at pH 7. Glu35 has already lost its proton in
almost every sample, yet lysozyme still carries a positive net charge.
The other sites account for the difference.

.. testcode::

   from pypka import SiteID, Titration

   run = Titration({"structure": "examples/API/4lzt.pdb", "ncpus": 1,
                    "progress": False})
   glu = next(s for s in run.results.sites if s.site_id == SiteID("A", 35))
   at_seven = next(s for s in glu.samples if s.ph == 7.0)
   print(at_seven.sampled_protonation < 0.5)

.. testoutput::

   True

Glu35 is predominantly deprotonated in this model at pH 7. Use
``sampled_protonation`` for the coupled Monte Carlo estimate.
``analytical_protonation`` is a single-transition approximation based
on the first pKa. It can be unavailable even when samples exist.
``final_state`` describes one endpoint, not a population.

Plot the two curves
-------------------

With Matplotlib installed, continue in the same Python session:

.. code-block:: python

   import matplotlib.pyplot as plt

   fig, (site_ax, charge_ax) = plt.subplots(2, 1, sharex=True, layout="constrained")
   site_ax.plot([s.ph for s in glu.samples], [s.sampled_protonation for s in glu.samples])
   site_ax.axhline(0.5, color="grey", linestyle="--")
   site_ax.set(ylabel="Glu35 protonated fraction", ylim=(-0.05, 1.05))
   curve = run.getTitrationCurve()
   charge_ax.plot(*zip(*sorted(curve.items())))
   charge_ax.axhline(0, color="grey", linestyle="--")
   charge_ax.set(xlabel="pH", ylabel="Net charge (e)")
   plt.show()

The upper midpoint estimates a site pKa. The lower zero crossing
estimates the isoelectric point (pI). ``getTotalProtonationCurve()``
instead returns the mean protonated fraction across sites.

.. testcode::

   pi = run.getIsoelectricPoint()
   if isinstance(pi, tuple):
       boundary, direction, charge = pi
       print("below" if direction == "-" else "above", boundary)
   else:
       print(0 < pi < 14)

.. testoutput::

   True

Charge and pI require all sites and sequence metadata. If the result is a
limit, extend the grid in the indicated direction. You can
:doc:`reuse saved energies <../usage/replay>` without solving PB again.
