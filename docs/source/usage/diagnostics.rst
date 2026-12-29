Monte Carlo diagnostics
=======================

After sampling, ``calculation.mc_diagnostics`` maps each pH to a dictionary.
For example, to inspect adaptive runs that exhausted their budget::

    for ph, info in calculation.mc_diagnostics.items():
        if info["status"] == "capped":
            print(ph, info["steps"], info["max_mcse"])

``steps`` excludes equilibration and matches ``calculation.mc_steps_by_ph``.
``status`` is ``fixed`` when adaptive stopping is disabled, ``converged``
after three consecutive successful checks, or ``capped`` when the budget
ran out before three passes. ``reached_cap`` is true whenever all
``mcsteps`` were used, including fixed runs and a third pass exactly at the
cap. Checks start at 50,000 steps and repeat every 5,000.

.. raw:: html
   :file: ../figures/steps.html

The earliest possible stop is 60,000 steps: the checks at 50,000,
55,000 and 60,000 must all pass. A run that takes longer can still
converge. Check ``status`` before interpreting the height of a bar.

``max_mcse`` is the largest estimated Monte Carlo standard error across
site protonation and individual state probabilities. ``limiting_site_index``
indexes ``list(calculation)`` from zero. ``limiting_state`` is either
``"protonation"`` or the zero-based local state index. Only one maximum
is reported in a tie.

Both modes use the sample standard deviation of non-overlapping batch
means divided by the square root of the number of complete 2,500-step
batches. A partial final batch contributes to the simulation results but
not to the error estimate. With fewer than two complete batches the error
and both limiting fields are ``None``. A small or zero estimate does not
guarantee mixing or bound the error in a predicted pKa.
