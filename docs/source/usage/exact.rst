Exact enumeration for small systems
===================================

Use ``exact_mc`` to check Monte Carlo estimates against equilibrium
probabilities without sampling. Pass the output of ``prepare_mc`` and a
single pH. For example, a two-state site with pKa 4 at pH 5::

    import math
    from pypka.mc.mc import prepare_mc
    from pypka.mc.exact import exact_mc

    prepared = prepare_mc(
        [2], [[-4 * math.log(10), 0]], [[1, 0]],
        [[0, 0], [0, 0]], [[0, 1]], couple_min=1.0,
    )
    result = exact_mc(prepared, 5.0, max_configurations=100)
    print(result.mean_occupancy[0])  # approximately 1/11

.. raw:: html
   :file: ../figures/exact.html

Energies and interactions are already in units of kT. Each occupied
proton adds ``ln(10) * pH`` to the reduced energy. Every distinct site
pair contributes once through the interaction lookup, regardless of
the coupled-move threshold.

``configurations`` lists zero-based state indices in site order, with
the last site changing fastest. ``log_weights`` gives the negative
reduced energies, ``log_partition`` the natural log of the sum of
weights, and ``probabilities`` the normalized joint probabilities.
``state_probabilities`` contains one marginal distribution per site
with zero padding; ``mean_occupancy`` gives site protonation averages.

The product of the site state counts grows exponentially. A positive
integer ``max_configurations`` (default 100,000) limits that product.
Larger systems raise ``ValueError`` before enumeration, without falling
back to sampling. Memory grows with the number of configurations times
the number of sites.
