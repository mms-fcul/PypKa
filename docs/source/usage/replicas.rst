Comparing Monte Carlo seeds
===========================

Use ``run_replicas`` to measure how much sampling results vary across
seeds for the same :doc:`saved energies <replay>`. For example::

    from pypka.mc.replicas import run_replicas

    parameters = dict(structure="examples/API/4lzt.pdb", epsin=20, ionicstr=0.1,
                      pbc_dimensions=0, ncpus=1, pH="5,9", pHstep=0.1,
                      load_mc_energies="energies.json")
    report = run_replicas(parameters, seeds=[11, 23, 37])
    for site in report["sites"]:
        print(site["site_id"], site["pka"])
    for run in report["runs"]:
        print(run["seed"], run["mc_diagnostics"])

.. raw:: html
   :file: ../figures/replicas.html

Look at His15 in ``report["sites"]``. The three estimates agree to
within 0.01 pKa here. The spread measures sensitivity to sampling
with the same energies; all three runs share the same structural and
electrostatic assumptions.

Supply an ordered sequence of at least two distinct signed 32-bit Python
integers. These replace any single ``seed`` setting. The helper loads the
JSON or NPZ file (or ``load_mc_energies_dict``) once, then runs each seed
in sequence using the usual sampling and stopping settings. Omit output
paths: the helper rejects them and returns a JSON-serializable dictionary.

Each site's ``samples`` list gives the sampled protonation
(``sampled_protonation``) and a ``tautomer_probabilities`` entry per valid
state, including the reference state, at each pH. Each summary contains
``values`` in seed order, ``count``, ``mean`` and the between-run sample
standard deviation (``stdev``, divisor ``count - 1``). Runs have equal
weight even if they stop at different steps. ``pka`` summarizes the first
half-occupancy crossing per run. Missing crossings appear as ``None`` and
are excluded from the statistics. The mean requires one observed value
and the standard deviation requires two; otherwise they are ``None``.

``runs`` contains each seed and its per-pH :doc:`diagnostics`. Check for
capped runs and missing crossings before interpreting the spread. Agreement
across seeds does not establish convergence or measure model uncertainty.
