Command line, exports and troubleshooting
==========================================

Choose an input
---------------

``pypka predict protein.cif`` selects all sites with one worker. Replace
the structure path with ``--settings parameters.dat`` for a
:doc:`settings file <../getting_started/example_full>`. The legacy
``pypka parameters.dat`` syntax also reads a file. Relative paths start
at the working directory. Use ``pypka predict --help`` for all options.

.. code-block:: bash

   pypka validate --settings parameters.dat --strict
   pypka predict --settings parameters.dat --workers 4 --ph 4,10 \
       --json results.json --csv samples.csv --manifest run.json

``--workers`` and ``--ph`` override the file. ``--ph 7`` samples only one
pH, not a full titration. ``--quiet`` hides progress and summaries, not
warnings. Input and calculation failures return a nonzero exit status.

Choose an output
----------------

.. raw:: html
   :file: ../figures/export.html

.. list-table::
   :header-rows: 1

   * - Export
     - Use it for
     - Missing numbers
   * - ``--json``
     - Site identities, transitions, probabilities and per-pH results
     - ``null``
   * - ``--csv``
     - One row per site **and pH**; don't count repeated pKas as independent sites
     - Empty field
   * - ``--manifest``
     - :doc:`Settings, file identities and sampling diagnostics <manifest>`
     - Not a replacement for the input structure

Use distinct, new file paths. JSON results are **not** a replay file.
Use ``save_mc_energies`` for :doc:`resampling <replay>`.

Troubleshooting
---------------

* **Unknown option:** run ``validate --strict`` to catch misspellings.
  Use the exact case of the keys in :doc:`parameters`.
* **Solver unavailable:** run ``pypka doctor`` in the same environment.
  Installing DelPhi does not select it. See :doc:`../getting_started/installation`.
* **Missing site:** check chain IDs, insertion codes, disulfides and
  preparation exclusions. Use ``--debug`` to retain the temporary workspace
  and see a traceback. Use separate processes for concurrent calculations.
* **No crossing:** inspect the sampled range before expanding it. A
  single-pH structure run is not a pKa estimate.
* **Sampling capped:** inspect :doc:`diagnostics` and compare
  :doc:`independent seeds <replicas>` before increasing ``mcsteps``.
