Main Methods
============

.. py:function:: getTitrableSites(pdb)

   Find titratable sites in a PDB or mmCIF file. Returns a pair of dictionaries:
   site selectors by chain and residue names by chain and residue number.

.. py:class:: Titration

   Each calculation owns its configuration and results. Call
   ``getParameters()`` and ``getParametersDict()`` on the instance.
   The optional keyword-only ``mp_context`` argument accepts a context
   from ``multiprocessing.get_context()``, for example
   ``multiprocessing.get_context("spawn")``.
   The default is ``forkserver``, or ``spawn`` where it is not available, and does
   not change the application's global start method. This argument applies only to
   the Poisson-Boltzmann solver. The interaction
   and Monte Carlo kernels use threads rather than child processes.

   Iterating over a calculation yields its sites in calculation order.
   Each loop has an independent iterator, including nested loops.

   Use ``sites={"A": [SiteID("A", 42, "B")]}`` for insertion 42B,
   or ``SiteID("A", 42, terminal="CTR")`` for a terminus. Import
   ``SiteID`` from ``pypka``. Legacy integer and string selectors remain
   supported. Fixed states require explicit sites and cannot overlap them.

   ``preprocessing_report`` records the selection, accepted sites, excluded
   candidates and reasons, disulfide positions, insertion mappings, alternate
   locations and MODRES records in the PDB input, and heavy
   atoms repaired by PDB2PQR. It is ``None`` for saved-energy runs.
   Use ``progress=False`` in the parameters or ``--quiet`` on the CLI to
   suppress progress and result summaries. Warnings remain visible.
   ``strict=True`` or ``--strict`` rejects unknown parameters.

   .. py:method:: getParameters()

      Return the PypKa, DelPhi and Monte Carlo parameters as a string.

   .. py:method:: getTotalProtonationCurve()

      Return the sampled mean protonation across sites at each pH.

   .. py:method:: getTitrationCurve()

      Return net charge by pH. Requires all sites and sequence metadata.

   .. py:method:: getIsoelectricPoint()

      Return the pH at zero net charge, interpolating between neighboring
      samples if needed. Outside the sampled range the result is
      ``(boundary_pH, direction, charge)``. ``"-"`` means below the range;
      ``"+"`` means above it.

   .. py:attribute:: results

      A detached ``pypka.results.TitrationResults`` snapshot after Monte
      Carlo sampling. ``results.sites`` contains each site's original
      ``site_id`` (chain, residue number, insertion code, terminal), residue
      name, first ``pka``, all ``transitions`` and per-pH ``samples``.
      Each site sample includes sampled and analytical protonation,
      tautomer probabilities, the one-based most probable tautomer and
      zero-based final state. ``results.samples`` contains the mean
      protonation, net charge if available, sampling steps and
      ``mc_diagnostics`` per pH.
      ``isoelectric_point`` and ``isoelectric_point_limit`` reflect the
      requested pI calculation; call ``getIsoelectricPoint()`` before
      taking the snapshot to request it explicitly.

   .. py:method:: to_dict()
                  to_json(path=None)
                  to_csv(path=None)

      Available on both the calculation and its snapshot. Return plain
      Python data, JSON text, or CSV text respectively. An optional path
      also writes the text as UTF-8. CSV uses one row per site and pH;
      lists and diagnostics are JSON arrays and objects respectively.
      Missing numbers are ``None`` in Python,
      ``null`` in JSON and empty cells in CSV.

      .. code-block:: python

         results = calculation.results
         for site in results.sites:
             print(site.site_id, site.pka, site.transitions)
         results.to_json("results.json")
         results.to_csv("samples.csv")

.. py:class:: Titsite

   .. py:method:: getpKs()

      Return all detected half-occupancy crossings in sampling order,
      including repeated crossings. ``getpK()`` returns only the first,
      or ``None`` when no crossing was found. Zero is a valid pKa.

   .. py:method:: getSampledProt(pH)

      Return the Monte Carlo mean at an exact sampled pH, even without
      a pKa. Raises ``KeyError`` at unsampled pH values. The full sampled
      curve is available via ``site.getTitrationCurve()``.

   .. py:method:: getAnalyticalProt(pH)

      Estimate protonation at any pH from the first pKa using the
      Henderson-Hasselbalch equation. Returns ``None`` without a pKa.
      This estimate need not reproduce the sampled curve.

   .. py:method:: getAverageProt(pH)

      Legacy analytical estimate. Returns ``"pk Not In Range"`` without
      a pKa.

   .. py:method:: getProtState(pH)

      Return the state label and ``getAverageProt(pH)``. The label is
      ``"protonated"`` above 0.9, ``"deprotonated"`` below 0.1, and
      ``"undefined"`` otherwise, including when no pKa was found.
