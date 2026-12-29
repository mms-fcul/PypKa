Your first prediction: lysozyme
===============================

Which of the two catalytic residues in hen egg-white lysozyme, Glu35 or
Asp52, stays protonated to a higher pH? Use the bundled lysozyme structure
to compare them **in the presence of the other titratable sites**.

.. raw:: html
   :file: ../figures/pair.html

Run from the repository root after :doc:`installation`. The bundled
``4lzt.pdb`` has **6RT3** in its PDB header. Use that file to reproduce
the plots here. With Pixi, prefix each command with ``pixi run``.
For a different input, try the `Colab notebook
<https://colab.research.google.com/github/mms-fcul/PypKa/blob/py39-py314-support-3.0.0a1/examples/notebook/pypka.ipynb>`_.

Command line
------------

.. code-block:: bash

   pypka doctor
   pypka validate examples/API/4lzt.pdb
   pypka predict examples/API/4lzt.pdb --workers 4 --json results.json --manifest run.json

``doctor`` checks dependencies. ``validate`` prepares the input without
running electrostatics or sampling. Review the disulfide messages:
those cysteines are not modelled as independent titrating thiols.
``predict`` then samples pH 0 to 14 in steps of 0.25.

Look for these rows in the terminal (illustrative v3 results, not
experimental measurements)::

   Chain  Site   Name      pK
      A     35    GLU     4.49
      A     52    ASP     3.32

Glu35 has the higher predicted midpoint. Do not interpret the number
of decimal places as an uncertainty estimate.

Python
------

Use one worker for a notebook. In a parallel script, put the calculation
inside ``if __name__ == "__main__":`` so worker imports do not start a
second calculation.

.. testcode::

   from pypka import SiteID, Titration

   params = {"structure": "examples/API/4lzt.pdb", "ncpus": 1, "progress": False}
   calculation = Titration(params)
   results = calculation.results
   sites = {site.site_id: site for site in results.sites}
   glu = sites[SiteID("A", 35)]
   asp = sites[SiteID("A", 52)]
   print(glu.pka > asp.pka)

.. testoutput::

   True

Use the chain, original residue number and, where applicable, insertion
code or terminal identity. The N-terminus of residue 1 and its lysine side
chain are distinct sites. See :doc:`../usage/mmcif` for author numbering.

Reading the result
------------------

* ``site.pka`` is the first interpolated half-protonation crossing.
  ``site.transitions`` lists all crossings. Inspect the curve if there
  are several; one midpoint can hide coupled behaviour.
* ``Not In Range`` (Python ``None``) means no crossing was found.
  It does not mean zero. Check the sampled populations and pH range.
* A site absent from the result is a different problem. Inspect the
  selection and ``calculation.preprocessing_report`` before changing pH.

.. toctree::
   :maxdepth: 1

   populations
   selection
   ../usage/cli
