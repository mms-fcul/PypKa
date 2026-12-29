:html_theme.sidebar_secondary.remove:

PypKa
=====

.. toctree::
   :hidden:
   :maxdepth: 3

   Getting started <getting_started>
   Tutorials <tutorials>
   Science <getting_started/features>
   Reference <usage>
   Development <development>

PypKa predicts residue pKa values and protonation states from protein
structures. Its :doc:`Python API <pypka>` and :doc:`command line <usage>`
combine Poisson–Boltzmann electrostatics with Monte Carlo sampling.

.. raw:: html
   :file: figures/explore.html

.. container:: notebook-links

   :doc:`Install PypKa <getting_started/installation>` ·
   :doc:`First calculation <getting_started/example_basic>` ·
   :doc:`Explore the curves <tutorials>` ·
   :doc:`Run online <webserver>`

Working with PypKa
-------------------

.. tab-set::

   .. tab-item:: Python

      .. code-block:: python

         from pypka import Titration

         run = Titration({"structure": "examples/API/4lzt.pdb", "ncpus": 1})
         for site in run.results.sites:
             print(site.site_id, site.pka)

   .. tab-item:: Command line

      .. code-block:: bash

         pypka validate examples/API/4lzt.pdb
         pypka predict examples/API/4lzt.pdb --workers 4 --json results.json

The :doc:`tutorials <tutorials>` follow the calculation from site selection
to a protonated structure. See the :doc:`scientific background
<getting_started/features>` for the model assumptions.

.. dropdown:: Cite PypKa

   Reis et al. *J. Chem. Inf. Model.* **60**, 4442–4448 (2020).
   `DOI: 10.1021/acs.jcim.0c00718 <https://doi.org/10.1021/acs.jcim.0c00718>`_

   .. code-block:: bibtex

      @article{reis2020jcim,
        author = {Reis, Pedro B. P. S. and Vila-Viçosa, Diogo and Rocchia, Walter and Machuqueiro, Miguel},
        title = {PypKa: A Flexible Python Module for Poisson–Boltzmann-Based pKa Calculations},
        journal = {Journal of Chemical Information and Modeling},
        volume = {60}, number = {10}, pages = {4442--4448}, year = {2020},
        doi = {10.1021/acs.jcim.0c00718}
      }
