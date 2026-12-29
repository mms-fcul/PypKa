PypKa
=====

Predict how a protein's charge changes with pH. PypKa combines
Poisson–Boltzmann electrostatics and Monte Carlo sampling to estimate
site pKa values, protonation states and titration curves.

.. grid:: 1 2 2 2
   :gutter: 3

   .. grid-item-card:: Run your first calculation
      :link: getting_started
      :link-type: doc

      Install PypKa and predict pKa values for lysozyme from the
      command line or Python.

   .. grid-item-card:: Prepare a simulation
      :link: getting_started/example_structureoutput
      :link-type: doc

      Choose a pH and write a structure with protonation states
      assigned for molecular dynamics.

   .. grid-item-card:: Understand a prediction
      :link: getting_started/features
      :link-type: doc

      See how structure preparation, electrostatics and sampling
      affect the result.

   .. grid-item-card:: Compare with experiment
      :link: development/benchmark
      :link-type: doc

      Read the PKAD-R results, check site coverage and repeat a
      benchmark with your checkout.

**Moving from v2?** Read the :doc:`migration guide <getting_started/migration>`
before comparing predictions. **No local installation?** Try the
:doc:`web server <webserver>`.

.. toctree::
   :hidden:
   :maxdepth: 2
   :caption: Using PypKa

   getting_started
   tutorials
   webserver

.. toctree::
   :hidden:
   :maxdepth: 2
   :caption: Science

   Scientific background <getting_started/features>
   Validation and performance <development/benchmark>

.. toctree::
   :hidden:
   :maxdepth: 2
   :caption: Reference

   usage
   pypka
   development
   useful

How to cite PypKa
-----------------

Reis, P. B. P. S., Vila-Viçosa, D., Rocchia, W. & Machuqueiro, M.
`PypKa: A Flexible Python Module for Poisson–Boltzmann-Based pKa Calculations
<https://doi.org/10.1021/acs.jcim.0c00718>`_. *J. Chem. Inf. Model.*
**60**, 4442–4448 (2020).

.. dropdown:: Copy BibTeX

   .. code-block:: bibtex

      @article{reis2020jcim,
        author = {Reis, Pedro B. P. S. and Vila-Viçosa, Diogo and Rocchia, Walter and Machuqueiro, Miguel},
        title = {PypKa: A Flexible Python Module for Poisson–Boltzmann-Based pKa Calculations},
        journal = {Journal of Chemical Information and Modeling},
        volume = {60},
        number = {10},
        pages = {4442--4448},
        year = {2020},
        doi = {10.1021/acs.jcim.0c00718}
      }

PypKa is available on `GitHub <https://github.com/mms-fcul/PypKa>`_
under the LGPL-3.0 license. Report problems in the
`issue tracker <https://github.com/mms-fcul/PypKa/issues>`_.
