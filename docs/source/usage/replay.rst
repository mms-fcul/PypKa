Replaying saved Monte Carlo energies
====================================

From the repository root, save electrostatic energies during the first run.
To sample another pH grid without repeating electrostatics, supply the
same required parameters and replace ``save_mc_energies`` with
``load_mc_energies`` pointing at that file. For example::

    from pypka import Titration

    parameters = dict(structure="examples/API/4lzt.pdb", epsin=20, ionicstr=0.1,
                      pbc_dimensions=0, ncpus=1)
    original = Titration(dict(parameters, save_mc_energies="energies.json"))
    replay = Titration(dict(parameters, load_mc_energies="energies.json",
                            pH="5,9", pHstep=0.1))
    print(len(replay.results.samples))  # 41 pH points instead of 57

.. raw:: html
   :file: ../figures/grid.html

A narrower grid may omit transitions. To estimate sampling variability
on this grid, continue with :doc:`replicas`.

The Python API also accepts a decoded JSON object via
``load_mc_energies_dict``. Use the ``.npz`` extension for compressed
storage: the interaction matrix is a numeric NumPy array and ``metadata``
is the remaining JSON document. Loading does not require pickle.

Version 1 keeps the original JSON energy arrays and ``all_sites`` labels.
The ordered ``sites`` records include chain, original residue number,
insertion code, terminal identity, and internal numbering. ``provenance``
describes the original PypKa version, force field, temperature, and selected
DelPhi settings; ``mc`` records settings for the saved sweep. Replay uses
the requested sampling settings, not the recorded ones. Changing PB
parameters on replay does **not** recompute the energies.

Unversioned files remain usable for pKa and protonation estimates.
Charge curves and pI require sequence metadata from an all-sites run;
without it these operations raise ``ValueError``. Saving a legacy replay
does not recover missing metadata or the original PB settings.
