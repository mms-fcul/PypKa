Scientific background
=====================

What does a reported pKa mean?
------------------------------

Consider a carboxyl group with two nearby hydrogen-bond partners. A
proton can occupy different positions even when the group's net charge
is unchanged. Treating the whole group as a single point charge misses
that distinction. PypKa samples both **protonation** (how many protons
are bound) and **tautomerism** (where they are bound).

At each pH, add the probabilities of the protonated states of a site.
The resulting fraction is its titration curve. PypKa interpolates where
this fraction crosses 0.5. That midpoint is a property of the site
**in this system**, not the dissociation constant of an isolated amino acid.

.. raw:: html
   :file: ../figures/his.html

For one independent transition, the Henderson–Hasselbalch estimate is

.. math::

   f_{\mathrm{H}} = \frac{1}{1 + 10^{\mathrm{pH} - \mathrm{p}K_a}}.

In a coupled system, protonating a neighbour can change the relative
energies of this site's states. The sampled curve need not follow the
single-transition equation. Use the sampled populations at the pH of
interest, not a curve reconstructed from the first crossing.

* **Several crossings:** inspect the full curve and repeat with different
  seeds. A shallow region near 0.5 can turn small sampling fluctuations
  into extra crossings. Coupling can also produce non-monotonic curves.
* **No crossing:** the site may remain predominantly in one state
  throughout the sampled range. Check both endpoints. A missing pKa is
  not evidence that the group is neutral.
* **No site:** inspect the preparation report. This is different from
  sampling a site and finding no transition.

From a structure to a titration curve
-------------------------------------

1. **Prepare the structure.** Identify titratable sites, add missing
   atoms and generate their allowed states. The input conformation
   determines burial, contacts and solvent accessibility.
2. **Compute intrinsic energies.** Compare a site's electrostatic
   solvation in the protein and a model compound. Combine the difference
   and the interaction with background charges with the microscopic
   reference pKa from the force-field tables. An intrinsic pKa is not
   the final coupled prediction.
3. **Compute pair interactions.** Store the interaction energy between
   states of different sites. Restricting the set of titrating residues
   changes which interactions can fluctuate during sampling.
4. **Sample the joint distribution.** At each pH, estimate populations
   by Monte Carlo (MC) instead of enumerating every possible combination.
   The same electrostatic energies can be :doc:`reused <../usage/replay>`
   for a different pH grid, but not for a different dielectric or structure.

In reduced units, let :math:`u_i` be a state's pH-independent energy,
:math:`n_i` its proton count relative to a reference and :math:`u_{ij}`
the pair energy. For a joint configuration :math:`s`, up to a common
additive constant,

.. math::

   U(s;\mathrm{pH}) / k_BT =
   \sum_i [u_i(s_i) + n_i(s_i)\ln(10)\,\mathrm{pH}]
   + \sum_{i<j} u_{ij}(s_i,s_j).

The probability is proportional to :math:`\exp(-U/k_BT)`. Higher pH
penalizes states with more bound protons. For a small state space,
:doc:`exact enumeration <../usage/exact>` checks MC sampling of this
distribution, not the physical assumptions used to build the energies.

.. toctree::
   :maxdepth: 1

   ../science/structure
   ../science/electrostatics
   ../science/convergence
   ../science/validation
   ../science/performance

For the underlying method, see `Reis et al. (2020)
<https://doi.org/10.1021/acs.jcim.0c00718>`_.
