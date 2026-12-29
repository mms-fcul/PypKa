Choosing the dielectric and solver
==================================

The Poisson–Boltzmann (PB) model represents the solute and solvent as
regions of different dielectric response. The molecular surface, atomic
radii and charge distribution determine the boundary and the electrostatic
cost of placing charge near it. A change in a buried site's environment
can affect its desolvation penalty as well as its interactions with
nearby charges. The resulting pKa shift need not have a predictable sign.

Which dielectric?
-----------------

For a **single experimental structure**, start with ``epsin = 20`` and
``epssol = 80``. The internal dielectric is an effective parameter:
it partly accounts for response missing from a fixed conformation.
It is not a measured local permittivity for each residue. Match the
temperature and ionic strength to the experiment when possible.

For **constant-pH molecular dynamics (CpHMD)**, follow the complete
protocol used for the trajectory. Some protocols use ``epsin = 2``
because part of the structural response is sampled explicitly. Setting
this value alone does not run CpHMD or select a compatible charge set.
Do not transfer the static-structure error estimates to that setting.

.. figure:: dielectric.svg
   :alt: RMSE falls from 1.2704 at dielectric 5 to 1.0921 at 15 and 1.0924 at 20, then rises to 1.1152 at 40.
   :width: 100%

   V3 development sweep: 104 structures at each setting. Errors use the
   same 555 measurements from 87 proteins at all eight settings.

The 15 and 20 results nearly coincide on the eight-way intersection.
At 15, 570 of 575 eligible measurements had a numeric prediction; at
20, 572 did. On the **570 sites shared by just those two settings**,
RMSE was 1.208 at 15 and 1.171 at 20. This is why the default remains
20, not evidence for a universal optimum. The comparison used the
:doc:`v3 benchmark protocol <../development/benchmark>` with only
``epsin`` varied. It is a sensitivity analysis, not an independent test
of a parameter chosen on this dataset.

Which solver?
-------------

**Soluble proteins, linearized PB:** use NextGenPB Lite. Its graded mesh
is fine near the titrating site and coarser farther away. It does not
use DelPhi focusing. At ``scaleM = 4`` the finest spacing is 0.25 Å.
Switching to ``ngpb_mesh = local`` with ``gsize = 81`` puts 80 intervals
of that spacing in a 20 Å box. This changes the extent of refinement,
not the finest spacing.

**Periodic boundaries or nonlinear PB:** select licensed DelPhi
explicitly. For nonperiodic focusing, the coarse grid supplies the
boundary potential for the finer calculation. If the outer box clips
the protein, a tighter iteration threshold cannot restore the missing
coverage. Adaptive focusing adds a coarser stage when needed while
retaining the fine spacing.

Keep charge and radius tables fixed when comparing solvers. See
:doc:`../usage/parameters` for mesh-specific controls and
:doc:`convergence` for a protocol that separates these effects.
