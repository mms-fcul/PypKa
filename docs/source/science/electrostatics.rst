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

For a sensitivity check, change only the internal dielectric and rerun
the electrostatics. Compare the same sites and note which transitions
leave the sampled pH range. Replaying stored energies cannot test a new
dielectric.

Which solver?
-------------

**Soluble proteins, linearized PB:** use NextGenPB Lite. Its graded mesh
is fine near the titrating site and coarser farther away. It does not
use DelPhi focusing. At ``scaleM = 4`` the finest spacing is 0.25 Å.
Switching to ``ngpb_mesh = local`` with ``gsize = 81`` puts 80 intervals
of that spacing in a 20 Å box. This changes the extent of refinement,
not the finest spacing.

.. raw:: html
   :file: ../figures/mesh.html

**Periodic boundaries or nonlinear PB:** select licensed DelPhi
explicitly. For nonperiodic focusing, the coarse grid supplies the
boundary potential for the finer calculation. If the outer box clips
the protein, a tighter iteration threshold cannot restore the missing
coverage. Adaptive focusing adds a coarser stage when needed while
retaining the fine spacing.

Keep charge and radius tables fixed when comparing solvers. See
:doc:`../usage/parameters` for mesh-specific controls and
:doc:`convergence` for a protocol that separates these effects.
