Input Parameters
=================================

============================
General Parameters
============================

.. object:: structure (str)

   :optional: No

   The input filename in Protein Data Bank or GROMACS formats

.. object:: ncpus (int)

   :optional: No

   Maximum worker count. ``-1`` selects the physical CPU count. ``1`` runs
   serially. DelPhi uses separate processes for tautomers. Interaction
   blocks and Monte Carlo pH values use threads with shared read-only
   inputs. Small interaction workloads run serially.

.. object:: ionicstr (float)

   :optional: No

   Ionic strength of the medium

.. object:: ffinput='GROMOS' (str)

   :allowed values: ('GROMOS', 'AMBER', 'CHARMM')

   Forcefield of the input :py:data:`structure`. GROMOS is
   also valid for experimentally obtained strucutures
		    
.. object:: ffID='G54a7' (str)

   :allowed values: ('G54A7')
      
   For the time being, only GROMOS54a7 based charged and radii are
   allowed.  In the future more forcefields will be added.
		    

.. object:: sites='all' (str)

   CLI example::

       sites_A = 1N, 18, 35, 48, 66, 129C

   API example::

       sites = {'A': ('1N', '18', '35', '48', '66', '129C')}
       if __name__ == "__main__":
           Titration(parameters, sites=sites)

.. object:: clean_pdb=True (boolean)

   The input :py:data:`structure` files are preprocessed with
   PDB2PQR. To skip this step set :py:data:`clean_pdb` to False.
	     
   CLI Syntax: yes or no

.. object:: preserve_heavy_atoms=True (boolean)

   During PDB2PQR preparation, skip debumping and prevent His, Asn and
   Gln side-chain flips. Missing atoms are still repaired. Set to False
   to allow debumping and, when hydrogen optimization is enabled, flips.
   
   
============================
Poisson-Boltzmann Parameters
============================

.. object:: epsin (float)

   :optional: No

   Internal dielectric to be used in the PB calculations.

.. object:: pbc_dimensions (int)

   :optional: No
   :allowed values: (0, 2)

   Number of dimensions with periodic boundaries. Use 0 for solvated
   proteins and 2 for lipidic systems.

.. object:: gsize=81 (int)

   DelPhi number of grid points per side of the cubic lattice. All focusing
   stages and the model compounds use the same odd grid size, which adaptive
   focusing never changes.

.. object:: adaptive_focusing=True (boolean)

   For non-periodic DelPhi focusing (``bndcon = 3``) without grid truncation,
   PypKa makes sure that the outer grid covers the whole molecule, including
   atomic radii, from every selected site centre. The side length in angstroms
   is ``(gsize - 1) / scale``.

   If the molecule exceeds :py:data:`grid_fill` of the grid at
   :py:data:`scaleP`, PypKa prepends a coarser stage. Its scale is 0.5 grid
   points per angstrom, or lower if the molecule needs a wider grid. The final
   two stages keep the configured scales, with ``scaleM > scaleP``. A molecule
   that would need less than 0.1 grid points per angstrom is an error, and
   requires a larger :py:data:`gsize`.

   For example, a site 100 angstroms from the farthest molecular edge along
   an axis needs an outer scale of 0.36 at the defaults. The three boxes are
   222, 80 and 20 angstroms wide, at scales 0.36, 1 and 4 respectively.

   Set ``adaptive_focusing = False`` to keep a fixed two-stage calculation.
   In that case make sure the coarse grid covers the molecule.

.. object:: grid_fill=0.9 (float)

   Maximum fraction of the outer grid's half-width occupied along any axis
   from a site centre, in the interval (0, 1]. Only used for adaptive focusing.

.. object:: epssol=80.0 (float)

   Solvent dielectric to be used in the PB calculations.

.. object:: relpar=0.75 (float)

   DelPhi relaxation parameter in non-linear iteration convergence process.
   
.. object:: relfac=0.75 (float)

   DelPhi spectral radius.
   
.. object:: nonit=0 (float)

   DelPhi number of non-linear iterations.

.. object:: nlit=500 (int)

   DelPhi maximum number of linear iterations in the coarser focusing stages.

.. object:: nlit_fine=500 (int)

   DelPhi maximum number of linear iterations in the finest runs: the last
   focusing stage, the model compounds and the single-stage runs. A run stops at this
   limit even if :py:data:`convergence` has not been reached, so raise it when
   the DelPhi logs end at exactly this iteration count.
   
.. object:: convergence=1e-4 (float)

   NextGenPB Lite uses this threshold for the 1-norm of the residual.
   DelPhi uses it for the maximum change in potential. The same value
   does not imply equivalent numerical accuracy across solvers.
    
.. object:: scaleM=4 (float)

   DelPhi reciprocal of one grid spacing for the finer grid.
    
.. object:: scaleP=1 (float)

   DelPhi reciprocal of one grid spacing for the coarse grid used in the focusing step.
    
.. object:: slice=0.05 (float)

   Only used when :py:data:`pbc_dimensions` is 2. Fraction of the
   exterior of the lipid bilayer to be replicated with periodic
   boundary conditions.
   
.. object:: pbx=False (boolean)

   DelPhi periodic boundary conditions for the x edge of the grid

.. object:: pby=False (boolean)

   DelPhi periodic boundary conditions for the y edge of the grid

.. object:: bndcon=3 (int)

   :allowed values: (1, 2, 3, 4)

   DelPhi type of boundary condition.

   1. Zero
   2. Dipolar
   3. Focusing
   4. Coulombic
		    
.. object:: precision='single' (str)

   :allowed values: ('single', 'double')

   Precision of the compiled DelPhi version being used.

.. object:: pb_solver='ngpb_lite' (str)

   :allowed values: ('delphi4py', 'ngpb_lite')

   Poisson-Boltzmann solver.

   1. ngpb_lite (default): finite elements solver on an adaptive octree mesh
      (`NextGenPB Lite <https://github.com/concept-lab/NextGenPB/tree/nextgenpb-lite>`_),
      which does not use focusing. See :ref:`ngpb-lite`.
   2. delphi4py (optional): finite differences solver (DelPhi) with focusing.
      Required for periodic boundaries or nonlinear PB. See :doc:`/getting_started/installation`.

.. object:: ngpb_mesh='graded' (str)

   :allowed values: ('graded', 'local', 'octree')

   Only used when :py:data:`pb_solver` is ngpb_lite.

   1. graded: the mesh spacing is 1/:py:data:`scaleM` within 4 A of the atoms of the
      titrating site that are charged in any of its tautomers, twice that within 8 A,
      four times that within 12 A, and at most 2 A in the rest of the molecule. These
      distances are 2, 4 and 8 A for the model compounds. It is about three times
      faster than local, with equivalent pKas.
   2. local: only a box of :py:data:`gsize` - 1 grid spacings around the titrating
      site is meshed with a spacing of 1/:py:data:`scaleM`.
   3. octree: the whole molecule is meshed with that spacing. It is considerably
      slower for large proteins and gives similar pKas.

.. _ngpb-lite:

Using ngpb-lite
~~~~~~~~~~~~~~~

The following parameters have a different meaning or are ignored when
:py:data:`pb_solver` is ngpb_lite:

* :py:data:`scaleM` sets the finest mesh spacing. :py:data:`gsize` is only used when
  :py:data:`ngpb_mesh` is local, as the size of the refined box. The refined box cannot be
  arbitrarily small compared to the molecule (lysozyme with a spacing of 0.24 A
  needs :py:data:`gsize` >= 65), otherwise PypKa stops with an error.
* :py:data:`scaleP`, :py:data:`bndcon`, :py:data:`nlit`,
  :py:data:`relfac`, :py:data:`relpar`, :py:data:`pbx`, :py:data:`pby`,
  :py:data:`precision` and :py:data:`nanoshaper` are ignored.
  The molecular surface is always computed by NanoShaper (SES, probe radius 1.4 A).
* Only the linearized Poisson-Boltzmann equation is solved
  (:py:data:`nonit` must be 0) and :py:data:`pbc_dimensions` must be 0.


============================
Monte Carlo Parameters
============================
.. object:: seed (int)

   Seed for the MC random generator

.. object:: mcsteps=200000 (int)

   Number of sampling steps per pH, excluding equilibration. With adaptive
   stopping enabled this is a hard upper limit.

.. object:: mc_convergence='balanced' (str)

   By default, ``balanced`` (0.004) enables early stopping. Other modes
   are ``conservative`` (0.003) and ``fast`` (0.005). The three numeric
   targets are also accepted. Set ``mc_convergence = disabled`` to run
   exactly ``mcsteps`` samples per pH as in earlier versions.

   Each pH uses non-overlapping batches of 2,500 samples to estimate the
   standard error of every site protonation and tautomer probability.
   Checks start at 50,000 samples and repeat every 5,000. Three consecutive
   checks with all estimates at or below the target allow stopping, no
   earlier than 60,000 steps. Probabilities use the actual sample count,
   available as ``calculation.mc_steps_by_ph`` in Python.

   A small estimated error does not guarantee mixing or bound pKa error.
   This setting is independent of the PB solver's ``convergence`` parameter.

.. object:: pH='0,14' (str)

   pH value of the calculation. It can be a single value or a range.
	  
   CLI syntax:
	  
   pH = 0, 14

   
   API syntax:
   
   'pH': '0, 14'


.. object:: pHstep=0.25 (float)

   For a pH range, sampling starts at the lower bound and stops at the
   first step at or above the upper bound. A requested structure at an
   intermediate pH adds a sample. Interpolation uses the actual spacing
   between consecutive samples.
    
