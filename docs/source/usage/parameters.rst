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

   DelPhi number of grid points per side of the cubic lattice.
    
.. object:: epssol=80.0 (float)

   Solvent dielectric to be used in the PB calculations.

.. object:: relpar=0.75 (float)

   DelPhi relaxation parameter in non-linear iteration convergence process.
   
.. object:: relfac=0.75 (float)

   DelPhi spectral radius.
   
.. object:: nonit=0 (float)

   DelPhi number of non-linear iterations.

.. object:: nlit=500 (int)

   DelPhi maximum number of linear iterations in the coarse focusing stage.

.. object:: nlit_fine=500 (int)

   DelPhi maximum number of linear iterations in the finest runs: the focused
   stage, the model compounds and the single-stage runs. A run stops at this
   limit even if :py:data:`convergence` has not been reached, so raise it when
   the DelPhi logs end at exactly this iteration count.
   
.. object:: convergence=1e-4 (float)

   DelPhi convergence threshold for maximum change of potential.
    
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

.. object:: bndcon=4 (int)

   :allowed values: (1, 2, 3, 4)

   DelPhi type of boundary condition.

   1. Zero
   2. Dipolar
   3. Focusing
   4. Coulombic
		    
.. object:: precision='single' (str)

   :allowed values: ('single', 'double')

   Precision of the compiled DelPhi version being used.

.. object:: pb_solver='delphi4py' (str)

   :allowed values: ('delphi4py', 'ngpb_lite')

   Poisson-Boltzmann solver.

   1. delphi4py: finite differences solver (DelPhi) with focusing.
   2. ngpb_lite: finite elements solver on an adaptive octree mesh
      (`NextGenPB Lite <https://github.com/concept-lab/NextGenPB/tree/nextgenpb-lite>`_),
      which does not use focusing. See :ref:`ngpb-lite`.

.. object:: ngpb_mesh='local' (str)

   :allowed values: ('local', 'octree')

   Only used when :py:data:`pb_solver` is ngpb_lite.

   1. local: only a box of :py:data:`gsize` - 1 grid spacings around the titrating
      site is meshed with a spacing of 1/:py:data:`scaleM`.
   2. octree: the whole molecule is meshed with that spacing. It is considerably
      slower for large proteins and gives similar pKas.

.. _ngpb-lite:

Using ngpb-lite
~~~~~~~~~~~~~~~

ngpb-lite must be installed separately, see :doc:`/getting_started/installation`.
The following parameters have a different meaning or are ignored when
:py:data:`pb_solver` is ngpb_lite:

* :py:data:`scaleM` sets the finest mesh spacing, and :py:data:`gsize` the size
  of the refined box when :py:data:`ngpb_mesh` is local. The refined box cannot be
  arbitrarily small compared to the molecule (lysozyme with a spacing of 0.24 A
  needs :py:data:`gsize` >= 65), otherwise PypKa stops with an error.
* :py:data:`scaleP`, :py:data:`bndcon`, :py:data:`convergence`, :py:data:`nlit`,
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
   This setting is independent of the DelPhi ``convergence`` parameter.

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
    
