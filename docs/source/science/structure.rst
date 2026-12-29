Structure preparation and limitations
=====================================

Before computing energies
-------------------------

**Choose the assembly.** A salt bridge across a subunit interface may be
missing from an isolated chain. Conversely, a crystal neighbour need not
be part of the solution assembly. PypKa does not generate biological
assemblies from :doc:`mmCIF <../usage/mmcif>`. Check chain identities,
missing segments and termini against the experimental construct.

**Check the chemical environment.** Inspect disulfides, metal centres,
ligands and modified residues near the site. A disulfide is not two
independent thiols. Do not assume that a molecule visible in the
deposited structure contributes charge to the model. In particular,
mmCIF preparation uses ATOM records, not arbitrary HETATM records.
Check the prepared input and charge tables before interpreting a shift.

**Inspect uncertain coordinates.** Occupancy describes the fraction
assigned to a crystallographic position; a B-factor describes positional
disorder or displacement. Neither is a protonation probability. For
mmCIF, alternate A is preferred when present, not necessarily the
highest-occupancy conformer. If the choice could change a hydrogen bond,
compare explicitly prepared alternatives rather than adjusting the
dielectric to compensate.

What the default preserves
--------------------------

PDB2PQR repairs missing atoms and adds hydrogens. With
``preserve_heavy_atoms = True``, PypKa skips steric debumping and holds
His, Asn and Gln during optimization to prevent side-chain flips. Other
hydrogen positions are optimized by default. This preserves the supplied
geometry of retained heavy atoms; it does not relax a clash or guarantee
that the deposited orientation is correct.

In the development comparison, retaining the deposited orientation
changed the prediction for 1YMB His119 from 2.36 to 5.56 (experiment
6.56). This example illustrates sensitivity to local geometry, not a
guarantee that disabling flips improves every site.

Inspect ``calculation.preprocessing_report`` for repaired atoms,
excluded sites and disulfide assignments. ``save_pdb`` writes the PB
input; ``structure_output`` writes a protonation assignment for a
specified pH. These are different structures.

What is not sampled
-------------------

MC explores discrete protonation and tautomeric states, not backbone
motion, side-chain repacking or solvent rearrangement. Buried groups,
large shifts and sites coupled to a conformational change deserve
particular scrutiny. More MC steps cannot repair an incorrect assembly.
When several conformations are plausible, report their sensitivity
separately. An arithmetic mean of snapshot pKas is not in general an
ensemble titration midpoint.
