PDBx/mmCIF input
================

Set ``structure`` to a ``.cif`` or ``.mmcif`` file, for example::

    from pypka import Titration

    calculation = Titration(dict(structure="protein.cif", epsin=15,
                                 ionicstr=0.1, pbc_dimensions=0, ncpus=1))

Use the author chain IDs and residue numbers when selecting sites. PypKa
prefers ``auth_*`` identifiers for chains, residues and atoms, falling back
to the corresponding ``label_*`` values when missing. It preserves insertion
codes. Only the first model encountered in ``_atom_site`` is used. Each
residue keeps shared atoms and alternate location ``A`` if present, otherwise
the alphabetically first alternate location, regardless of occupancy.

PypKa converts coordinates to PDB before processing. This requires one
coordinate table, single-character chains and insertion codes, residue
numbers from -999 to 9999, residue names up to three characters, atom names
up to four characters and at most 99,999 selected atoms. PypKa rejects
colliding residue or atom identifiers and values that overflow PDB columns
instead of silently truncating them. The conversion does not transfer
metadata or generate biological assemblies.
