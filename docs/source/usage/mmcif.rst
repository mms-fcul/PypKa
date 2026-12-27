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

PypKa builds a Gemmi model from one nonempty ``_atom_site`` table.
``_atom_site.id`` is optional. Only ``ATOM`` records participate in
preparation. PypKa does not generate biological assemblies.
``getTitrableSites`` reads the model directly without writing a PDB.

Author identifiers
------------------

Use the original identifiers for multi-character chains and large residue
numbers, for example ``sites_XY = 10001`` in a parameter file or::

    from pypka import SiteID, Titration

    calculation = Titration(
        dict(structure="protein.cif", ncpus=1),
        sites={"XY": [SiteID("XY", 10001)]},
    )

Author chain IDs can contain ASCII letters, digits, underscores, dots and
hyphens. Insertion codes must be single letters or digits. Use ``SiteID``
for ambiguous insertion codes. Structured results, saved-energy replay
and the preparation report use author site identities. The report also
records ``chain_aliases`` (author to local) and ``insertions`` (local
residue key to author number and insertion code, grouped by author chain).

Preparation limits
------------------

PDB2PQR and solver inputs still use fixed-width records. For these stages
PypKa reserves existing single-character chains and assigns unused ASCII
letters or digits to longer ones. Each chain has 4,999 local residue keys,
leaving room for terminal sites. Atom names are limited to four characters
and residue names to three. Coordinates must fit the PDB coordinate fields.
The 99,999 atom serial limit applies to fixed-width preparation and output,
including added atoms, but not to native site discovery.

PypKa rejects collisions, exhausted identifier space and incompatible
``structure_output`` or ``save_pdb`` requests rather than silently writing
substitute identifiers. Use JSON or CSV for results with long identifiers.
