"""Python 3 PDB2PQR preparation with PypKa-compatible force-field names."""

from pathlib import Path

from pypka.clean.forcefield import FAMILIES
from pypka.clean.formats import new_pqr_line, normalize_records

_TERMINAL_PATCHES = {"NTER", "CTER", "GLYP", "PROP"}
# pdb2pqr 3.6, used with Python 3.9, only keeps the last three letters.
_TERMINAL_PATCHES |= {name[1:] for name in _TERMINAL_PATCHES}


def normalize_structure(source, destination, report):
    """Keep author numbering even when insertion offsets collide."""
    original = Path(source).read_text().splitlines()
    normalize_records(source, destination, replace_blank=False)
    identities = {}
    insertions = {}
    alternatives = set()
    modified = set()
    with open(destination) as stream:
        for line, normalized in zip(original, stream):
            if line.startswith("MODRES"):
                modified.add(line[12:27].strip())
            if not line.startswith("ATOM "):
                continue
            chain = line[21]
            author = int(line[22:26]), line[26].strip()
            number = int(normalized[22:26])
            if (
                normalized[26].strip()
                or identities.setdefault((chain, number), author) != author
            ):
                raise ValueError(f"Ambiguous residue numbering at {chain}:{author}")
            if author[1]:
                insertions.setdefault(chain, {})[number] = author
            if line[16].strip():
                alternatives.add((chain, *author, line[16]))
    report["alternate_locations"] = sorted(alternatives)
    report["modified_residues"] = sorted(modified)
    return insertions


def _repair_structure(source, report):
    # Import on demand: PB workers and saved-energy runs do not need PDB2PQR.
    from pdb2pqr import io
    from pdb2pqr.main import drop_water, is_repairable, setup_molecule

    fixed = Path(source).with_suffix(".fixed.pdb")
    normalize_records(source, fixed)
    records, _ = io.get_molecule(str(fixed))
    molecule, definition, _ = setup_molecule(
        drop_water(records), io.get_definitions(), None
    )
    molecule.set_termini()
    molecule.update_bonds()
    if is_repairable(molecule, False):
        if report is not None:
            report["repaired_atoms"] = [
                (residue.chain_id, residue.res_seq, name)
                for residue in molecule.residues
                for name in getattr(residue, "missing", ())
            ]
        molecule.repair_heavy()
    molecule.update_ss_bridges()
    return molecule, definition


def _protonate(molecule, optimize, preserve_heavy_atoms):
    from pdb2pqr import debump, hydrogens

    class BackboneDebump(debump.Debump):
        def debump_residue(self, residue, conflict_names):
            # PDB2PQR rotates atoms by distance from CA. Terminal atoms are
            # two bonds away but must not rotate with the side chain.
            backbone = {"OXT", "H2", "H3"}
            for atom in residue.atoms:
                if atom.name in backbone:
                    atom.refdistance = -1
            conflicts = [name for name in conflict_names if name not in backbone]
            return not conflicts or super().debump_residue(residue, conflicts)

    debumper = BackboneDebump(molecule)
    if not preserve_heavy_atoms:
        debumper.debump_biomolecule()
    molecule.add_hydrogens()
    if not preserve_heavy_atoms:
        debumper.debump_biomolecule()
    handler = hydrogens.HydrogenRoutines(debumper, hydrogens.create_handler())
    if optimize:
        handler.set_optimizeable_hydrogens()
        if preserve_heavy_atoms:
            # These PDB2PQR hydrogen optimizers can also flip the heavy atoms.
            molecule.hold_residues([
                (r.res_seq, r.chain_id, r.ins_code)
                for r in molecule.residues
                if r.name in ("HIS", "ASN", "GLN")
            ])
        handler.initialize_full_optimization()
    else:
        handler.initialize_wat_optimization()
    handler.optimize_hydrogens()
    handler.cleanup()
    # PypKa needs both imidazole hydrogens to enumerate histidine tautomers.
    molecule.set_hip()
    molecule.set_states()


def _apply_force_field(molecule, definition, family):
    from pdb2pqr.forcefield import Forcefield

    # PDB2PQR does not ship GROMOS or our AMBER and CHARMM atom aliases.
    tables = Path(__file__).parent / "tables"
    ff = Forcefield(
        family, definition, tables / f"{family}.DAT", tables / f"{family}.names"
    )
    atoms, _ = molecule.apply_force_field(ff)
    molecule.apply_name_scheme(ff)
    # CHARMM names some terminal atoms after the patch instead of the residue.
    for residue in molecule.residues:
        names = [atom.res_name for atom in residue.atoms]
        own = next((name for name in names if name not in _TERMINAL_PATCHES), None)
        for atom in residue.atoms:
            if own and atom.res_name in _TERMINAL_PATCHES:
                atom.res_name = own
    # A 5' terminal patch can remove P but leave its OP1/OP2 aliases.
    atoms = [
        atom
        for atom in atoms
        if atom.name not in ("OP1", "OP2", "O1P", "O2P") or atom.residue.has_atom("P")
    ]
    if family == "GROMOS":
        # PypKa excludes proline N-termini; its PRO tables have no amide H.
        atoms = [
            atom
            for atom in atoms
            if not (atom.res_name == "PRO" and atom.name in ("H", "H1", "H2", "H3"))
        ]
    if not atoms:
        raise ValueError(f"No atoms matched the {family} preparation tables")
    return atoms


def prepare_structure(
    source, output, family, optimize=True, report=None, *, preserve_heavy_atoms=True
):
    family = family.upper()
    if family not in FAMILIES.values():
        raise ValueError(f"Unsupported preparation force field: {family}")
    molecule, definition = _repair_structure(source, report)
    _protonate(molecule, optimize, preserve_heavy_atoms)
    atoms = _apply_force_field(molecule, definition, family)
    with open(output, "w") as stream:
        for i, atom in enumerate(atoms, 1):
            stream.write(
                new_pqr_line(
                    i,
                    atom.name,
                    atom.res_name,
                    atom.res_seq,
                    atom.x,
                    atom.y,
                    atom.z,
                    atom.ffcharge,
                    atom.radius,
                    chain=atom.chain_id,
                )
            )
    bridges = {}
    for residue in molecule.residues:
        if getattr(residue, "ss_bonded", False):
            bridges.setdefault(residue.chain_id, []).append(residue.res_seq)
    return bridges
