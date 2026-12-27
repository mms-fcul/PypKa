"""Read author-numbered mmCIF models and adapt them to fixed-width backends."""

import math
import re
from pathlib import Path
from string import ascii_letters, digits

import gemmi
from gemmi import cif

from pypka.clean.formats import new_pdb_line, normalize_atom_name
from pypka.clean.sites import identify_atom_sites
from pypka.constants import INSERTIONCODE_OFFSET, TERMINAL_OFFSET
from pypka.site_id import SiteID


def _field(value, name, width, optional=False):
    if not value and optional:
        return ""
    if not re.fullmatch(r"[!-~]+", value) or len(value) > width:
        raise ValueError(f"Invalid or oversized PDB {name}: {value!r}")
    return value


def _value(row, name, default=""):
    raw = row.get(name) or default
    try:
        value = float(raw)
    except ValueError:
        raise ValueError(f"Invalid mmCIF {name}: {raw!r}") from None
    if not math.isfinite(value):
        raise ValueError(f"Invalid mmCIF {name}: {raw!r}")
    return value


def _number(row, name, width, precision, default=""):
    value = _value(row, name, default)
    formatted = f"{value:{width}.{precision}f}"
    if len(formatted) > width:
        raise ValueError(f"Cannot represent mmCIF {name} in PDB: {value!r}")
    return formatted


def _coordinates(source):
    # The structure reader requires atom_site.id, but PypKa assigns its own serials.
    try:
        blocks = cif.read_file(str(source))
        tables = [
            block.get_mmcif_category("_atom_site.")
            for block in blocks
            if block.find_mmcif_category("_atom_site.")
        ]
    except (ValueError, RuntimeError) as exc:
        raise ValueError(f"Invalid mmCIF file {source}: {exc}") from exc
    if len(tables) != 1 or not any(tables[0].values()):
        raise ValueError("Expected one nonempty mmCIF atom_site table")
    table = tables[0]
    columns = [name.lower() for name in table]
    first_model = None
    for values in zip(*table.values()):
        # Gemmi decodes unquoted ? and . as None and False, respectively.
        row = {k: v for k, v in zip(columns, values) if isinstance(v, str)}
        model = row.get("pdbx_pdb_model_num", "1")
        if first_model is None:
            first_model = model
        if model == first_model:
            yield row


def _identity(row):
    def identifier(name):
        return row.get("auth_" + name) or row.get("label_" + name, "")

    chain = identifier("asym_id") or " "
    if chain != " " and not re.fullmatch(r"[a-zA-Z0-9_.-]+", chain):
        raise ValueError(f"Invalid mmCIF chain ID: {chain!r}")
    seq = identifier("seq_id")
    if not re.fullmatch(r"[+-]?[0-9]+", seq) or not -(2**31) <= int(seq) < 2**31:
        raise ValueError(f"Invalid mmCIF residue number: {seq!r}")
    insertion = row.get("pdbx_pdb_ins_code", "")
    if not re.fullmatch(r"[a-zA-Z0-9]?", insertion):
        raise ValueError(f"Invalid PDB insertion code: {insertion!r}")
    residue = _field(identifier("comp_id"), "residue name", 3)
    atom = _field(identifier("atom_id"), "atom name", 4)
    return (chain, int(seq), insertion), residue, atom


def _record(serial, row, site, residue, atom):
    if serial > 99999:
        raise ValueError("Too many atoms for PDB serial numbers")
    chain, seq, insertion = site
    if len(chain) > 1:
        raise ValueError(f"Oversized PDB chain ID: {chain!r}")
    if len(str(seq)) > 4:
        raise ValueError(f"Oversized PDB residue number: {seq}")
    group = row.get("group_pdb", "ATOM").upper()
    element = _field(row.get("type_symbol", ""), "element", 2, optional=True)
    if len(atom) < 4 and len(element) < 2 and not atom[0].isdigit():
        atom = " " + atom
    xyz = "".join(_number(row, f"cartn_{axis}", 8, 3) for axis in "xyz")
    occupancy = _number(row, "occupancy", 6, 2, "1")
    b_factor = _number(row, "b_iso_or_equiv", 6, 2, "0")
    return (
        f"{group:<6}{serial:5} {atom:<4} {residue:>3} {chain:1}{seq:4}{insertion:1}   "
        f"{xyz}{occupancy}{b_factor}          {element:>2}  \n"
    )


def _selected_atoms(source):
    residues = {}
    atoms = {}
    conformers = {}
    for row in _coordinates(source):
        site, residue, atom = _identity(row)
        label = (
            residue,
            row.get("label_asym_id"),
            row.get("label_seq_id"),
            row.get("label_comp_id"),
        )
        if residues.setdefault(site, label) != label:
            raise ValueError(f"mmCIF residue collision at PDB site {site}")
        alt = row.get("label_alt_id", "")
        if alt:
            # Choose one conformer for the whole residue, not one per atom.
            rank = (alt != "A", alt)
            conformers[site] = min(rank, conformers.get(site, rank))
        name = row.get("label_atom_id")
        original, variants = atoms.setdefault((site, atom), (name, {}))
        if (
            name != original
            or alt in variants
            or (variants and (not alt or "" in variants))
        ):
            raise ValueError(f"mmCIF atom collision at PDB site {site}: {atom}")
        variants[alt] = row

    for (site, atom), (_, variants) in atoms.items():
        row = variants[""] if "" in variants else variants.get(conformers[site][1])
        if row is not None:
            if row.get("group_pdb", "ATOM").upper() not in ("ATOM", "HETATM"):
                raise ValueError(f"Invalid mmCIF group_PDB: {row['group_pdb']!r}")
            yield row, site, residues[site][0], atom


def convert_mmcif(source, destination):
    """Explicit PDB export never substitutes local identifiers."""
    lines = [
        _record(serial, *record)
        for serial, record in enumerate(_selected_atoms(source), 1)
    ]
    Path(destination).write_text("".join(lines) + "END\n", encoding="ascii")


def read_model(source) -> gemmi.Model:
    """Build a Gemmi model using PypKa's author and conformer selection policy."""
    model = gemmi.Model(1)
    previous = None
    for row, site, name, atom_name in _selected_atoms(source):
        chain, number, insertion = site
        group = row.get("group_pdb", "ATOM").upper()
        if group == "HETATM":
            continue  # The preparation pipeline only consumes ATOM records.
        if previous is None or previous[0] != chain:
            segment = model.add_chain(gemmi.Chain(chain))
        if previous != site:
            residue = gemmi.Residue()
            residue.name = name
            residue.seqid = gemmi.SeqId(number, insertion or " ")
            if residue.seqid.num != number:
                raise ValueError(f"Unrepresentable Gemmi residue number: {number}")
            residue = segment.add_residue(residue)
            previous = site
        atom = gemmi.Atom()
        atom.name = atom_name
        atom.pos = gemmi.Position(*(_value(row, f"cartn_{axis}") for axis in "xyz"))
        atom.occ = _value(row, "occupancy", "1")
        atom.b_iso = _value(row, "b_iso_or_equiv", "0")
        atom.element = gemmi.Element(_field(row.get("type_symbol", ""), "element", 2, True))
        residue.add_atom(atom)
    if not len(model):
        raise ValueError("No ATOM coordinates in mmCIF model")
    return model


def _aliases(model):
    names = dict.fromkeys(chain.name for chain in model)
    available = iter(c for c in ascii_letters + digits if c not in names)
    aliases = {}
    for name in names:
        if len(name) == 1 and not (name == " " and "_" in names):
            continue
        alias = next(available, None)
        if alias is None:
            raise ValueError("Too many chains for the fixed-width preparation backend")
        aliases[name] = alias
    return aliases


def discover_sites(source, add_ser_thr):
    """Discover sites without serializing coordinates or limiting author IDs."""
    model = read_model(source)
    identities = []

    def atoms():
        for chain in model:
            for residue in chain:
                key = len(identities)
                identities.append((residue.seqid.num, residue.seqid.icode.strip()))
                for atom in residue:
                    yield chain.name, key, residue.name, normalize_atom_name(atom.name)

    found = identify_atom_sites(atoms(), [c.name for c in model], add_ser_thr=add_ser_thr)
    selectors = {}
    names = {}
    for chain, sites in found.items():
        selectors[chain] = []
        names[chain] = {}
        for key, name in sites.items():
            number, code = identities[int(key)]
            terminal = name if name in ("NTR", "CTR") else None
            if code:
                selector = label = SiteID(chain, number, code, terminal)
            else:
                selector = f"{number}{terminal[0]}" if terminal else number
                label = str(number) if terminal else number
            selectors[chain].append(selector)
            names[chain][label] = name
    return selectors, names


def _residue_keys(model):
    # Reserve existing numbers before allocating aliases, including space for termini.
    keys = {}
    for chain in model:
        mapping = keys.setdefault(chain.name, {})
        for residue in chain:
            identity = (residue.seqid.num, residue.seqid.icode.strip())
            mapping[identity] = None
    for mapping in keys.values():
        reserved = set()
        for number, code in mapping:
            if not code and 0 < number < TERMINAL_OFFSET:
                mapping[number, code] = number
                reserved.add(number)
        free = (n for n in range(1, TERMINAL_OFFSET) if n not in reserved)
        for (number, code), key in mapping.items():
            if key is not None:
                continue
            preferred = number + INSERTIONCODE_OFFSET
            if code and 0 < preferred < TERMINAL_OFFSET and preferred not in reserved:
                key = preferred
            else:
                key = next(free, None)
            if key is None:
                raise ValueError("Too many residues for the fixed-width preparation backend")
            reserved.add(key)
            mapping[number, code] = key
    return keys


def prepare_mmcif(source, destination, report):
    """Emit only the normalized records needed by PDB2PQR and the PB backends."""
    model = read_model(source)
    aliases = _aliases(model)
    keys = _residue_keys(model)
    report.update(chain_aliases=aliases, alternate_locations=[], modified_residues=[])
    report["remapped"] = bool(aliases) or any(
        (not code and number != key) or len(str(number)) > 4
        for mapping in keys.values()
        for (number, code), key in mapping.items()
    )
    insertions = {}
    serial = 0
    with open(destination, "w", encoding="ascii") as stream:
        for chain in model:
            local = aliases.get(chain.name, chain.name)
            for residue in chain:
                original = residue.seqid.num, residue.seqid.icode.strip()
                number = keys[chain.name][original]
                if original != (number, ""):
                    insertions.setdefault(local, {})[number] = original
                for atom in residue:
                    serial += 1
                    if serial > 99999 or any(len(f"{v:8.3f}") > 8 for v in atom.pos):
                        raise ValueError(f"Atom {serial} exceeds fixed-width preparation limits")
                    stream.write(
                        new_pdb_line(
                            serial, normalize_atom_name(atom.name), residue.name,
                            number, *atom.pos, chain=local
                        )
                    )
    return insertions
