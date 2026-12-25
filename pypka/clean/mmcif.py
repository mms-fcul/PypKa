"""Read PDBx/mmCIF coordinates for the fixed-column PDB cleaning pipeline."""

import math
import re
from pathlib import Path

import pdbx


def _field(value, name, width, optional=False):
    if not value and optional:
        return ""
    if not re.fullmatch(r"[!-~]+", value) or len(value) > width:
        raise ValueError(f"Invalid or oversized PDB {name}: {value!r}")
    return value


def _number(row, name, width, precision, default=""):
    raw = row.get(name) or default
    try:
        value = float(raw)
    except ValueError:
        raise ValueError(f"Invalid mmCIF {name}: {raw!r}") from None
    formatted = f"{value:{width}.{precision}f}"
    if not math.isfinite(value) or len(formatted) > width:
        raise ValueError(f"Cannot represent mmCIF {name} in PDB: {raw!r}")
    return formatted


def _coordinates(source):
    with open(source, encoding="utf-8") as stream:
        try:
            blocks = pdbx.load(stream)
        except (pdbx.PdbxError, pdbx.PdbxSyntaxError) as exc:
            raise ValueError(f"Invalid mmCIF file: {exc}") from exc
    tables = [
        block.get_object(name)
        for block in blocks
        for name in block.get_object_name_list()
        if name.lower() == "atom_site"
    ]
    if len(tables) != 1 or not tables[0].row_count:
        raise ValueError("Expected one nonempty mmCIF atom_site table")
    table = tables[0]
    columns = [name.lower() for name in table.attribute_list]
    first_model = None
    for values in table.row_list:
        if len(values) != len(columns):
            raise ValueError("Incomplete mmCIF atom_site row")
        row = {k: v for k, v in zip(columns, values) if v not in (None, ".", "?")}
        model = row.get("pdbx_pdb_model_num", "1")
        if first_model is None:
            first_model = model
        if model == first_model:
            yield row


def _identity(row):
    def identifier(name):
        return row.get("auth_" + name) or row.get("label_" + name, "")

    chain = _field(identifier("asym_id"), "chain ID", 1, optional=True)
    seq = identifier("seq_id")
    if not re.fullmatch(r"[+-]?[0-9]+", seq) or len(str(int(seq))) > 4:
        raise ValueError(f"Invalid or oversized PDB residue number: {seq!r}")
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
    group = row.get("group_pdb", "ATOM").upper()
    if group not in ("ATOM", "HETATM"):
        raise ValueError(f"Invalid mmCIF group_PDB: {group!r}")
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


def convert_mmcif(source, destination):
    """Write the first coordinate model as PDB, rejecting ambiguous mappings."""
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

    lines = []
    for (site, atom), (_, variants) in atoms.items():
        row = variants[""] if "" in variants else variants.get(conformers[site][1])
        if row is not None:
            lines.append(_record(len(lines) + 1, row, site, residues[site][0], atom))
    Path(destination).write_text("".join(lines) + "END\n", encoding="ascii")
