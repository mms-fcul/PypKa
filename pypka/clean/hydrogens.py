"""Enumerate alternative proton positions in the prepared residue frame."""

from itertools import groupby
from math import cos, radians, sin, sqrt

import numpy as np

from pypka.clean.forcefield import RENAME_ATOMS, RESIDUE_REFSTATE
from pypka.clean.formats import new_pdb_line, read_pdb_line
from pypka.constants import NUCLEIC_ACIDS, PROTEIN_RESIDUES

_ROTORS = {"SER": "OG", "THR": "OG1", "CYS": "SG", "TYR": "OH"}
_TERMINAL_ATOMS = {"O1", "O2", "OT1", "OT2", "OXT", "H1", "H2", "H3", "HN1", "HN2"}
_METHYLENES = {"HA3", "HB3", "HG3", "HD3", "HE3", "HG13"}
_ANGLE = radians(109.5)
_CTR_NAMES = {"GROMOS": ("O", "HO"), "CHARMM": ("OT", "HT"), "AMBER": ("OC", "HC")}


def _unit(vector):
    length = np.linalg.norm(vector)
    if not length:
        raise ValueError("Degenerate bond geometry")
    return vector / length


def _carboxyl(coords, carbon, oxygen, hydrogen):
    # Each oxygen has two coplanar O-H directions, 1 A at a C-O-H angle of 109.5 degrees.
    for i, j in ((1, 2), (2, 1)):
        origin = coords[f"{oxygen}{i}"]
        axis = _unit(origin - coords[carbon])
        other = coords[f"{oxygen}{j}"] - coords[carbon]
        transverse = _unit(other - axis * np.dot(axis, other))
        center = origin - cos(_ANGLE) * axis
        for k, sign in ((1, 1), (2, -1)):
            name = f"{hydrogen}{i}{k}"
            if name in coords:
                raise ValueError(f"Proton {name} already present")
            yield name, center + sign * sin(_ANGLE) * transverse


def _rotations(coords, residue):
    phenol = residue == "TYR"
    carbon, prefix = ("CZ", "HH") if phenol else ("CB", "HG")
    origin = coords[_ROTORS[residue]]
    axis = _unit(coords[carbon] - origin)
    proton = coords[prefix + "1"]
    center = origin + axis * np.dot(proton - origin, axis)
    radial = proton - center
    if phenol:
        yield "HH2", center - radial
    else:
        # Rotate by +/-120 degrees, preserving the original bond length and angle.
        tangent = sqrt(3) / 2 * np.cross(radial, axis)
        yield "HG2", center - radial / 2 + tangent
        yield "HG3", center - radial / 2 - tangent


def _positions(coords, site, terminal, family):
    if site == "ASP":
        yield from _carboxyl(coords, "CG", "OD", "HD")
    elif site == "GLU":
        yield from _carboxyl(coords, "CD", "OE", "HE")
    if terminal == "CTR":
        oxygen, hydrogen = _CTR_NAMES[family]
        yield from _carboxyl(coords, "C", oxygen, hydrogen)
    if site in _ROTORS:
        yield from _rotations(coords, site)


def _amber_name(atom, atoms):
    """Name an atom as GROMACS does in its AMBER topologies, like the database."""
    is_isoleucine = "HD13" in atoms and "CD2" not in atoms
    if is_isoleucine and atom.startswith(("CD1", "HD1")):
        return atom.replace("D1", "D", 1)
    # Methylene hydrogens are numbered 1 and 2 instead of 2 and 3.
    first = atom[:-1] + "1"
    if atom in _METHYLENES and first not in atoms:
        return first
    return atom


def _atom_name(atom, residue, terminal, family):
    if terminal == "CTR" and atom in ("O", "OXT"):
        return _CTR_NAMES[family][0] + ("1" if atom == "O" else "2")
    if terminal:
        return RENAME_ATOMS[terminal].get(atom, atom)
    if atom in _TERMINAL_ATOMS and residue in PROTEIN_RESIDUES:
        amide = "HN" if family == "CHARMM" else "H"
        return {"O1": "O", "OT1": "O", "H1": amide}.get(atom)
    return atom


def _write_residue(output, records, sites, family):
    _, _, residue, chain, number, *_ = records[0]
    terminal = sites.get(str(number))
    site = sites.get(number)
    residue = RESIDUE_REFSTATE.get(residue, residue)
    if site and residue not in PROTEIN_RESIDUES and residue[:2] == site[:2]:
        residue = site
    if site and site != residue:
        raise ValueError(f"Expected {site} at {chain}:{number}, found {residue}")
    coords = {}
    for atom, serial, _, _, _, *xyz in records:
        atom = _atom_name(atom, residue, terminal, family)
        if atom is None:
            continue
        atom = RENAME_ATOMS.get(site, {}).get(atom, atom)
        if residue == "CYS" and atom in ("1CB", "1SG"):
            atom = atom[1:]
        coords[atom] = np.array(xyz)
        output.write(new_pdb_line(serial, atom, residue, number, *xyz, chain=chain))
    try:
        for name, position in _positions(coords, site, terminal, family):
            output.write(new_pdb_line(0, name, residue, number, *position, chain=chain))
    except KeyError as exc:
        raise ValueError(f"Missing atom {exc} in {residue} {chain}:{number}") from exc
    except ValueError as exc:
        raise ValueError(f"{residue} {chain}:{number}: {exc}") from exc


def add_tautomers(source, chains, family, destination):
    # Background chains follow the selected chains, outside their residue range.
    background = []
    last = 0
    with open(source) as stream, open(destination, "w") as output:
        atoms = (read_pdb_line(line) for line in stream if line.startswith("ATOM "))
        for (chain, number), group in groupby(atoms, lambda atom: atom[3:5]):
            group = list(group)
            if family == "AMBER":
                names = {atom[0] for atom in group}
                group = [(_amber_name(atom[0], names), *atom[1:]) for atom in group]
            if chain in chains:
                _write_residue(output, group, chains[chain], family)
                last = number
            else:
                background.extend(group)
        stride = max(last + 1, 1)
        for atom, serial, residue, chain, number, *xyz in background:
            atom = _atom_name(atom, residue, None, family)
            if not atom or (atom in _TERMINAL_ATOMS and residue not in NUCLEIC_ACIDS):
                continue
            number += stride
            while number < last:
                number += stride
            output.write(new_pdb_line(serial, atom, residue, number, *xyz, chain=chain))
            last = number
