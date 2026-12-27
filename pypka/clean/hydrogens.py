"""Enumerate alternative proton positions in the prepared residue frame."""

from itertools import groupby
from math import cos, radians, sin, sqrt

import numpy as np

from pypka.clean.forcefield import (
    CTR_NAMES,
    RESIDUE_REFSTATE,
    TERMINAL_ATOMS,
    amber_name,
    prepared_atom,
    site_atom,
)
from pypka.clean.formats import new_pdb_line, read_pdb_line
from pypka.constants import NUCLEIC_ACIDS, PROTEIN_RESIDUES

_ROTORS = {"SER": "OG", "THR": "OG1", "CYS": "SG", "TYR": "OH"}
_ANGLE = radians(109.5)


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
        oxygen, hydrogen = CTR_NAMES[family]
        yield from _carboxyl(coords, "C", oxygen, hydrogen)
    if site in _ROTORS:
        yield from _rotations(coords, site)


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
        atom = prepared_atom(atom, residue, terminal, family)
        if atom is None:
            continue
        atom = site_atom(atom, residue, site)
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
                group = [(amber_name(atom[0], names), *atom[1:]) for atom in group]
            if chain in chains:
                _write_residue(output, group, chains[chain], family)
                last = number
            else:
                background.extend(group)
        stride = max(last + 1, 1)
        for atom, serial, residue, chain, number, *xyz in background:
            atom = prepared_atom(atom, residue, None, family)
            if not atom or (atom in TERMINAL_ATOMS and residue not in NUCLEIC_ACIDS):
                continue
            number += stride
            while number < last:
                number += stride
            output.write(new_pdb_line(serial, atom, residue, number, *xyz, chain=chain))
            last = number
