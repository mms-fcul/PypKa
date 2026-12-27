"""Discover titratable side chains and termini in normalized PDB records."""

from pypka.clean.forcefield import input_residue
from pypka.clean.formats import read_pdb_line
from pypka.constants import PROTEIN_RESIDUES, TITRABLETAUTOMERS

_C_TERMINAL = {"CT", "OT", "OT1", "OT2", "OC1", "OC2", "O1", "O2", "OXT"}


def _atoms(source, chains):
    with open(source) as stream:
        for line in stream:
            if line.startswith("ATOM ") and line[21] in chains:
                atom, _, residue, chain, number, *_ = read_pdb_line(line)
                yield chain, number, residue, atom


def identify_cter(source, known):
    found = {chain: {} for chain in known}
    for chain, number, residue, atom in _atoms(source, known):
        if atom in _C_TERMINAL and number not in known[chain]:
            if residue in PROTEIN_RESIDUES or residue == "CY0":
                found[chain][number] = None
    return found


def identify_tit_sites(source, chains, nomenclature="PDB", add_ser_thr=False):
    return identify_atom_sites(_atoms(source, chains), chains, nomenclature, add_ser_thr)


def identify_atom_sites(atoms, chains, nomenclature="PDB", add_ser_thr=False):
    sites = {chain: {} for chain in chains}
    sidechains = set(TITRABLETAUTOMERS) - {"CTR", "NTR"}
    if not add_ser_thr:
        sidechains -= {"SER", "THR"}
    started = set()
    for chain, number, residue, atom in atoms:
        residue = input_residue(residue, nomenclature, automatic=True)
        if residue not in PROTEIN_RESIDUES:
            continue
        # String keys let a terminus coexist with a side chain at the same number.
        if atom in ("H1", "H2", "H3") or (atom == "N" and chain not in started):
            if residue != "PRO":
                sites[chain][str(number)] = "NTR"
        started.add(chain)
        if residue in sidechains:
            sites[chain][number] = residue
        if atom in _C_TERMINAL:
            sites[chain][str(number)] = "CTR"
    return sites
