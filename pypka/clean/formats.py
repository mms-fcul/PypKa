"""Fixed-width records exchanged by the structure preparation stages."""

from pathlib import Path

from pypka.constants import INSERTIONCODE_OFFSET


def new_pdb_line(serial, atom, residue, number, x, y, z, chain=" ", icode=" "):
    if serial > 99999:
        raise ValueError("Too many atoms for fixed-width PDB serial numbers")
    return (
        f"ATOM  {serial:5d} {atom:4} {residue:4}{chain:1}{number:4d}{icode:1}   "
        f"{x:8.3f}{y:8.3f}{z:8.3f}\n"
    )


def new_pqr_line(
    serial, atom, residue, number, x, y, z, charge, radius, chain=" ", icode=" "
):
    record = new_pdb_line(serial, atom, residue, number, x, y, z, chain, icode)
    return f"{record[:-1]}{charge:8.3f}{radius:8.3f}\n"


def normalize_atom_name(atom):
    if len(atom) == 4 and atom[:2] in ("1H", "2H") and atom[-1] in "12":
        return atom[1:] + atom[0]
    return atom


def read_pdb_line(line):
    if len(line.rstrip("\r\n")) < 54:
        raise ValueError(f"Incomplete PDB coordinates: {line.strip()!r}")
    return (
        normalize_atom_name(line[12:16].strip()),
        int(line[6:11]),
        line[17:21].strip(),
        line[21],
        int(line[22:26]),
        float(line[30:38]),
        float(line[38:46]),
        float(line[46:54]),
    )


def read_pqr_line(line):
    return (*read_pdb_line(line), float(line[54:62]), float(line[62:70]))


def get_chains_from_file(source):
    with open(source) as stream:
        return list(
            dict.fromkeys(line[21] for line in stream if line.startswith("ATOM "))
        )


def normalize_records(source, destination, replace_blank=True):
    numbers = {}
    used = set()
    with open(source) as records, open(destination, "w") as output:
        for line in records:
            if not line.startswith("ATOM "):
                output.write(line)
                continue
            atom, serial, residue, chain, number, *xyz = read_pdb_line(line)
            if replace_blank and chain == " ":
                chain = "_"
            if line[26].strip():
                key = chain, number, line[26]
                if key not in numbers:
                    candidate = number + INSERTIONCODE_OFFSET
                    while (chain, candidate) in used:
                        candidate += 1
                    if candidate > 9999:
                        raise ValueError(f"Insertion exceeds PDB residue width: {key}")
                    numbers[key] = candidate
                    used.add((chain, candidate))
                number = numbers[key]
            output.write(new_pdb_line(serial, atom, residue, number, *xyz, chain=chain))


def read_gro_line(line):
    return (
        line[10:15].strip(),
        int(line[15:20]),
        line[5:10].strip(),
        int(line[:5]),
        float(line[20:28]),
        float(line[28:36]),
        float(line[36:44]),
    )


def gro2pdb(source, destination):
    lines = Path(source).read_text().splitlines()
    if len(lines) < 3 or len(lines[-1].split()) < 3:
        raise ValueError(f"Incomplete GRO header or box in {source}")
    count = int(lines[1])
    if len(lines) != count + 3:
        raise ValueError(f"Expected {count} atoms in {source}")
    box = [10 * float(value) for value in lines[-1].split()[:3]]
    with open(destination, "w") as output:
        output.write(f"REMARK    CONVERTED from {source} by PypKa\n")
        output.write(
            "CRYST1  {:.3f}  {:.3f}  {:.3f}  60.00  60.00  90.00 P 1           1\n".format(
                *box
            )
        )
        for line in lines[2:-1]:
            atom, serial, residue, number, x, y, z = read_gro_line(line)
            output.write(
                new_pdb_line(
                    serial,
                    atom,
                    residue,
                    number % 9999,
                    10 * x,
                    10 * y,
                    10 * z,
                    chain="A",
                )
            )
        output.write("TER\nENDMDL\n")
    return box
