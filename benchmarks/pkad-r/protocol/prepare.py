"""Rebuild cases and coordinates in a scratch directory with the original data."""

import collections
import hashlib
import json
import re
from pathlib import Path

PKADR_SHA256 = "9ee3cfb885306ca944e177c9b21fa700dd19b8cc985e4bdb08f42513ae269937"
DEV = ("4LZT", "3EBX", "4PTI", "1ERT", "2RN2")
NULL = {
    "ASP": 3.67,
    "GLU": 4.25,
    "HIS": 6.54,
    "LYS": 10.40,
    "CYS": 8.55,
    "TYR": 9.84,
    "NTR": 8.00,
    "CTR": 3.67,
}
ATOMS = {
    "ASP": "CG OD1 OD2",
    "GLU": "CD OE1 OE2",
    "HIS": "CG ND1 CD2 CE1 NE2",
    "LYS": "NZ",
    "CYS": "SG",
    "TYR": "OH",
    "NTR": "N",
    "CTR": "C O OXT",
}
TERMINI = {"N-term": "NTR", "C-term": "CTR"}


def targets():
    groups = collections.defaultdict(list)
    source = Path("PKAD-R-250211.json").read_bytes()
    if hashlib.sha256(source).hexdigest() != PKADR_SHA256:
        raise ValueError("Expected the PKAD-R-250211.json snapshot")
    for x in json.loads(source):
        if x["pKa_Classification"] != "Main" or x["Mut_Pos"]:
            continue
        if x["Warning"] and not (
            x["Warning"] == "C/N-term" and x["ResName"] in TERMINI
        ):
            continue
        if not re.fullmatch(r"\d+(?:\.\d+)?", x["Expt_pKa"]):
            continue
        groups[x["PDB"]].append(x)
    return groups


def read_structure(pdb, chains):
    raw = (Path("pdb") / f"{pdb}.pdb").read_text()
    if raw[62:66] != pdb:
        raise ValueError(f"Unexpected PDB header for {pdb}")
    residues = {chain: {} for chain in chains}
    atoms = collections.defaultdict(set)
    ssbonds = set()
    links = set()
    lines = []
    for line in raw.partition("ENDMDL")[0].splitlines():
        if line.startswith("SSBOND"):
            ssbonds.add((line[15], line[17:22].strip()))
            ssbonds.add((line[29], line[31:36].strip()))
        if line.startswith("LINK  "):
            links.add((line[21], line[22:27].strip(), line[12:16].strip()))
            links.add((line[51], line[52:57].strip(), line[42:46].strip()))
        if not line.startswith("ATOM  ") or line[21] not in chains:
            continue
        if line[16] not in " A" or line[76:78].strip() in {"H", "D"}:
            continue
        chain, number, name = line[21], line[22:27].strip(), line[17:20]
        atom = line[12:16].strip()
        if residues[chain].setdefault(number, name) != name:
            raise ValueError(f"Ambiguous residue: {pdb} {chain} {number}")
        if atom in atoms[chain, number]:
            raise ValueError(f"Duplicate atom: {pdb} {chain} {number} {atom}")
        atoms[chain, number].add(atom)
        lines.append(line[:16] + " " + line[17:])
    return lines, residues, atoms, ssbonds, links


def write_input(pdb, lines, residues):
    # Use consecutive positive IDs for solvers that cannot parse insertion
    # codes and non-positive numbers. Keep the original IDs for comparison.
    mapping = {}
    for chain, ids in residues.items():
        if not ids:
            raise ValueError(f"No coordinates for {pdb} chain {chain}")
        renumber = any(not i.isdigit() or int(i) <= 0 for i in ids)
        mapping[chain] = {i: n if renumber else int(i) for n, i in enumerate(ids, 1)}
    clean = []
    for line in lines:
        if clean and clean[-1][21] != line[21]:
            clean.append("TER")
        number = mapping[line[21]][line[22:27].strip()]
        clean.append(line[:22] + f"{number:4} " + line[27:])
    clean.extend(["TER", "END"])
    path = Path("inputs") / f"{pdb}.pdb"
    path.write_bytes(("\n".join(clean) + "\n").encode("ascii"))
    return mapping


def review_flag(chain, number, group, residues, atoms, ssbonds, links):
    key = chain, number
    if group in TERMINI.values():
        end = list(residues[chain])[0 if group == "NTR" else -1]
        if number != end:
            return "terminal_mismatch"
    elif residues[chain].get(number) != group:
        return "modified_or_missing_residue"
    if group == "CYS" and key in ssbonds:
        return "disulfide"
    required = ATOMS[group].split()
    if set(required) - atoms[key]:
        return "missing_target_atom"
    if any((chain, number, atom) in links for atom in required):
        return "linked_target"
    return ""


def prepare(pdb, entries):
    chains = {x["Chain"] for x in entries}
    lines, residues, atoms, ssbonds, links = read_structure(pdb, chains)
    if pdb == "2L90":
        # The last residue is a lone N atom (REMARK 470), not a repairable backbone.
        if lines[-1][17:26] != "LYS A 233" or atoms["A", "233"] != {"N"}:
            raise ValueError("Unexpected 2L90 terminal fragment")
        if any(x["Chain"] == "A" and x["ResID_in_PDB"] == "233" for x in entries):
            raise ValueError("Cannot discard a measured residue")
        lines.pop()
        del residues["A"]["233"]
    mapping = write_input(pdb, lines, residues)
    tier = "smoke" if pdb == "4LZT" else "development" if pdb in DEV else "validation"
    for entry in entries:
        chain = entry["Chain"]
        group = TERMINI.get(entry["ResName"], entry["ResName"])
        number = entry["ResID_in_PDB"]
        if pdb == "4LZT" and group == "NTR" and number == "0":
            number = "1"
        yield {
            "pkadr_id": entry["Index"],
            "tier": tier,
            "pdb": pdb,
            "chain": chain,
            "group": group,
            "pkadr_number": entry["ResID_in_PDB"],
            "pdb_number": number if number in mapping[chain] else "",
            "input_number": mapping[chain].get(number, ""),
            "experiment": entry["Expt_pKa"],
            "uncertainty": entry["Expt_Uncertainty"],
            "temp": entry["Expt_Temp"],
            "salt": entry["Expt_Salt_Concentration"],
            "flag": review_flag(chain, number, group, residues, atoms, ssbonds, links),
            "null": NULL[group],
        }


if __name__ == "__main__":
    data = targets()
    Path("inputs").mkdir(exist_ok=True)
    cases = [site for p in sorted(data) for site in prepare(p, data[p])]
    if len(data) != 104 or len(cases) != 615:
        raise ValueError("Unexpected PKAD-R selection")
    keys = {(r["pdb"], r["chain"], r["group"], r["pkadr_number"]) for r in cases}
    if len(keys) != len(cases):
        raise ValueError("Duplicate measurement")
    print(
        collections.Counter(x["tier"] for x in cases),
        collections.Counter(x["flag"] for x in cases),
    )
    for x in cases:
        if x["flag"]:
            print(x["pdb"], x["chain"], x["group"], x["pkadr_number"], x["flag"])
    Path("cases.json").write_text(json.dumps(cases, indent=1))
