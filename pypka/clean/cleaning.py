import logging
import os

from pypka.clean.forcefield import input_residue, preparation_residue
from pypka.clean.formats import (
    new_pdb_line,
    read_gro_line,
    read_pdb_line,
)
from pypka.clean.hydrogens import add_tautomers
from pypka.clean.prepare import prepare_structure
from pypka.clean.sites import identify_cter
from pypka.constants import (
    IONS,
    LIPID_RESIDUES,
    PDB_RNA_RESIDUES,
    RNA_RESIDUES,
    TITRABLETAUTOMERS,
)
from pypka.site_id import SiteID, terminal_key

logger = logging.getLogger(__name__)


def _input_atoms(filename):
    with open(filename) as stream:
        if filename.endswith((".pdb", ".pqr")):
            for line in stream:
                if line.startswith("ATOM "):
                    _, _, name, chain, number, *_ = read_pdb_line(line)
                    yield chain, number, name
        elif filename.endswith(".gro"):
            next(stream)
            count = int(next(stream))
            for _ in range(count):
                _, _, name, number, *_ = read_gro_line(next(stream))
                yield "A", number, name
        else:
            raise ValueError("Input file must be either a pdb or a gro.")


def inputPDBCheck(config, filename, sites, clean_pdb):
    """Match explicit selectors while keeping termini before side chains."""
    chains_length = {}
    chains_res = {chain: {} for chain in sites}
    for chain, number, name in _input_atoms(filename):
        chains_length[chain] = chains_length.get(chain, 0) + 1
        # Explicit side-chain selection must not bind to a preceding terminal patch.
        if name in ("NTR", "CTR"):
            continue
        if (
            chain in sites
            and number not in chains_res[chain]
            and str(number) in sites[chain]
        ):
            chains_res[chain][number] = input_residue(name, config.pypka_params.ffinput)

    _add_requested_termini(sites, chains_length, chains_res)
    if not any(chains_res.values()):
        raise ValueError(
            "No titrable residues found. Please check the residue number and chain."
        )
    return chains_length, chains_res


def _add_requested_termini(sites, chains, chains_res):
    for chain, selectors in sites.items():
        identities = [SiteID.from_legacy(chain, value) for value in selectors]
        if chain in chains:
            # String keys keep termini distinct from integer side-chain numbers.
            termini = {
                str(site.residue_number): site.terminal
                for site in identities
                if site.terminal
            }
            chains_res[chain] = {**termini, **chains_res[chain]}
        for site in identities:
            number = site.residue_number
            if site.terminal:
                if chains_res[chain].get(str(number)) != site.terminal:
                    print(
                        f"{site.terminal} in chain '{chain}' not found or not titratable."
                    )
            elif number not in chains_res[chain]:
                print(
                    f"Residue #{number} in chain '{chain}' not found or not titratable."
                )


def cleanPDB(
    config,
    pdb_filename,
    final_pdb,
    molecules,
    chains_res,
    automatic_sites,
    inputpqr="clean.pqr",
    outputpqr="cleaned_tau.pdb",
    report=None,
):
    remove_membrane_n_rna(
        config, pdb_filename, config.pypka_params["pdb2pqr_inputfile"]
    )
    if " " in molecules.keys():
        molecules["_"] = molecules[" "]
        del molecules[" "]
        chains_res["_"] = chains_res[" "]
        del chains_res[" "]

    cys_bridges = prepare_structure(
        config.pypka_params["pdb2pqr_inputfile"],
        inputpqr,
        config.pypka_params["ff_family"],
        optimize=config.pypka_params["pdb2pqr_h_opt"],
        preserve_heavy_atoms=config.pypka_params["preserve_heavy_atoms"],
        report=report,
    )

    _remove_bridges(molecules, chains_res, cys_bridges)
    if automatic_sites:
        _add_repaired_termini(inputpqr, molecules, chains_res)

    if config.pypka_params["f_structure_out"]:
        hs_pdb = "Hs.pqr"
        ff_out = config.pypka_params["ff_structure_out"]
        if ff_out == "gromos_cph":
            ff_out = "gromos"
        prepare_structure(
            config.pypka_params["pdb2pqr_inputfile"],
            hs_pdb,
            ff_out,
            preserve_heavy_atoms=config.pypka_params["preserve_heavy_atoms"],
        )

    add_tautomers(inputpqr, chains_res, config.pypka_params["ff_family"], outputpqr)

    rna_pqr = None
    write_final_pdb(config, pdb_filename, outputpqr, final_pdb, rna_pqr)

    tmpfiles = (
        "clean.pqr",
        "cleaned.pqr",
        outputpqr,
    )
    for filename in tmpfiles:
        if not config.debug and os.path.isfile(filename):
            os.remove(filename)
    if (
        not config.debug
        and os.path.isfile(config.pypka_params["pdb2pqr_inputfile"])
        and not config.pypka_params.structure_output
    ):
        os.remove(config.pypka_params["pdb2pqr_inputfile"])

    return chains_res


def _remove_bridges(molecules, residues, bridges):
    for chain, numbers in bridges.items():
        if chain in molecules:
            molecules[chain].saveCYSBridges(numbers)
            for number in numbers:
                residues[chain].pop(number, None)


def _add_repaired_termini(source, molecules, residues):
    known = {
        chain: {
            int(n) for n, name in names.items() if isinstance(n, str) and name == "CTR"
        }
        for chain, names in residues.items()
    }
    for chain, numbers in identify_cter(source, known).items():
        molecule = molecules[chain]
        for number in numbers:
            residues[chain][str(number)] = "CTR"
            molecule.CTR.append(number)
            site = molecule.addSite(terminal_key(number))
            molecule.addTautomers(site, TITRABLETAUTOMERS["CTR"], "CTR")


def remove_membrane_n_rna(config, pdbfile, outfile):
    protein_lines = ""
    to_remove = LIPID_RESIDUES + list(config.pypka_params.LIPIDS.values())

    with open(pdbfile) as f:
        for line in f:
            if line.startswith("ATOM"):
                aname, anumb, resname, chain, resnumb, x, y, z = read_pdb_line(line)

                insertion_code = line[26].strip()
                if insertion_code:
                    continue
                if aname[0] == "H" and config.pypka_params["remove_hs"]:
                    continue

                resname = preparation_residue(resname, config.pypka_params.ffinput)

                if resname not in to_remove:
                    if resname in PDB_RNA_RESIDUES:
                        resname = PDB_RNA_RESIDUES[resname]
                    protein_lines += new_pdb_line(
                        anumb, aname, resname, resnumb, x, y, z, chain=chain
                    )

            elif line.startswith("ENDMDL"):
                break

    with open(outfile, "w") as f_new:
        f_new.write(protein_lines)


def pqr2pdb(line, counter):
    counter += 1
    (aname, anumb_old, resname, chain, resnumb, x, y, z) = read_pdb_line(line)
    if resname in RNA_RESIDUES:
        resname = RNA_RESIDUES[resname]
        incorrect_rna_ops = {"OP1": "O1P", "OP2": "O2P"}
        if aname in incorrect_rna_ops:
            aname = incorrect_rna_ops[aname]
    return (
        new_pdb_line(counter, aname, resname, resnumb, x, y, z, chain=chain),
        counter,
    )


def write_final_pdb(config, pdb_filename, outputpqr, final_pdb, rna_inputpqr):
    with open(pdb_filename) as f:
        box = None
        for line in f:
            if line.startswith("CRYST1"):
                tmp = line.split()[1:4]
                box = (float(tmp[0]), float(tmp[1]), float(tmp[2]))
        if not box:
            box = (1.0, 1.0, 1.0)

    with open(outputpqr) as f, open(final_pdb, "w") as fnew:
        counter = 0
        new_pdb_text = (
            "CRYST1  {:3.3f}  {:3.3f}  {:3.3f}  "
            "60.00  60.00  90.00 P 1           1\n".format(box[0], box[1], box[2])
        )
        for line in f:
            next_pdb_line, counter = pqr2pdb(line, counter)
            new_pdb_text += next_pdb_line

        if rna_inputpqr:
            with open(rna_inputpqr) as f_rna:
                for line in f_rna:
                    if line.startswith("ATOM "):
                        next_pdb_line, counter = pqr2pdb(line, counter)
                        new_pdb_text += next_pdb_line
        fnew.write(new_pdb_text)

    keep_membrane = config.delphi_params.pbc_dim == 2
    keep_ions = config.pypka_params.keep_ions
    if keep_ions or keep_membrane:
        add_non_protein(
            config,
            pdb_filename,
            final_pdb,
            keep_membrane=keep_membrane,
            keep_ions=keep_ions,
        )

    add_all_deleted(config, pdb_filename, final_pdb)


def add_all_deleted(config, pdb_filename, final_pdb):
    def get_all_resnames(pdb_f):
        all_res_types = set()
        with open(pdb_f) as f:
            for line in f:
                if line.startswith("ATOM"):
                    resname = line[17:21].strip()
                    all_res_types.add(resname)
        return all_res_types

    initial_res = get_all_resnames(pdb_filename)
    final_res = get_all_resnames(final_pdb)

    delphi_res = set()
    with open(config.pypka_params["f_siz"]) as f:
        for line in f:
            if len(line.split()) == 3:
                resname = line[6:10].strip()
                delphi_res.add(resname)

    deleted_res = initial_res - final_res
    re_insert_res = deleted_res.intersection(delphi_res) - set(["CYS"])
    deleted_res = deleted_res - re_insert_res - set(["HISD", "HISH", "HISE", "CYS"])

    for res_type in deleted_res:
        logger.warning("All {} residues have been deleted".format(res_type))

    to_add = []
    with open(pdb_filename) as f:
        for line in f:
            if line.startswith("ATOM"):
                resname = line[17:21].strip()

                if resname in re_insert_res:
                    to_add.append(line)

    with open(final_pdb, "a") as f:
        f.write("".join(to_add))


def add_non_protein(
    config, pdbfile_origin, add_to_pdb, keep_membrane=False, keep_ions=False
):
    new_file_body = ""

    with open(add_to_pdb) as f:
        for line in f:
            if line.startswith("ATOM "):
                (aname, anumb, resname, chain, resnumb, x, y, z) = read_pdb_line(line)
                last_anumb = anumb
                last_resnumb = resnumb

    # Read the original pdb with the membrane
    with open(pdbfile_origin) as f:
        for line in f:
            if "ATOM " == line[0:5]:
                (aname, anumb, resname, chain, resnumb, x, y, z) = read_pdb_line(line)
                if keep_membrane:
                    if resname in LIPID_RESIDUES:
                        last_anumb += 1
                        new_file_body += new_pdb_line(
                            last_anumb, aname, resname, resnumb, x, y, z, chain=" "
                        )

                    if resname in list(config.pypka_params.LIPIDS.values()):
                        aname, resname, to_include = convert_FF_atomnames(
                            config, aname, resname
                        )
                        if to_include:
                            last_anumb += 1
                            resnumb += last_resnumb
                            new_file_body += new_pdb_line(
                                last_anumb,
                                aname,
                                resname,
                                resnumb,
                                x,
                                y,
                                z,
                                chain=" ",
                            )
                if keep_ions and aname in IONS and resname == aname:
                    last_anumb += 1
                    resnumb += last_resnumb
                    new_file_body += new_pdb_line(
                        last_anumb, aname, resname, resnumb, x, y, z, chain=chain
                    )

    with open(add_to_pdb, "a") as f_new:
        f_new.write(new_file_body)


def convert_FF_atomnames(config, aname, resname):
    popc_resname = config.pypka_params.LIPIDS["POPC"]
    chol_resname = config.pypka_params.LIPIDS["cholesterol"]

    lookup = [
        ((" N  ", popc_resname), ("NTM", "CHL")),
        ((" C12", popc_resname), ("CB ", "CHL")),
        ((" C13", popc_resname), ("CN1", "CHL")),
        ((" C14", popc_resname), ("CN2", "CHL")),
        ((" C15", popc_resname), ("CN3", "CHL")),
        ((" C11", popc_resname), ("CA ", "PJ2")),
        ((" P  ", popc_resname), ("P  ", "PJ2")),
        ((" O13", popc_resname), ("OG ", "PJ2")),
        ((" O14", popc_resname), ("OB ", "PJ2")),
        ((" O12", popc_resname), ("OA ", "PJ2")),
        ((" O11", popc_resname), ("OD ", "PJ2")),
        ((" C1 ", popc_resname), ("CD ", "POX")),
        ((" C2 ", popc_resname), ("CE ", "POX")),
        ((" O21", popc_resname), ("OE ", "POX")),
        ((" C21", popc_resname), ("C1A", "POX")),
        ((" O22", popc_resname), ("O1A", "POX")),
        ((" C22", popc_resname), ("C1B", "POX")),
        ((" C3 ", popc_resname), ("CZ ", "POX")),
        ((" O31", popc_resname), ("OZ ", "POX")),
        ((" C31", popc_resname), ("C2A", "POX")),
        ((" O32", popc_resname), ("O2A", "POX")),
        ((" C32", popc_resname), ("C2B", "POX")),
        ((" C23", popc_resname), ("C1C", "POX")),
        ((" C24", popc_resname), ("C1D", "POX")),
        ((" C25", popc_resname), ("C1E", "POX")),
        ((" C26", popc_resname), ("C1F", "POX")),
        ((" C27", popc_resname), ("C1G", "POX")),
        ((" C28", popc_resname), ("C1H", "POX")),
        ((" C29", popc_resname), ("C1I", "POX")),
        (("0C21", popc_resname), ("C1J", "POX")),
        (("1C21", popc_resname), ("C1K", "POX")),
        (("2C21", popc_resname), ("C1L", "POX")),
        (("3C21", popc_resname), ("C1M", "POX")),
        (("4C21", popc_resname), ("C1N", "POX")),
        (("5C21", popc_resname), ("C1O", "POX")),
        (("6C21", popc_resname), ("C1P", "POX")),
        (("7C21", popc_resname), ("C1Q", "POX")),
        (("8C21", popc_resname), ("C1R", "POX")),
        ((" C33", popc_resname), ("C2C", "POX")),
        ((" C34", popc_resname), ("C2D", "POX")),
        ((" C35", popc_resname), ("C2E", "POX")),
        ((" C36", popc_resname), ("C2F", "POX")),
        ((" C37", popc_resname), ("C2G", "POX")),
        ((" C38", popc_resname), ("C2H", "POX")),
        ((" C39", popc_resname), ("C2I", "POX")),
        (("0C31", popc_resname), ("C2J", "POX")),
        (("1C31", popc_resname), ("C2K", "POX")),
        (("2C31", popc_resname), ("C2L", "POX")),
        (("3C31", popc_resname), ("C2M", "POX")),
        (("4C31", popc_resname), ("C2N", "POX")),
        (("5C31", popc_resname), ("C2O", "POX")),
        (("6C31", popc_resname), ("C2P", "POX")),
        ((" H3", chol_resname), (" H3", "CHO")),
        ((" C3", chol_resname), (" C3", "CHO")),
        ((" C2", chol_resname), (" C2", "CHO")),
        ((" C1", chol_resname), (" C1", "CHO")),
        (("C10", chol_resname), ("C10", "CHO")),
        (("C19", chol_resname), ("C19", "CHO")),
        ((" C9", chol_resname), (" C9", "CHO")),
        (("C11", chol_resname), ("C11", "CHO")),
        (("C12", chol_resname), ("C12", "CHO")),
        (("C13", chol_resname), ("C13", "CHO")),
        (("C18", chol_resname), ("C18", "CHO")),
        (("C17", chol_resname), ("C17", "CHO")),
        (("C20", chol_resname), ("C20", "CHO")),
        (("C22", chol_resname), ("C22", "CHO")),
        (("C23", chol_resname), ("C23", "CHO")),
        (("C24", chol_resname), ("C24", "CHO")),
        (("C25", chol_resname), ("C25", "CHO")),
        (("C27", chol_resname), ("C27", "CHO")),
        (("C26", chol_resname), ("C26", "CHO")),
        (("C21", chol_resname), ("C21", "CHO")),
        (("C16", chol_resname), ("C16", "CHO")),
        (("C15", chol_resname), ("C15", "CHO")),
        (("C14", chol_resname), ("C14", "CHO")),
        ((" C8", chol_resname), (" C8", "CHO")),
        ((" C7", chol_resname), (" C7", "CHO")),
        ((" C6", chol_resname), (" C6", "CHO")),
        ((" H6", chol_resname), (" H6", "CHO")),
        ((" C5", chol_resname), (" C5", "CHO")),
        ((" C4", chol_resname), (" C4", "CHO")),
        ((" O3", chol_resname), (" O3", "CHO")),
        (("H3'", chol_resname), ("H3'", "CHO")),
    ]

    for swap in lookup:
        old_aname = swap[0][0].strip()
        old_resname = swap[0][1]
        new_aname = swap[1][0].strip()
        new_resname = swap[1][1]
        if old_aname == aname and old_resname == resname:
            aname = new_aname
            resname = new_resname
            return aname, resname, True

    return aname, resname, False
