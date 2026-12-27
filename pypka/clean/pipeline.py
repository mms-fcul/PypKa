"""Prepare a solver input in the caller's private calculation workspace."""

from copy import deepcopy
from dataclasses import dataclass, replace
from pathlib import Path

from pypka.clean.checksites import (
    check_sites_integrity,
    fix_fixed_sites,
    make_delphi_inputfile,
)
from pypka.clean.cleaning import cleanPDB, inputPDBCheck
from pypka.clean.formats import get_chains_from_file, gro2pdb
from pypka.clean.prepare import normalize_structure
from pypka.clean.sites import identify_tit_sites
from pypka.constants import TITRABLETAUTOMERS
from pypka.molecule import Molecule
from pypka.site_id import SiteID, terminal_key, terminal_number

SOLVER_INPUT = "delphi_in_stmod.pdb"


@dataclass(frozen=True)
class PreparedStructure:
    molecules: dict[str, Molecule]
    sequence: dict[str, dict[int, str]]
    solver_input: bytes
    report: dict


def _normalize(params, report):
    source = params.f_in
    if params.f_in_extension in ("cif", "mmcif"):
        from pypka.clean.mmcif import prepare_mmcif

        report["insertions"] = prepare_mmcif(source, "input.pdb", report)
        if (params.f_structure_out or params.save_pdb) and report["remapped"]:
            raise ValueError("Cannot export remapped mmCIF identifiers to PDB")
        return "input.pdb"
    elif params.f_in_extension == "gro":
        params.setBox(gro2pdb(source, "converted.pdb"))
        source = "converted.pdb"
    report["insertions"] = normalize_structure(source, "input.pdb", report)
    return "input.pdb"


def _internal_selectors(chain, values, insertions):
    identities = [SiteID.from_legacy(chain, value) for value in values]
    keys = [site.to_internal(insertions) for site in identities]
    if len(set(keys)) != len(keys):
        raise ValueError(f"Colliding site numbers in chain {chain!r}")
    return [
        f"{terminal_number(key)}{site.terminal[0]}" if site.terminal else str(key)
        for site, key in zip(identities, keys)
    ]


def create_molecules(config, molecules, sites, insertions, source):
    if sites == "all":
        sites = {chain: ["all"] for chain in get_chains_from_file(source)}
    automatic = False
    for chain, values in sites.items():
        mapping = insertions.get(chain, {})
        if list(values) == ["all"]:
            automatic = True
            selectors = "all"
        else:
            selectors = _internal_selectors(chain, values, mapping)
            sites[chain] = selectors
        molecules[chain] = Molecule(chain, selectors, mapping, config)
    return automatic


def assign_residues(molecules, residues, source):
    if not residues:
        raise ValueError(f"Not one titrable residue was found in {source}")
    for chain, names in residues.items():
        molecule = molecules[chain]
        for number, name in names.items():
            if name in ("NTR", "CTR"):
                number = int(number)
                getattr(molecule, name).append(number)
                number = terminal_key(number)
            site = molecule.addSite(number)
            molecule.addTautomers(site, TITRABLETAUTOMERS[name], name)
    for molecule in molecules.values():
        molecule.addReferenceTautomers()
        molecule.addTautomersChargeSets()


def _select(config, source, requested, fixed_sites, insertions):
    params = config.pypka_params
    sites = requested
    if requested != "all":
        sites = {chain: list(values) for chain, values in requested.items()}
        for chain, states in fixed_sites.items():
            sites.setdefault(chain, []).extend(states)
    molecules: dict[str, Molecule] = {}
    automatic = create_molecules(config, molecules, sites, insertions, source)
    if automatic:
        residues = identify_tit_sites(
            source,
            molecules.keys(),
            nomenclature=params.ffinput,
            add_ser_thr=params.ser_thr_titration,
        )
        assign_residues(molecules, residues, source)
    else:
        _, residues = inputPDBCheck(config, source, sites, params.clean_pdb)
        for chain, molecule in molecules.items():
            molecule.loadSites(residues[chain])
    return molecules, residues, automatic


def _site_ids(molecules):
    return [
        SiteID.from_site(site)
        for molecule in molecules.values()
        for site in molecule.getSitesOrdered()
    ]


def _finish_report(report, molecules, candidates, fixed_sites, automatic):
    accepted = _site_ids(molecules)
    bridges = {
        SiteID(m.chain, *m.icodes.get(number, (number, "")))
        for m in molecules.values()
        for number in m.getCYS_bridges()
    }
    excluded = []
    for site in sorted(candidates.difference(accepted), key=str):
        if site in bridges:
            reason = "disulfide"
        elif site.to_internal(report["insertions"].get(site.chain)) in fixed_sites.get(
            site.chain, {}
        ):
            reason = "fixed"
        else:
            reason = "failed integrity check"
        excluded.append((site, reason))
    if not automatic:
        for chain, selectors in report["requested"].items():
            for selector in selectors:
                site = SiteID.from_legacy(chain, selector)
                if site not in candidates and site not in accepted:
                    excluded.append((site, "not found"))
    report.update(
        accepted=accepted, disulfides=sorted(bridges, key=str), excluded=excluded
    )


def _local_chains(requested, fixed_sites, aliases):
    if requested == "all":
        return requested, fixed_sites
    for chain in set(requested) | set(fixed_sites):
        if chain in aliases.values() or (len(chain) > 1 and chain not in aliases):
            raise ValueError(f"Unknown author chain {chain!r}")
    if not aliases:
        return requested, fixed_sites
    sites = {}
    for chain, selectors in requested.items():
        local = aliases.get(chain, chain)
        sites[local] = [
            replace(site, chain=local) if isinstance(site, SiteID) else site
            for site in selectors
        ]
    return sites, {aliases.get(c, c): states for c, states in fixed_sites.items()}


def _restore_chains(report, molecules, sequence, fixed):
    original = {v: k for k, v in report["chain_aliases"].items()}
    for molecule in molecules.values():
        molecule.chain = original.get(molecule.chain, molecule.chain)
    for mapping in (molecules, sequence, fixed, report["insertions"]):
        restored = {original.get(k, k): v for k, v in mapping.items()}
        mapping.clear()
        mapping.update(restored)
    repaired = []
    for local, key, atom in report["repaired_atoms"]:
        chain = original.get(local, local)
        number, code = report["insertions"].get(chain, {}).get(key, (key, ""))
        repaired.append((chain, f"{number}{code}" if code else number, atom))
    report["repaired_atoms"] = repaired


def prepare(config, requested, fixed_sites) -> PreparedStructure:
    """Resolve sites, prepare atoms and return results independent of scratch files."""
    report = {"requested": deepcopy(requested), "repaired_atoms": []}
    params = config.pypka_params
    source = _normalize(params, report)
    aliases = report.get("chain_aliases", {})
    requested, fixed_sites = _local_chains(requested, fixed_sites, aliases)
    molecules, residues, automatic = _select(
        config, source, requested, fixed_sites, report["insertions"]
    )
    candidates = set(_site_ids(molecules))
    if config.pypka_params.clean_pdb:
        residues = cleanPDB(
            config, source, "TMP.pdb", molecules, residues, automatic, report=report
        )
        source = "TMP.pdb"

    for molecule in molecules.values():
        molecule.deleteAllSites()
    check_sites_integrity(config, source, molecules, residues)
    # PDB2PQR aliases a blank chain to "_"; reports retain the author chain.
    prepared_fixed = {
        key: {
            SiteID.from_legacy(molecule.chain, site).to_internal(molecule.icodes): state
            for site, state in fixed_sites[molecule.chain].items()
        }
        for key, molecule in molecules.items()
        if molecule.chain in fixed_sites
    }
    sequence = make_delphi_inputfile(
        config, source, SOLVER_INPUT, molecules, prepared_fixed
    )
    if fixed_sites:
        fix_fixed_sites(molecules, prepared_fixed, SOLVER_INPUT)
    author_fixed = {
        molecules[key].chain: states for key, states in prepared_fixed.items()
    }
    if "chain_aliases" in report:
        original = {v: k for k, v in aliases.items()}
        candidates = {replace(s, chain=original.get(s.chain, s.chain)) for s in candidates}
        _restore_chains(report, molecules, sequence, author_fixed)
    _finish_report(report, molecules, candidates, author_fixed, automatic)
    return PreparedStructure(
        molecules, sequence, Path(SOLVER_INPUT).read_bytes(), report
    )
