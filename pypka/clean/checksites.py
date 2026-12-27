import logging
from dataclasses import dataclass, field
from typing import TYPE_CHECKING

from pypka.clean.forcefield import DISULFIDE_ATOMS, main_chains, solver_residue
from pypka.clean.formats import new_pdb_line, read_pdb_line
from pypka.constants import (
    PROTEIN_RESIDUES,
    REGULARTITRATINGRES,
    TITRABLERESIDUES,
    TITRABLETAUTOMERS,
)
from pypka.site_id import SiteID, terminal_key

if TYPE_CHECKING:
    from pypka.titsite import Titsite

logger = logging.getLogger(__name__)


def warn_integrity_check_failed(resnumb, resname):
    warn = "{0} {1} failed integrity check".format(resnumb, resname)
    logger.warning(warn)


def addSiteAndTautomers(molecule, resnumb, resname, termini_resname=None):
    if resname in TITRABLETAUTOMERS:
        ntautomers = TITRABLETAUTOMERS[resname]
    else:
        for res in REGULARTITRATINGRES:
            if res[0:2] == resname[0:2]:
                ntautomers = TITRABLETAUTOMERS[res]
    sID = molecule.addSite(resnumb)
    molecule.addTautomers(sID, ntautomers, resname, termini_resname=termini_resname)


def check_CYS_bridge(config, res_atoms, resnumb):
    if set(res_atoms) == DISULFIDE_ATOMS[config.pypka_params.ff_family]:
        warn = "CYS-{0} is assumed to be participating in a SS-bond".format(resnumb)
        logger.warning(warn)
        return True
    else:
        return False


def _check_disulfide(config, molecule, resnumb, resname, cur_atoms, ter):
    if ter == "NTR":
        cur_atoms = set(cur_atoms) - {"H1", "H2", "H3"}
        cur_atoms.add("H")
    elif ter == "CTR":
        cur_atoms = set(cur_atoms) - {"HO11", "HO12", "HO21", "HO22", "O1", "O2"}
        cur_atoms.update(("H", "O"))
    if check_CYS_bridge(config, cur_atoms, resnumb):
        if config.pypka_params.ff_family == "CHARMM":
            molecule.correct_names[resnumb] = "SSB"
    elif resnumb in molecule.CYS_bridges:
        warn_integrity_check_failed(resnumb, resname)


def _validate_residue(config, resname, cur_atoms, ter):
    # Corrects weird tautomer residue names like GL4
    if resname not in PROTEIN_RESIDUES:
        for res in REGULARTITRATINGRES:
            if res[0:2] == resname[0:2]:
                resname = res

    disabled = not config.pypka_params.ser_thr_titration and resname in ("SER", "THR")
    if disabled and not ter:
        return None
    titrating = not disabled and (not ter or resname in TITRABLERESIDUES)
    terminal_ok, site_ok = check_integrity(
        config, resname, list(cur_atoms), titrating, ter
    )
    return resname, terminal_ok, site_ok


def check_site(config, molecule, resnumb, sites, resname, cur_atoms, ter=None):
    validated = _validate_residue(config, resname, cur_atoms, ter)
    if validated is None:
        return
    resname, integrity_terminal, integrity_site = validated

    if integrity_terminal:
        ter_resnumb = terminal_key(resnumb)
        addSiteAndTautomers(molecule, ter_resnumb, ter, termini_resname=resname)
    elif ter:
        warn_integrity_check_failed(resnumb, ter)

    if resnumb in sites:
        if integrity_site:
            addSiteAndTautomers(molecule, resnumb, resname)
            if resname == "CYS":
                molecule.correct_names[resnumb] = "CY0"
        else:
            warn_integrity_check_failed(resnumb, resname)
    elif resnumb in molecule.CYS_bridges or resname == "CYS":
        _check_disulfide(config, molecule, resnumb, resname, cur_atoms, ter)


@dataclass
class _Residue:
    chain: str
    number: int
    name: str
    atoms: list[str] = field(default_factory=list)


def _residues(lines):
    """Yield contiguous atom blocks, including the last block without a TER."""
    current = None
    for line in lines:
        if line.startswith("TER"):
            if current is not None:
                yield current
                current = None
            continue
        if not line.startswith("ATOM "):
            continue
        atom, _, name, chain, number, *_ = read_pdb_line(line)
        if current is None or (chain, number) != (current.chain, current.number):
            if current is not None:
                yield current
            current = _Residue(chain, number, name)
        elif current.name in ("NTR", "CTR"):
            current.name = name
        current.atoms.append(atom)
    if current is not None:
        yield current


def check_sites_integrity(config, filename, molecules, chains_res):
    with open(filename) as stream:
        for residue in _residues(stream):
            molecule = molecules.get(residue.chain)
            if molecule is None:
                continue
            if residue.number in molecule.NTR:
                terminal = "NTR"
            elif residue.number in molecule.CTR:
                terminal = "CTR"
            elif residue.name in TITRABLERESIDUES:
                terminal = None
            else:
                continue
            check_site(
                config,
                molecule,
                residue.number,
                chains_res[residue.chain],
                residue.name,
                residue.atoms,
                terminal,
            )

    for molecule in molecules.values():
        # Adding the reference tautomer to each site
        molecule.addReferenceTautomers()
        # Assigning a charge set to each tautomer
        molecule.addTautomersChargeSets()

    if config.debug:
        print("exiting check_sites_integrity")


def _state_atoms(filename):
    with open(filename) as stream:
        next(stream, None)
        return [line.split()[1] for line in stream]


def _consume_atoms(required, remaining, resname, debug):
    complete = True
    for name in required:
        if name in remaining:
            remaining.remove(name)
        else:
            complete = False
            if debug:
                print((name, "not in", resname))
    return complete


def check_integrity(config, resname, res_atoms, is_titrating, ter=None):
    if config.debug:
        print("###### INTEGRITY CHECK ######")
        print(resname)
        print(res_atoms)
    integrity = None
    integrity_ter = None

    if ter:
        st = "{}/{}tau1.st".format(config.pypka_params["sts_path"], ter)
        integrity_ter = _consume_atoms(
            _state_atoms(st), res_atoms, resname, config.debug
        )

    if is_titrating:
        main_chain_atoms = main_chains[config.pypka_params["ff_family"]]
        complete = _consume_atoms(
            main_chain_atoms[ter or "main"], res_atoms, resname, False
        )
        if not complete and not ter:
            return integrity_ter, False
        # Side-chain integrity uses the base database, not the selected terminal variant.
        params = config.pypka_params
        required = _state_atoms(f"{params.ffs_dir}/{params.ffID}/sts/{resname}tau1.st")
        integrity = _consume_atoms(required, res_atoms, resname, config.debug)
        if config.debug:
            print((required, res_atoms))
            print(("i", integrity))
        if res_atoms and integrity:
            raise ValueError(f"Unexpected atoms in {resname}: {res_atoms}")

    return integrity_ter, integrity


def make_whole(points, origin, box):
    """Move each point to its periodic image in x and y closest to the origin."""
    return [
        [
            value - edge * round((value - start) / edge)
            for value, start, edge in zip(point[:2], origin, box)
        ]
        + [point[2]]
        for point in points
    ]


def calculate_site_centers(atoms, hydrogens, box=None):
    """Return the bounding-box midpoint and hydrogen centroid in angstroms."""
    if box is not None:
        origin = atoms[0]
        atoms = make_whole(atoms, origin, box)
        hydrogens = make_whole(hydrogens, origin, box)
    focus = [(min(axis) + max(axis)) / 2 for axis in zip(*atoms)]
    hx, hy, hz = 0, 0, 0
    for x, y, z in hydrogens:
        hx += x
        hy += y
        hz += z
    count = len(hydrogens)
    return focus, (hx / count, hy / count, hz / count)


@dataclass
class _SiteCoordinates:
    atoms: list[tuple[float, float, float]] = field(default_factory=list)
    hydrogens: list[tuple[float, float, float]] = field(default_factory=list)

    def apply(self, site, box):
        if not self.hydrogens:
            raise ValueError(
                f"Site {site.getName()}{site.res_number} appears to have no Hydrogen atoms"
            )
        focus, centroid = calculate_site_centers(self.atoms, self.hydrogens, box)
        if box is None:
            site.addCenter(focus)
        else:
            site.addCenter(focus, boxsize=box[0], box_z=box[2])
        site.addCenterH(centroid)


def _assign_atom(molecule, position, number, residue, atom, serial, xyz, coordinates):
    site = molecule.sites.get(number)
    molecule.addAtom(atom, serial, position, site is not None)
    if site is None or atom not in site.getRefTautomer().charge_set:
        return residue
    site.addAtom(atom, serial)
    if site not in coordinates:
        coordinates[site] = _SiteCoordinates()
    points = coordinates[site]
    points.atoms.append(xyz)
    if atom.startswith("H"):
        points.hydrogens.append(xyz)
    return site.getRefTautomerName()


def _solver_atom(params, molecule, fixed, record, position, coordinates):
    atom, serial, residue, chain, number, x, y, z = record
    if (
        residue == "HIS"
        and atom == "HD1"
        and (molecule is None or number not in molecule.sites)
    ):
        return None
    if molecule is not None:
        if number in molecule.NTR and atom in params.NTR_atoms:
            number, residue = terminal_key(number), "NTR"
        elif number in molecule.CTR and atom in params.CTR_atoms:
            number, residue = terminal_key(number), "CTR"
        residue = molecule.correct_names.get(number, residue)
        atom = molecule.correct_atoms.get(number, {}).get(atom, atom)
    residue = solver_residue(residue, params.ff_family, number in fixed)
    if molecule is not None:
        residue = _assign_atom(
            molecule, position, number, residue, atom, serial, (x, y, z), coordinates
        )
    return new_pdb_line(position, atom, residue, number, x, y, z, chain=chain)


def make_delphi_inputfile(config, f_in, f_out, molecules, fixed_sites):
    records: list[str] = []
    coordinates: dict[Titsite, _SiteCoordinates] = {}
    box = None
    max_box = [0.0, 0.0, 0.0]
    sequence: dict[str, dict[int, str]] = {}
    with open(f_in) as f:
        for line in f:
            if line.startswith("ATOM"):
                record = read_pdb_line(line)
                _, _, residue, chain, number, *xyz = record
                max_box = list(map(max, max_box, xyz))
                sequence.setdefault(chain, {}).setdefault(number, residue)
                output = _solver_atom(
                    config.pypka_params,
                    molecules.get(chain),
                    fixed_sites.get(chain, {}),
                    record,
                    len(records),
                    coordinates,
                )
                if output is not None:
                    records.append(output)
            elif line.startswith("CRYST1"):
                parts = line.split()
                box = [float(i) for i in parts[1:4]]

    periodic_box = config.resolve_geometry(box or max_box)
    with open(f_out, "w") as f_new:
        f_new.writelines(records)
        f_new.write("TER\nENDMDL\n")
    for site, points in coordinates.items():
        points.apply(site, periodic_box)
    return sequence


def _validate_prepared_states(molecules, fixed_sites):
    for chain in fixed_sites:
        for site, state in list(fixed_sites[chain].items()):
            if isinstance(site, str) and site[-1] in "NC":
                del fixed_sites[chain][site]
                site = SiteID.from_legacy(chain, site).to_internal()
                fixed_sites[chain][site] = state
            if site not in molecules[chain].sites:
                raise ValueError(f"Fixed site {chain}:{site} was not prepared")
            if state > len(molecules[chain].sites[site].tautomers):
                raise ValueError(f"Invalid fixed state {state} for {chain}:{site}")


def fix_fixed_sites(molecules, fixed_sites, fname):
    _validate_prepared_states(molecules, fixed_sites)
    for chain, molecule in molecules.items():
        for number in fixed_sites.get(chain, {}):
            site = molecule.sites.pop(number)
            molecule.sites_order.remove(site)

    new_pdb_content = ""
    with open(fname) as f:
        for line in f:
            if line.startswith("ATOM "):
                aname, anumb, resname, chain, resnumb, x, y, z = read_pdb_line(line)
                if resnumb in fixed_sites.get(chain, {}):
                    resname = "{}{}".format(
                        resname[:-1], str(fixed_sites[chain][resnumb])
                    )
                new_pdb_content += new_pdb_line(
                    anumb, aname, resname, resnumb, x, y, z, chain=chain
                )
            else:
                new_pdb_content += line
    with open(fname, "w") as f:
        f.write(new_pdb_content)
