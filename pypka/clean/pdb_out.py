"""Write protonation states using only the prepared atoms in this calculation."""

from collections import defaultdict
from dataclasses import dataclass
import logging

from pypka.clean import forcefield as ff
from pypka.clean.formats import new_pdb_line, read_pdb_line, read_pqr_line

logger = logging.getLogger(__name__)


@dataclass(frozen=True)
class _State:
    number: int
    name: str
    remove: tuple
    rename: dict


def _select_states(sites, ph, family):
    protomers, conversions = {
        "amber": (ff.AMBER_protomers, ff.gromos2amber),
        "charmm": (ff.CHARMM_protomers, ff.gromos2charmm),
        "gromos_cph": (ff.GROMOS_protomers, {}),
    }[family]
    remarks = [
        f"REMARK     PypKa assigned protonation states @ pH {ph}\n",
        "REMARK     Residue    Avg Prot   State Prob    Taut Prob\n",
    ]
    states = {}
    for site in sites:
        name = site.getName()
        tautomer, (state_prob, taut_prob) = site.getMostProbTaut(ph)
        number = site.getResNumber()
        index = tautomer - 1
        for new_name, options in protomers[name].items():
            if index in options:
                remove = options[index]
                break
        else:
            raise ValueError(f"No {family} protomer for {name} state {tautomer}")
        average = site.getTitrationCurve()[ph]
        if state_prob < 0.75:
            logger.warning(
                "%s%s protonation state probability: %s, tautomer probability: %s",
                name,
                number,
                state_prob,
                taut_prob,
            )
        remarks.append(
            f"REMARK     {name:<5}{number:<6}    {average:.2f}         "
            f"{state_prob:.2f}         {taut_prob:.2f}\n"
        )
        if name in ("NTR", "CTR"):
            new_name = site.termini_resname
        rename = conversions.get(name, {}).get(index, {})
        states[site.molecule.chain, site.res_number] = _State(
            number, new_name, tuple(remove), rename
        )
    return remarks, states


def _restoration_atoms(molecules, states, family):
    """Separate missing hydrogens from entire chains outside the calculation."""
    if family == "charmm":
        sidechain, backbone = ff.CHARMM_Hs, ff.CHARMM_mainchain_Hs
    else:
        sidechain, backbone = ff.AMBER_Hs, ff.AMBER_mainchain_Hs
    hydrogens = defaultdict(list)
    leftovers = []
    with open("Hs.pqr") as source:
        for line in source:
            if not line.startswith("ATOM "):
                continue
            atom, _, name, chain, number, x, y, z, _, _ = read_pqr_line(line)
            if chain not in molecules:
                leftovers.append((atom, name, number, x, y, z, chain, line[26]))
                continue
            if not atom.startswith("H") or atom in ("H1", "H2", "H3"):
                continue
            key = molecules[chain].chain, number
            if (
                key in states
                and atom in sidechain.get(name, ())
                and atom not in backbone
            ):
                continue
            hydrogens[key].append((atom, x, y, z))
    return hydrogens, leftovers


def _selected_atom(line, molecules, states):
    atom, serial, name, chain, number, x, y, z = read_pdb_line(line)
    molecule = molecules.get(chain)
    if molecule is None or serial not in molecule.atoms_tit_res:
        return None
    if molecule.atoms_tit_res[serial]:
        state = states[molecule.chain, number]
        if atom in state.remove:
            return None
        atom = state.rename.get(atom, atom)
        number = state.number
        # Terminal atoms share the side-chain protomer's residue name, if any.
        name = states.get((molecule.chain, number), state).name
    if number in molecule.getCYS_bridges():
        name = "CYX"
    original, icode = molecule.icodes.get(number, (number, " "))
    fields = atom, name[:3], original, x, y, z, molecule.chain, icode
    return (molecule.chain, number), fields


def _selected_records(content, molecules, states):
    """Collect all names before filling missing hydrogens at the first atom."""
    records = []
    excluded = defaultdict(set)
    for (chain, _), state in states.items():
        excluded[chain, state.number].update(state.remove)
    for line in content:
        if line.startswith("ATOM "):
            selected = _selected_atom(line, molecules, states)
            if selected:
                key, atom = selected
                excluded[key].add(atom[0])
                records.append(selected)
        elif not line.startswith("ENDMDL"):
            records.append(line)
    return records, excluded


def _coordinate_lines(content, molecules, states, hydrogens, leftovers):
    records, excluded = _selected_records(content, molecules, states)
    serial = 0
    for record in records:
        if isinstance(record, str):
            yield record
            continue
        key, atom = record
        serial += 1
        yield new_pdb_line(serial, *atom)
        _, name, number, _, _, _, chain, icode = atom
        for hydrogen, x, y, z in reversed(hydrogens.pop(key, ())):
            # Keep the original output serials even when a duplicate is skipped.
            serial += 1
            if hydrogen not in excluded[key]:
                excluded[key].add(hydrogen)
                yield new_pdb_line(
                    serial, hydrogen, name, number, x, y, z, chain, icode
                )
    for atom in leftovers:
        serial += 1
        yield new_pdb_line(serial, *atom)


def write_output_structure(config, sites, molecules, delphi_input_content):
    params = config.pypka_params
    family = params["ff_structure_out"].lower()
    remarks, states = _select_states(sites, float(params["f_structure_out_pH"]), family)
    # PDB preparation temporarily represents a blank chain by an underscore.
    chains = {m.chain: m for m in molecules.values()}
    chains.update(molecules)
    hydrogens, leftovers = _restoration_atoms(chains, states, family)
    with open(params["f_structure_out"], "w") as output:
        output.writelines(remarks)
        output.writelines(
            _coordinate_lines(
                delphi_input_content, chains, states, hydrogens, leftovers
            )
        )
