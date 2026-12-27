"""Versioned MC inputs. Site order is the row order of every state array."""

import json
from dataclasses import asdict
from pathlib import Path

import numpy as np

from pypka import __version__
from pypka.constants import TERMINAL_OFFSET, TITRABLETAUTOMERS
from pypka.molecule import Molecule
from pypka.site_id import SiteID, terminal_number

VERSION = 1
ARRAYS = (
    "npossible_states",
    "possible_states_g",
    "possible_states_occ",
    "interactions",
    "interactions_look",
    "states_ddG",
)


def save_energies(config, energies):
    params = config.pypka_params
    parallel = config.parallel_params
    pb = config.delphi_params
    mc = config.mc_params
    path = Path(params.save_mc_energies)
    provenance = {
        "pypka_version": __version__,
        "force_field": params.ffID,
        "temperature": params.temp,
        "pb_solver": pb.pb_solver,
        "delphi": {
            k: getattr(pb, k)
            for k in (
                "epsin",
                "epssol",
                "ionicstr",
                "pbc_dim",
                "gsize",
                "scaleP",
                "scaleM",
            )
        },
    }
    data = {
        "schema_version": VERSION,
        # Re-saving a replay must not attribute its PB energies to a new run.
        "provenance": getattr(parallel, "energy_provenance", provenance),
        "mc": {
            k: getattr(mc, k)
            for k in (
                "seed",
                "eqsteps",
                "mcsteps",
                "mc_convergence",
                "couple_min",
                "pH_values",
            )
        },
        "sequence": (
            getattr(parallel, "sequence", None) if params.sites == "all" else None
        ),
        "all_sites": [
            f"{s.molecule.chain}_{s.res_name}_{s.res_number}"
            for s in parallel.all_sites
        ],
        "sites": [
            {
                "id": asdict(SiteID.from_site(s)),
                "internal_number": s.res_number,
                "residue_name": s.res_name,
                "termini_resname": s.termini_resname,
            }
            for s in parallel.all_sites
        ],
        "states_ddG": parallel.states_ddG,
        **energies,
    }
    if path.suffix.lower() == ".npz":
        # Only the quadratic matrix needs binary storage. JSON preserves null
        # padding and ragged rows without NumPy object arrays or pickle.
        matrix = data.pop("interactions")
        with path.open("wb") as f:
            np.savez_compressed(
                f, interactions=matrix, metadata=json.dumps(data, allow_nan=False)
            )
    else:
        if isinstance(data["interactions"], np.ndarray):
            data["interactions"] = data["interactions"].tolist()
        with path.open("w") as f:
            json.dump(data, f, allow_nan=False)


def _read(params):
    if not params.load_mc_energies:
        return params.load_mc_energies_dict
    path = Path(params.load_mc_energies)
    if path.suffix.lower() == ".npz":
        with np.load(path, allow_pickle=False) as archive:
            data = json.loads(archive["metadata"].item())
            data["interactions"] = archive["interactions"]
            return data
    with path.open() as f:
        return json.load(f)


def _legacy_site(label):
    chain, name, number = label.rsplit("_", 2)
    return {
        "id": {"chain": chain},
        "residue_name": name,
        "internal_number": int(number),
    }


def _restore_identity(molecule, record, versioned):
    number = record["internal_number"]
    name = record["residue_name"]
    if type(number) is not int:
        raise ValueError("Saved MC site numbers must be integers")
    if number in molecule.sites:
        raise ValueError(f"Duplicate saved MC site {molecule.chain}:{number}")
    terminal = name if name in ("NTR", "CTR") else None
    key = terminal_number(number) if terminal else number
    if terminal:
        getattr(molecule, terminal).append(key)
    if versioned:
        identity = SiteID(**record["id"])
        if identity.insertion_code or not 0 < identity.residue_number < TERMINAL_OFFSET:
            molecule.icodes.setdefault(
                key, (identity.residue_number, identity.insertion_code)
            )
        if (
            identity.to_internal(molecule.icodes) != number
            or identity.terminal != terminal
        ):
            raise ValueError(f"Inconsistent saved MC site identity: {identity}")
    molecule.input_sites.append(str(key))
    return molecule.addSite(number)


def _restore_sites(config, data, records):
    molecules = {}
    if not records or len(records) != len(data["npossible_states"]):
        raise ValueError("Saved MC site count does not match the state arrays")
    for i, record in enumerate(records):
        chain = record["id"]["chain"]
        name = record["residue_name"]
        number = record["internal_number"]
        if chain not in molecules:
            molecules[chain] = Molecule(chain, [], {}, config)
        molecule = molecules[chain]
        if chain != next(reversed(molecules)):
            raise ValueError("Saved MC sites must be grouped by chain")
        count = data["npossible_states"][i]
        if name not in TITRABLETAUTOMERS or count != TITRABLETAUTOMERS[name] + 1:
            raise ValueError(f"Invalid saved MC residue or state count for {name}")

        # Molecule.loadSites moves CTR to the end, which would silently assign
        # saved states to the wrong residues. Restore in exact array order.
        site = _restore_identity(molecule, record, "schema_version" in data)
        site.setTautomers(count - 1, name)
        site.addReferenceTautomer()
        site.setTerminiResname(record.get("termini_resname", ""))
        occupancy = data["possible_states_occ"][i][:count]
        if list(occupancy) == [1] * (count - 1) + [0]:
            site.setType("a")
        elif list(occupancy) == [0] * (count - 1) + [1]:
            site.setType("c")
        else:
            raise ValueError(f"Invalid saved MC state occupancies for {chain}:{number}")
    return molecules


def load_energies(config):
    """Restore MC input arrays and molecules without rerunning preprocessing."""
    parallel = config.parallel_params
    try:
        data = _read(config.pypka_params)
        if not isinstance(data, dict):
            raise ValueError("Saved MC energies must be an object")
        if "schema_version" not in data:
            records = [_legacy_site(label) for label in data["all_sites"]]
        elif data["schema_version"] == VERSION:
            records = data["sites"]
        else:
            raise ValueError(
                f"Unsupported MC energy schema version: {data['schema_version']}"
            )
        molecules = _restore_sites(config, data, records)
        for name in ARRAYS:
            setattr(parallel, name, data[name])
        parallel.energy_provenance = data.get("provenance")
        sequence = data.get("sequence")
        parallel.sequence = None
        if sequence:
            parallel.sequence = {
                chain: {int(n): residue for n, residue in residues.items()}
                for chain, residues in sequence.items()
            }
            # Cleaning may alias a blank PDB chain to "_" in the chain map
            # while the molecule retains the original space in its site IDs.
            if (
                " " in molecules
                and "_" not in molecules
                and " " not in sequence
                and "_" in sequence
            ):
                molecules = {
                    "_" if chain == " " else chain: molecule
                    for chain, molecule in molecules.items()
                }
        parallel.all_sites = [
            s for m in molecules.values() for s in m.getSitesOrdered()
        ]
        return molecules
    except (KeyError, IndexError, AttributeError, TypeError) as exc:
        raise ValueError(f"Invalid saved MC energies: {exc}") from exc
