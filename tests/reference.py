"""Independent answers for PypKa: a closed-form solver and exact statistics."""

import itertools
import math
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from pypka import Titration
from pypka.pb_backends.ngpb import NGPBBackend

FIXTURES = Path(__file__).resolve().parent
KTP_GRO = FIXTURES / "ktp/ktp_gro/ktp.gro"
KTP_PDB = FIXTURES / "ktp/ktp_pdb_allsites/ktp.pdb"

COULOMB = 560.7  # e^2 / (4 pi eps0 kT) in Angstrom
EPSILON = 40.0
DEBYE_LENGTH = 9.6
DESOLVATION = 0.8


def green(positions, radii):
    """Screened Coulomb potential (kT/e) between unit charges."""
    distance = np.linalg.norm(positions[:, None] - positions[None], axis=-1)
    contact = np.maximum(np.maximum(radii[:, None], radii[None]), 1)
    distance = np.maximum(distance, contact)
    return COULOMB / EPSILON / distance * np.exp(-distance / DEBYE_LENGTH)


def born(charges, radii):
    return -COULOMB / 2 * (1 / 2 - 1 / 80) * np.sum(charges**2 / np.maximum(radii, 1))


def read_atoms(molecule):
    n = molecule.natoms
    return SimpleNamespace(
        positions=np.array([list(molecule.p_atpos[i]) for i in range(n)]),
        radii=np.array(molecule.p_rad3[:n]),
        charges=np.array(molecule.p_chrgv4[:n]),
    )


class CoulombBackend(NGPBBackend):
    """Read atoms with the default backend and solve with a pairwise formula."""

    def __init__(self, config, solved):
        super().__init__(config)
        self.solved = solved

    def solve(self, molecule, acent, filename, kind, scale):
        atoms = read_atoms(molecule)
        self.solved.append(
            SimpleNamespace(kind=kind, name=filename, acent=acent, **vars(atoms))
        )
        potential = green(atoms.positions, atoms.radii) @ atoms.charges
        return scale * born(atoms.charges, atoms.radii), potential.tolist()

    def solve_model_compound(self, molecule, acent, filename, logfile):
        return self.solve(molecule, acent, filename, "model", 1)

    def solve_titrating_molecule(self, molecule, acent, filename, logfile):
        return self.solve(molecule, acent, filename, "whole", DESOLVATION)


def titrate_tripeptide(
    shift=(0, 0, 0), box=None, sites=("1N", "1", "2C"), chain="A", run="all", **params
):
    lines = KTP_GRO.read_text().splitlines()
    size = box or [float(value) for value in lines[-1].split()[:3]]
    moved = lines[:2]
    for line in lines[2:-1]:
        point = [float(line[i : i + 8]) for i in (20, 28, 36)]
        point = [value + delta for value, delta in zip(point, shift)]
        if box:
            point[:2] = [value % edge for value, edge in zip(point[:2], box)]
        moved.append(line[:20] + "".join(f"{value:8.3f}" for value in point))
    moved.append("".join(f"{edge:10.5f}" for edge in size))
    Path("tripeptide.gro").write_text("\n".join(moved) + "\n")
    settings = dict(
        structure="tripeptide.gro",
        clean_pdb=False,
        epsin=2,
        ionicstr=0.1,
        pbc_dimensions=2 if box else 0,
        ncpus=1,
        pH="0,14",
        pHstep=1,
        mcsteps=2000,
        mc_convergence="disabled",
        progress=False,
    )
    settings.update(params)
    if settings["pbc_dimensions"] == 2:
        settings.setdefault("pb_solver", "delphi4py")
    fixed = settings.pop("fixed_sites", None)
    debug = settings.pop("debug", False)
    return Titration(
        settings, sites={chain: list(sites)}, fixed_sites=fixed, debug=debug, run=run
    )


def pkints(calculation):
    return {
        (site.res_name, site.res_number, tautomer.name): tautomer.pKint
        for site in calculation
        for tautomer in site.getOrderedTautomersList()
        if not tautomer.isRefTautomer()
    }


def read_states(sts, residue):
    """Model pKa and charges of every neutral state, then of the charged one."""
    states = []
    for path in sorted(Path(sts).glob(f"{residue}tau*.st")):
        header, *rows = path.read_text().split("\n", 1)
        rows = [row.split() for row in rows[0].splitlines() if row.strip()]
        neutral, charged = sorted(
            ({row[1]: float(row[column]) for row in rows} for column in (-2, -1)),
            key=lambda charges: abs(sum(charges.values())),
        )
        states.append((float(header), neutral))
    return states + [(None, charged)]


class ExpectedTitration:
    """Recomputes a Coulomb titration from the prepared atoms and .st files."""

    def __init__(self, calculation, cutoff=math.inf):
        atoms = read_atoms(calculation._solver)
        potential = green(atoms.positions, atoms.radii)
        sts = calculation.config.pypka_params.sts_path
        self.sites = list(calculation)
        self.pkint = []
        self.free, self.protons, shifts = [], [], []
        for site in self.sites:
            states = read_states(sts, site.res_name)
            index = [site.molecule.getArrayPosition(i) for i in site.atoms.values()]
            names = list(site.atoms)
            hydrogens = [i for i, name in zip(index, names) if name[0] == "H"]
            center = atoms.positions[hydrogens].mean(axis=0)
            near = np.linalg.norm(atoms.positions - center, axis=1) <= cutoff
            background = np.where(near, atoms.charges, 0)
            background[index] = 0
            energies, vectors = [], []
            for _, charges in states:
                vector = np.zeros(len(atoms.charges))
                vector[index] = [charges[name] for name in names]
                self_energy = born(vector[index], atoms.radii[index])
                energies.append(
                    (DESOLVATION - 1) * self_energy + background @ potential @ vector
                )
                vectors.append(vector)
            acid = sum(states[-1][1].values()) < -0.5
            sign = 1 if acid else -1
            pkint = [
                pk + sign * (energies[-1] - energy) / math.log(10)
                for (pk, _), energy in zip(states, energies[:-1])
            ]
            self.pkint.append(pkint)
            self.free.append([-sign * pk * math.log(10) for pk in pkint] + [0])
            self.protons.append([int(acid)] * len(pkint) + [int(not acid)])
            shifts.append([vectors[-1] - vector for vector in vectors])
        # PypKa takes the sign of a pair energy from the charged states.
        self.pair = {}
        for i, j in itertools.combinations(range(len(shifts)), 2):
            sign = (1 if self.protons[i][-1] else -1) * (
                1 if self.protons[j][-1] else -1
            )
            self.pair[i, j] = [
                [sign * abs(a @ potential @ b) for b in shifts[j]] for a in shifts[i]
            ]

    def occupancy(self, pH):
        """Mean protonation of each site by enumerating every configuration."""
        total, mean = 0.0, np.zeros(len(self.sites))
        for state in itertools.product(*map(lambda free: range(len(free)), self.free)):
            protons = np.array([p[s] for p, s in zip(self.protons, state)])
            energy = sum(f[s] for f, s in zip(self.free, state))
            energy += sum(w[state[i]][state[j]] for (i, j), w in self.pair.items())
            weight = math.exp(-energy - math.log(10) * pH * protons.sum())
            total += weight
            mean += weight * protons
        return mean / total

    def pkas(self, low=-10, high=25):
        result = []
        for i in range(len(self.sites)):
            a, b = low, high
            for _ in range(40):
                middle = (a + b) / 2
                a, b = (middle, b) if self.occupancy(middle)[i] > 0.5 else (a, middle)
            result.append(a)
        return result
