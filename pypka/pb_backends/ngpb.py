import os
import shutil
import subprocess
import tempfile
from ctypes import addressof, c_char, c_double, c_int, memmove, sizeof

from pypka.pb_backends.base import PBBackend

# DelPhi (and thus delphi4py) uses this temperature when none is given.
# ngpb-lite uses 298.15 K by default, which would shift every energy by 0.3%.
DELPHI_TEMPERATURE = 297.3342119

# radius assigned to atoms that carry charge but have no radius
MIN_RADIUS = 0.001

# ngpb-lite meshes
MESH_SHAPES = {"octree": 0, "local": 3, "graded": 3}

# Graded mesh: distances (A) to the charged atoms of the site within which the cells
# are at most 1, 2 and 4 times 1/scaleM wide, and maximum width (A) in the molecule.
# The model compound needs less, as its error does not cancel that of the protein and
# is several times smaller.
GRADED_RADII = (4.0, 8.0, 12.0)
MODEL_GRADED_RADII = (2.0, 4.0, 8.0)
GRADED_MAX_CELL = 2.0

# A mesh with fewer quadrants was not refined around the molecule
MIN_QUADRANTS = 4096

PROBE_RADIUS = 1.4

# Fraction of the uniformly refined box and of the outer (root) box that the
# solute spans. The lower PERFIL2, the farther the outer boundary.
PERFIL1 = 0.8
PERFIL2 = 0.2

# 1-norm of the residual. The energies change by less than 1e-6 kT below it.
TOLERANCE = 1e-4

# Last system solved by this process, as (geometry, mesh, system, results). It is reused if
# only the charges change, as is the case among the tautomers of a site. If the mesh changes
# too, as among the sites of a molecule, only the surface is reused. The results are those
# of the tautomers of the site that were solved together, by their charges.
_prepared: list = []


def _import_ngpb():
    try:
        import nextgenpb_lite
    except ImportError as err:
        raise ImportError(
            'pb_solver "ngpb_lite" requires the nextgenpb_lite package. '
            "Install it with 'pixi install -e ngpb' from the PypKa repository "
            "or follow https://github.com/concept-lab/NextGenPB/tree/nextgenpb-lite"
        ) from err
    return nextgenpb_lite


def _clean(text):
    return text.strip().upper()


def _data_lines(path):
    """Yields the parameter records of a DelPhi radius/charge file.

    Comment lines start with ! and are followed by one header line.
    """
    with open(path) as f:
        lines = f.read().splitlines()

    header_index = 0
    while header_index < len(lines) and lines[header_index].startswith("!"):
        header_index += 1
    header = lines[header_index].strip().split(" ")[0]
    first_record = header_index + 1

    return header, [line for line in lines[first_record:] if line.strip()]


def read_siz_file(path):
    """Radii as {(atom, residue, number, chain): radius}"""
    header, lines = _data_lines(path)

    pk_style = header == "atom__resnumbc_radius_"
    if not pk_style and not header.startswith("atom__res_radius"):
        raise ValueError("unknown header format in radius file {}".format(path))

    radii = {}
    for line in lines:
        line = line.ljust(17)
        if pk_style:
            key = (
                _clean(line[0:6]),
                _clean(line[6:9]),
                _clean(line[9:13]),
                _clean(line[13:14]),
            )
            radius = line[14:22]
        else:
            key = (_clean(line[0:6]), _clean(line[6:9]), "", "")
            radius = line[9:17]
        radii[key] = float(radius)
    return radii


def read_crg_file(path):
    """Charges as {(atom, residue, number, chain): charge}"""
    _, lines = _data_lines(path)

    charges = {}
    for line in lines:
        line = line.ljust(22)
        key = (
            _clean(line[0:6]),
            _clean(line[6:9]),
            _clean(line[9:13]),
            _clean(line[13:14]),
        )
        charges[key] = float(line[14:22])
    return charges


def find_radius(radii, atom, res, number, chain):
    """Most specific radius record, as DelPhi does."""
    for key in (
        (atom, res, number, chain),
        (atom, res, number, ""),
        (atom, res, "", ""),
        (atom, "", "", ""),
        (atom[:1], "", "", ""),
    ):
        if key in radii:
            return radii[key]
    return None


def find_charge(charges, atom, res, number, chain):
    """Most specific charge record, as DelPhi does."""
    for key in (
        ("*", "", "", chain),
        (atom, res, number, chain),
        (atom, res, number, ""),
        (atom, res, "", chain),
        (atom, res, "", ""),
        (atom, "", number, chain),
        (atom, "", number, ""),
        (atom, "", "", chain),
        (atom, "", "", ""),
    ):
        if key in charges:
            return charges[key]
    return 0.0


def pqr_radius(molecule, i):
    """Radius of atom i in the ngpb-lite input, None if the atom is left out.

    ngpb-lite sets the radius of atoms without radius to 1 A. Those without
    charge do not influence the result and are left out. Charged ones are
    given a minimal radius.
    """
    radius = molecule.p_rad3[i]
    if radius > 0.0:
        return radius
    if molecule.p_chrgv4[i] == 0.0:
        return None
    return MIN_RADIUS


class NGPBMolecule:
    """Atoms of the system, with the same data layout as delphi4py.DelPhi4py.

    The atom arrays are ctypes arrays so that PypKa can handle the molecules
    of both backends in the same way.
    """

    def __init__(self, in_crg, in_siz, in_pdb, logfile=None):
        self.float_type = c_double

        radii = read_siz_file(in_siz)
        charges = read_crg_file(in_crg)

        atoms = []
        with open(in_pdb) as f:
            for line in f:
                if line.startswith("ATOM "):
                    atoms.append(line.rstrip("\n").ljust(54))

        self.natoms = len(atoms)
        self.reset_data()

        warnings = []
        for i, line in enumerate(atoms):
            atinf = line[11:26]
            atom = _clean(atinf[0:5])
            res = _clean(atinf[6:9])
            chain = _clean(atinf[10:11])
            number = _clean(atinf[11:15])

            self.atinf[i].value = atinf.encode()
            self.p_atpos[i][0] = float(line[30:38])
            self.p_atpos[i][1] = float(line[38:46])
            self.p_atpos[i][2] = float(line[46:54])

            radius = find_radius(radii, atom, res, number, chain)
            if radius is None:
                radius = 0.0
                warnings.append(
                    "WARNING: no radius found for {} {} {}".format(atom, res, number)
                )
            self.p_rad3[i] = radius
            self.p_chrgv4[i] = find_charge(charges, atom, res, number, chain)

        if logfile:
            with open(logfile, "w") as f:
                f.write("{} atoms read from {}\n".format(self.natoms, in_pdb))
                f.write("\n".join(warnings) + "\n")

    def reset_data(self):
        self.charged_atoms = []
        self.charge_sets = []
        self.p_atpos = (self.float_type * 3 * self.natoms)()
        self.p_rad3 = (self.float_type * self.natoms)()
        self.p_chrgv4 = (self.float_type * self.natoms)()
        self.atinf = (c_char * 15 * self.natoms)()
        self.p_iatmed = (c_int * (self.natoms + 1))()
        for i in range(self.natoms + 1):
            self.p_iatmed[i] = 1

    def changeStructureSize(
        self, p_atpos, p_rad3, p_chrgv4, atinf, p_iatmed, extra_atoms=None, natoms=None
    ):
        if not extra_atoms:
            extra_atoms = []
        if not natoms:
            natoms = self.natoms

        self.natoms = natoms + len(extra_atoms)

        self.p_atpos = (self.float_type * 3 * self.natoms)()
        memmove(
            addressof(self.p_atpos),
            addressof(p_atpos),
            min(sizeof(p_atpos), sizeof(self.p_atpos)),
        )
        self.p_rad3 = (self.float_type * self.natoms)()
        memmove(
            addressof(self.p_rad3),
            addressof(p_rad3),
            min(sizeof(p_rad3), sizeof(self.p_rad3)),
        )
        self.p_chrgv4 = (self.float_type * self.natoms)()
        memmove(
            addressof(self.p_chrgv4),
            addressof(p_chrgv4),
            min(sizeof(p_chrgv4), sizeof(self.p_chrgv4)),
        )
        self.atinf = (c_char * 15 * self.natoms)()
        memmove(
            addressof(self.atinf),
            addressof(atinf),
            min(sizeof(atinf), sizeof(self.atinf)),
        )
        self.p_iatmed = (c_int * (self.natoms + 1))()
        memmove(
            addressof(self.p_iatmed),
            addressof(p_iatmed),
            min(sizeof(p_iatmed), sizeof(self.p_iatmed)),
        )

        atom_index = natoms - 1
        for atom in extra_atoms:
            atom_index += 1
            self.p_atpos[atom_index][0] = atom[0]
            self.p_atpos[atom_index][1] = atom[1]
            self.p_atpos[atom_index][2] = atom[2]
            self.p_rad3[atom_index] = atom[3]
            self.p_chrgv4[atom_index] = atom[4]
            self.atinf[atom_index].value = atom[5]
            self.p_iatmed[atom_index + 1] = 1

        return self.natoms

    def get_atpos(self):
        return self.p_atpos

    def get_rad3(self):
        return self.p_rad3

    def get_chrgv4(self):
        return self.p_chrgv4

    def get_atinf(self):
        return self.atinf

    def get_iatmed(self):
        return self.p_iatmed

    def __str__(self):
        return "NGPBMolecule with {} atoms".format(self.natoms)


class NGPBBackend(PBBackend):
    """ngpb-lite: finite element solver on an adaptive octree mesh.

    There is no focusing. The fine mesh is either restricted to the surroundings
    of the charged atoms of the site ("graded") or to a box around the site
    ("local"), or uniform around the whole molecule ("octree"). The model
    compound always uses the same mesh type.
    """

    name = "ngpb_lite"

    def __init__(self, config):
        super().__init__(config)
        self.ngpb = _import_ngpb()

    def create_molecule(self, in_crg, in_siz, in_pdb, logfile):
        molecule = NGPBMolecule(in_crg, in_siz, in_pdb, logfile)
        if self.config.delphi_params["ngpb_mesh"] == "local":
            self.check_local_box(molecule)
        return molecule

    def check_local_box(self, molecule):
        """Rejects local boxes for which ngpb-lite leaves its mesh undefined.

        ngpb-lite halves the outer box at most 5 times to get to the size of the
        local box. If that is not enough it uses an uninitialised value, which
        gives either an empty mesh or one with billions of cells.
        """
        params = self.config.delphi_params
        scale = params["scaleM"]
        n_grid = params["gsize"] - 1

        positions = []
        radii = []
        for i in range(molecule.natoms):
            radius = pqr_radius(molecule, i)
            if radius is not None:
                positions.append(molecule.p_atpos[i])
                radii.append(radius)
        if not radii:
            return

        extent = max(
            max(p[axis] for p in positions) - min(p[axis] for p in positions)
            for axis in range(3)
        )
        outer_size = extent + 2 * (max(radii) + 2 * PROBE_RADIUS)

        size = 1.0 / scale
        levels = 0
        while levels < 28:
            size *= 2
            levels += 1
            if outer_size / size < PERFIL2:
                break

        min_n_grid = 2 ** max(levels - 5, 0)
        if n_grid < min_n_grid:
            raise ValueError(
                "gsize is too small for ngpb_lite with this molecule and scaleM: "
                "use gsize >= {0} or a smaller scaleM".format(min_n_grid + 1)
            )

    def get_options(self, acent, pqr_name, radii):
        params = self.config.delphi_params
        mesh = params["ngpb_mesh"]

        options = {
            "filename": pqr_name,
            "mesh_shape": MESH_SHAPES[mesh],
            "scale": params["scaleM"],
            "perfil1": PERFIL1,
            "perfil2": PERFIL2,
            "bc_type": 2,
            "molecular_dielectric_constant": params["epsin"],
            "solvent_dielectric_constant": params["epssol"],
            "ionic_strength": params["ionicstr"],
            "T": DELPHI_TEMPERATURE,
            "calc_energy": 1,
            "calc_coulombic": 0,
            "atoms_write": 1,
            "surface_type": 0,
            "surface_parameter": 1.4,
            "number_of_threads": 1,
            "linear_solver": "mixed",
            "tolerance": TOLERANCE,
        }
        if mesh == "local":
            options.update(
                n_grid=params["gsize"] - 1,
                cx_foc=acent[0],
                cy_foc=acent[1],
                cz_foc=acent[2],
            )
        elif mesh == "graded":
            options.update(refine_radii=radii, max_cell=GRADED_MAX_CELL)
        return self.ngpb.PBOptions(**options)

    @staticmethod
    def write_pqr(molecule, indexes, path):
        """Writes the atoms with the given indexes.

        The charges only tell which atoms the graded mesh is refined around, as
        the actual ones are given to each solve.
        """
        charged = set(molecule.charged_atoms)
        lines = []
        for number, i in enumerate(indexes, 1):
            radius = pqr_radius(molecule, i)
            charge = float(i in charged)

            atinf = molecule.atinf[i].value.decode()
            name = atinf[0:5].strip().replace(" ", "_") or "X"
            res = atinf[6:9].strip().replace(" ", "_") or "UNK"
            lines.append(
                "ATOM {:>6d} {} {} A {:>4d} {:8.3f} {:8.3f} {:8.3f} {:9.5f} {:8.4f}\n".format(
                    number,
                    name,
                    res,
                    number,
                    molecule.p_atpos[i][0],
                    molecule.p_atpos[i][1],
                    molecule.p_atpos[i][2],
                    charge,
                    radius,
                )
            )

        with open(path, "w") as f:
            f.writelines(lines)
            f.write("END\n")

    @staticmethod
    def read_site_potential(path, indexes, natoms):
        """Potential at every atom of the molecule (zero if not available)."""
        sitpot = [0.0] * natoms
        with open(path) as f:
            for line in f:
                if not line.strip():
                    continue
                # columns may touch each other
                pqr_index = int(line[:8])
                sitpot[indexes[pqr_index - 1]] = float(line.split()[-1])
        return sitpot

    def get_charge_sets(self, molecule, indexes):
        """Current charges, followed by the others to solve with them."""
        charge_sets = [dict(enumerate(molecule.p_chrgv4))]
        # the results are not kept in debug mode
        if not self.config.debug:
            charge_sets += molecule.charge_sets
        # same precision as in the pqr file
        rounded = (
            tuple(round(charges.get(i, 0.0), 5) for i in indexes)
            for charges in charge_sets
        )
        return list(dict.fromkeys(rounded))

    def solve(self, molecule, acent, filename, logfile, radii=GRADED_RADII):
        # atoms that ngpb-lite can handle
        indexes = [
            i for i in range(molecule.natoms) if pqr_radius(molecule, i) is not None
        ]
        options = self.get_options(acent, "system.pqr", radii)
        geometry = (indexes, bytes(molecule.p_atpos), bytes(molecule.p_rad3))
        mesh = (options, molecule.charged_atoms)
        charge_sets = self.get_charge_sets(molecule, indexes)
        charges = charge_sets[0]

        system = None
        if _prepared and _prepared[0][0] == geometry and not self.config.debug:
            _, last_mesh, system, results = _prepared[0]
            if last_mesh == mesh and charges in results:
                return results[charges]
            _prepared.clear()
            workdir = system.workdir
        else:
            self.close()
            workdir = tempfile.mkdtemp(prefix=logfile + "_", dir=os.getcwd())
            last_mesh = None
        if last_mesh != mesh:
            self.write_pqr(molecule, indexes, os.path.join(workdir, "system.pqr"))

        try:
            if system is None:
                system = self.ngpb.prepare(
                    options=options, workdir=workdir, omp_num_threads=1
                )
            elif last_mesh != mesh:
                system.reload(options)
            solved = system.solve_many(charge_sets)
            result = solved[-1]
            if any(res.polarization_energy is None for res in solved):
                raise subprocess.CalledProcessError(
                    0, "ngpb-lite", result.stdout, result.stderr
                )
        except subprocess.CalledProcessError as err:
            raise Exception(
                "ngpb-lite failed (exit code {0}) in {1}:\n{2}\n{3}".format(
                    err.returncode, workdir, err.stdout[-2000:], err.stderr
                )
            ) from err

        # ngpb-lite does not refine the mesh when the local box is much smaller
        # than the outer box, and then returns zero potentials without an error
        if result.num_quadrants is not None and result.num_quadrants < MIN_QUADRANTS:
            raise Exception(
                "ngpb-lite built a degenerate mesh of {0} quadrants in {1}. "
                "The local box (gsize / scaleM) is too small, increase gsize "
                "or decrease scaleM.".format(result.num_quadrants, workdir)
            )

        results = {
            key: (
                res.polarization_energy,
                self.read_site_potential(
                    res.output_files["phi_on_atoms"], indexes, molecule.natoms
                ),
            )
            for key, res in zip(charge_sets, solved)
        }

        _prepared.append((geometry, mesh, system, results))
        return results[charges]

    def close(self):
        # the files of failed runs are kept, as these are not in _prepared
        while _prepared:
            _, _, system, _ = _prepared.pop()
            system.close()
            if not self.config.debug:
                shutil.rmtree(system.workdir, ignore_errors=True)

    def solve_titrating_molecule(self, molecule, acent, filename, logfile):
        return self.solve(molecule, acent, filename, logfile)

    def solve_model_compound(self, molecule, acent, filename, logfile):
        return self.solve(molecule, acent, filename, logfile, MODEL_GRADED_RADII)
