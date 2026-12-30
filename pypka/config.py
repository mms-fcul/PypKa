import logging
import os
import re
from copy import deepcopy
from dataclasses import dataclass
from decimal import Decimal
from math import ceil, isfinite
from multiprocessing import get_all_start_methods, get_context
from pprint import pformat

from psutil import cpu_count

from pypka.clean.forcefield import FAMILIES
from pypka.constants import (
    IGNORED_PARAMS,
    MANDATORY_PARAMS,
    NGPB_MESHES,
    PB_SOLVERS,
    TITRABLETAUTOMERS,
)
from pypka.pb_backends import delphi_supported
from pypka.site_id import SiteID

logger = logging.getLogger(__name__)


SITE_PARAMETER = re.compile(r"(fixed_sites|sites)(?:_(\S+))?")
INPUT_PATHS = ("f_in", "f_crg", "f_siz", "load_mc_energies")
OUTPUT_PATHS = (
    "f_out",
    "f_prot_out",
    "f_all_prot_out",
    "f_structure_out",
    "coupled_sites_output",
    "save_pdb",
    "save_mc_energies",
)


def _valid_chain(chain):
    return isinstance(chain, str) and (
        len(chain) == 1 or re.fullmatch(r"[a-zA-Z0-9_.-]+", chain) is not None
    )


def validate_sites(sites):
    if sites == "all":
        return
    if not isinstance(sites, dict) or not sites:
        raise ValueError("sites must be 'all' or a nonempty chain dictionary")
    automatic = set()
    for chain, values in sites.items():
        if not _valid_chain(chain):
            raise ValueError(f"Invalid sites chain {chain!r}")
        if not isinstance(values, (tuple, list)) or not values:
            raise ValueError(f"Expected a nonempty site list for chain {chain!r}")
        automatic.add("all" in values)
        if "all" in values:
            if len(values) != 1:
                raise ValueError("Cannot combine 'all' with other sites")
        elif len({SiteID.from_legacy(chain, value) for value in values}) != len(values):
            raise ValueError(f"Duplicate site in chain {chain!r}")
    if len(automatic) > 1:
        raise ValueError("Cannot mix automatic and explicit sites across chains")


def _fixed_chain(chain, states, active_sites):
    active = {SiteID.from_legacy(chain, value) for value in active_sites}
    normalized = {}
    for key, state in states.items():
        identifier = SiteID.from_legacy(chain, key)
        if identifier.insertion_code:
            raise ValueError(f"Unsupported insertion code in fixed_sites: {key!r}")
        site = (
            identifier.to_legacy() if identifier.terminal else identifier.residue_number
        )
        if identifier in active or site in normalized:
            raise ValueError(f"Duplicate or conflicting fixed_sites entry {site!r}")
        maximum = TITRABLETAUTOMERS.get(
            identifier.terminal, max(TITRABLETAUTOMERS.values())
        )
        if type(state) is not int or not 0 <= state <= maximum:
            raise ValueError(f"Invalid fixed_sites state {state!r} for site {site}")
        normalized[site] = state
    return normalized


def validate_fixed_sites(fixed_sites, sites):
    """Normalize residue numbers without losing terminal N/C identifiers."""
    if fixed_sites is None:
        return {}
    if not isinstance(fixed_sites, dict):
        raise ValueError("fixed_sites must be a chain dictionary")
    normalized = {}
    for chain, states in fixed_sites.items():
        if not _valid_chain(chain) or not isinstance(states, dict):
            raise ValueError(f"Invalid fixed_sites dictionary for chain {chain!r}")
        if not states:
            continue
        if sites == "all" or any("all" in values for values in sites.values()):
            raise ValueError("fixed_sites requires explicit sites")
        normalized[chain] = _fixed_chain(chain, states, sites.get(chain, []))
    if normalized:
        for chain in sites:
            normalized.setdefault(chain, {})
    return normalized


def default_mp_context():
    """Workers are forked from a clean process that has already imported PypKa.

    Where that is not supported, each of them starts from scratch.
    """
    if "forkserver" not in get_all_start_methods():
        return get_context("spawn")
    context = get_context("forkserver")
    context.set_forkserver_preload(["pypka.main"])
    return context


@dataclass(frozen=True)
class Settings:
    """Validated settings before workspace, geometry and solver adjustments."""

    pypka_params: "PypKaConfig"
    delphi_params: "DelPhiConfig"
    mc_params: "MCConfig"


class Config:
    """Calculation-owned effective parameters and mutable runtime state."""

    def __init__(self, parameters, sites, debug=False, mp_context=None):
        self.mp_context = default_mp_context() if mp_context is None else mp_context
        self.pypka_params = PypKaConfig(deepcopy(sites))
        self.pypka_params["debug"] = debug
        self.delphi_params = DelPhiConfig()
        self.mc_params = MCConfig()
        self.parallel_params = ParallelConfig()
        self.filter_params(deepcopy(parameters))

    @property
    def debug(self):
        return self.pypka_params.debug

    def getConfigObj(self, name):
        if name in self.pypka_params:
            return self.pypka_params
        elif name in self.delphi_params:
            return self.delphi_params
        elif name in self.mc_params:
            return self.mc_params
        else:
            return None

    def filter_params(self, parameters):
        names = self._canonicalize(parameters)
        self._check_conflicts(parameters, names)
        self._validate_required()
        self._resolve_defaults(parameters)
        # The replay payload is already detached from the caller and read-only.
        payload = self.pypka_params.load_mc_energies_dict
        self.settings = Settings(
            deepcopy(self.pypka_params, {id(payload): payload}),
            deepcopy(self.delphi_params),
            deepcopy(self.mc_params),
        )

    def _canonicalize(self, parameters):
        strict = self.pypka_params.check_param_type(
            "strict", parameters.get("strict", False), bool
        )
        seen = {}
        is_cif = str(parameters.get("structure", "")).lower().endswith((".cif", ".mmcif"))
        for param_name, param_value in parameters.items():
            if not isinstance(param_name, str):
                raise ValueError(f"Expected a parameter name, got {param_name!r}")
            site_param = SITE_PARAMETER.fullmatch(param_name)
            if (
                (site_param and (is_cif or len(site_param[2] or "") <= 1))
                or param_name in IGNORED_PARAMS
                or param_name == "strict"
            ):
                continue
            canonical = self.pypka_params.convert_param_name(param_name)
            config_obj = self.getConfigObj(canonical)
            if config_obj is None or canonical not in config_obj.input_type:
                info = "{} is not a valid parameter.".format(param_name)
                if strict:
                    raise ValueError(info)
                logger.warning(info)
                continue
            if canonical in seen:
                raise ValueError(
                    f"Conflicting parameters {seen[canonical]} and {param_name}"
                )
            seen[canonical] = param_name
            if canonical == "box":
                param_value = self.pypka_params.parse_box(param_value)
            config_obj[canonical] = param_value
        return seen.keys()

    @staticmethod
    def _check_conflicts(parameters, seen):
        if "pH" in parameters and {"pHmin", "pHmax"} & seen:
            raise ValueError("Cannot combine pH with pHmin or pHmax")
        if (
            "structure_output" in seen
            and {"f_structure_out", "f_structure_out_pH", "ff_structure_out"} & seen
        ):
            raise ValueError("Conflicting structure_output parameters")
        if "load_mc_energies" in seen and "load_mc_energies_dict" in seen:
            raise ValueError(
                "Cannot combine load_mc_energies and load_mc_energies_dict"
            )

    def _validate_required(self):
        for param_name in MANDATORY_PARAMS:
            config_obj = self.getConfigObj(param_name)
            if not (config_obj and config_obj[param_name] is not None):
                raise IOError(
                    'Required input parameter "{0}" '
                    "is not defined.".format(param_name)
                )

        validate_sites(self.pypka_params.sites)

    def _resolve_defaults(self, parameters):
        self.pypka_params.set_structure_extension()
        self.pypka_params.set_ncpus()
        self.pypka_params.set_radii_charges_paths()
        self.pypka_params.readTermini()

        self.mc_params.set_pH_values(parameters)

        if self.pypka_params["structure_output"]:
            self.pypka_params.set_structure_output(self.mc_params["pH_values"])
        self.pypka_params.validate_output_paths()

        if (
            self.pypka_params["isoelectric_point"]
            and self.pypka_params["sites"] != "all"
        ):
            warn_message = (
                "The isoelectric point can only be calculated when titrating all sites."
            )
            raise ValueError(warn_message)

        if self.delphi_params["pbc_dim"] == 2:
            self.delphi_params.set_nonlinear_params(self.pypka_params, parameters)

        self.delphi_params.check_solver_support()

        if "lipid_definition" in parameters:
            self.pypka_params.define_lipids(parameters["lipid_definition"])

    def resolve_paths(self):
        params = self.pypka_params
        for key in INPUT_PATHS + OUTPUT_PATHS:
            if params[key]:
                params[key] = os.path.abspath(params[key])
        params.validate_output_paths()

    def resolve_geometry(self, detected_box):
        params = self.pypka_params
        if not params.box:
            params.setBox(detected_box)
        if self.delphi_params.pbc_dim == 2:
            self.delphi_params.redefineScale(params.box)
            return params.box
        return None


class ParametersDict:
    input_conversion = {
        "structure": "f_in",
        "grid_fill": "perfil",
        "pbc_dimensions": "pbc_dim",
        "convergence": "maxc",
        "output": "f_out",
        "logfile": "f_log",
        "titration_output": "f_prot_out",
        "titration_curve": "f_all_prot_out",
        "clean": "clean_pdb",
    }

    def __init__(self):
        self.input_special_conditions = {}
        self.input_type = {}

    def convert_param_name(self, name):
        if name in self.input_conversion.keys():
            return self.input_conversion[name]
        return name

    def check_param_type(self, param_name, param_value, param_type, msg=""):
        """Checks if param_value is of type param_type

        If param_value is not of param_type, it tries to convert into the desired type.
        An error is raised if the conversion is not possible.

        Args:
            param_name (str): name of the parameter
            param_value: value of the parameter
            param_type (type): desired type for the parameter
            msg (str): error help message

        Returns:
            param_type: param_value is returned with the type param_type
        """
        if param_type is bool:
            if isinstance(param_value, bool):
                return param_value
            if isinstance(param_value, str):
                token = param_value.strip().lower()
                if token in ("false", "no", "true", "yes"):
                    return token in ("true", "yes")
            raise ValueError(
                f'Input parameter "{param_name}" must be a boolean (true/false or yes/no)'
            )

        try:
            if param_type in (int, float) and isinstance(param_value, bool):
                raise ValueError
            value = (
                param_value
                if isinstance(param_value, param_type)
                else param_type(param_value)
            )
            if (
                param_type is int
                and not isinstance(param_value, str)
                and value != param_value
            ):
                raise ValueError
        except (ValueError, TypeError, OverflowError) as error:
            raise ValueError(
                f'Input parameter "{param_name}" is not {param_type}\n {msg}'
            ) from error
        if param_type is float and not isfinite(value):
            raise ValueError(f'Input parameter "{param_name}" must be finite')
        return value

    def check_conditions(self, param_name, param_value):
        if param_name in self.input_type:
            param_type = self.input_type[param_name]
            param_value = self.check_param_type(param_name, param_value, param_type)
        else:
            logger.warning(
                "parameter {} is not being checked for type. "
                "Please warn the development team.".format(param_name)
            )

        if param_name in self.input_special_conditions:
            condition = self.input_special_conditions[param_name]
            if condition == ">0":
                if param_value <= 0:
                    raise ValueError(
                        'Input parameter "{0}" is not greater than zero.'.format(
                            param_name
                        )
                    )
            elif param_value not in condition:
                raise ValueError(
                    'Input parameter "{0}" is not in {1}'.format(param_name, condition)
                )

        return param_value

    def __getitem__(self, name):
        name = self.convert_param_name(name)
        if name not in self.__dict__:
            raise Exception("{} not in {}".format(name, self.name))
        return self.__dict__[name]

    def __setitem__(self, name, key):
        name = self.convert_param_name(name)
        key = self.check_conditions(name, key)

        self.__dict__[name] = key

    def __contains__(self, item):
        item = self.convert_param_name(item)
        return item in self.__dict__

    def __str__(self):
        self_dict = self.get_clean_params()
        return "# {} Parameters\n{}\n".format(self.name, pformat(self_dict))

    def get_clean_params(self):
        self_dict = {}
        for key, value in self.__dict__.items():
            if key not in self.not_to_print and key not in (
                "name",
                "not_to_print",
                "log",
            ):
                self_dict[key] = value
        return self_dict


class PypKaConfig(ParametersDict):
    """Configuration parameters"""

    def __init__(self, sites):
        super().__init__()

        self.name = "PypKa"
        self.not_to_print = [
            "tmpsites",
            "temp",
            "input_special_conditions",
            "input_type",
            "NTR_atoms",
            "CTR_atoms",
            "box",
        ]

        self.sites = sites
        self.tmpsites = {}
        self.pid = os.getpid()
        self.debug = False
        self.progress = True
        self.ncpus = None
        self.temp = 298

        self.CpHMD_mode = False

        # Paths
        self.file_dir = os.path.dirname(os.path.abspath(__file__))
        self.ffs_dir = os.path.dirname(__file__)

        # File Naming
        self.f_in = None
        self.f_in_extension = None
        self.f_out = None
        self.f_prot_out = None
        self.f_all_prot_out = None
        self.f_structure_out = None

        # Output File
        self.structure_output = None
        self.coupled_sites_output = None
        self.f_structure_out_pH = None
        self.ff_structure_out = None
        self.isoelectric_point = None
        self.save_pdb = None
        self.save_mc_energies = None
        self.load_mc_energies = None
        self.load_mc_energies_dict = None

        # Force Field
        self.f_crg = None
        self.f_siz = None
        self.ffID = "G54A7"
        self.ff_family = "GROMOS"
        self.sts = "sts"
        self.NTR_atoms = None
        self.CTR_atoms = None
        self.LIPIDS = {}

        # Preprocessing parameters
        self.ffinput = "GROMOS"
        self.clean_pdb = True
        self.pdb2pqr_inputfile = "input_clean.pdb"
        self.pdb2pqr_h_opt = True
        self.preserve_heavy_atoms = True
        self.remove_hs = True
        self.keep_ions = False
        self.ser_thr_titration = True

        self.cutoff = -1
        self.slice = 0.05
        self.box = []

        # Parameters Validity
        self.input_special_conditions = {
            "temp": ">0",
            "ffID": tuple(FAMILIES),
            "ffinput": ("GROMOS", "AMBER", "CHARMM"),
            "ff_structure_out": ("gromos_cph", "amber", "charmm"),
        }
        self.input_type = {
            "debug": bool,
            "progress": bool,
            "ncpus": int,
            "temp": float,
            "f_in": str,
            "f_out": str,
            "f_prot_out": str,
            "f_all_prot_out": str,
            "f_structure_out": str,
            "f_structure_out_pH": float,
            "ff_structure_out": str,
            "structure_output": str,
            "coupled_sites_output": str,
            "isoelectric_point": bool,
            "ffID": str,
            "ff_family": str,
            "ffinput": str,
            "cutoff": float,
            "slice": float,
            "clean_pdb": bool,
            "pdb2pqr_h_opt": bool,
            "preserve_heavy_atoms": bool,
            "remove_hs": bool,
            "keep_ions": bool,
            "ser_thr_titration": bool,
            "f_crg": str,
            "f_siz": str,
            "box": list,
            "CpHMD_mode": bool,
            "save_pdb": str,
            "save_mc_energies": str,
            "load_mc_energies": str,
            "load_mc_energies_dict": dict,
            "ffs_dir": str,
            "sts": str,
        }

    def check_conditions(self, param_name, param_value):
        value = super().check_conditions(param_name, param_value)
        if param_name == "ncpus" and value != -1 and value < 1:
            raise ValueError("ncpus must be -1 or a positive integer")
        if param_name == "cutoff" and value != -1 and value <= 0:
            raise ValueError("cutoff must be -1 or positive")
        if param_name == "slice" and not 0 < value <= 0.5:
            raise ValueError("slice must be in (0, 0.5]")
        return value

    def parse_box(self, dimensions):
        if isinstance(dimensions, str):
            dimensions = dimensions.split(",")
        if not isinstance(dimensions, (tuple, list)) or len(dimensions) != 3:
            raise ValueError("box requires three dimensions")
        lengths = [self.check_param_type("box", length, float) for length in dimensions]
        if min(lengths) <= 0:
            raise ValueError("box dimensions must be positive")
        return lengths

    def validate_output_paths(self):
        paths = {}
        for name in INPUT_PATHS + OUTPUT_PATHS:
            if not self[name]:
                continue
            path = os.path.realpath(self[name])
            if name in OUTPUT_PATHS:
                for other, previous in paths.items():
                    if path == previous or (
                        os.path.exists(path)
                        and os.path.exists(previous)
                        and os.path.samefile(path, previous)
                    ):
                        kind = "input" if other in INPUT_PATHS else "output"
                        raise ValueError(
                            f"{name} would overwrite {kind} {other}: {path}"
                        )
            paths[name] = path

    def set_structure_extension(self):
        structure = self["structure"]
        f_in_parts = structure.split(".")
        if len(f_in_parts) <= 1:
            raise ValueError(
                'Input parameter "structure" is not a string containing a file extension.\n '
                "Ex: structure.pdb or structure.gro or structure.pqr"
            )

        extension = f_in_parts[-1].lower().replace("pqr", "pdb")
        if extension not in ("gro", "pdb", "cif", "mmcif"):
            raise ValueError(
                'Input parameter "structure" is not a string containing a valid file extension.\n '
                "Ex: structure.pdb or structure.gro or structure.pqr"
            )

        self.f_in_extension = extension

    def setBox(self, box):
        self["box"] = box

    def set_ncpus(self):
        ncpus = self["ncpus"]
        if ncpus == -1:
            self["ncpus"] = cpu_count(logical=False) or 1

    def set_radii_charges_paths(self):
        self.ffs_dir = os.path.abspath(self.ffs_dir)
        file_path = os.path.join(self["ffs_dir"], self["ffID"])
        if not self["f_crg"]:
            self["f_crg"] = "{}/DataBaseT.crg".format(file_path)
        if not self["f_siz"]:
            self["f_siz"] = "{}/DataBaseT.siz".format(file_path)

        self["ff_family"] = FAMILIES[self.ffID]
        if self.ff_family != "GROMOS":
            self["ser_thr_titration"] = False

        if not os.path.isfile(self["f_crg"]):
            raise Exception(
                "DelPhi charges database file {} does not exist.".format(self["f_crg"])
            )
        elif not os.path.isfile(self["f_siz"]):
            raise Exception(
                "DelPhi radii database file {} does not exist.".format(self["f_siz"])
            )

    def define_lipids(self, lipids):
        for lipid in lipids:
            resname = lipids[lipid]
            self.LIPIDS[lipid] = resname

    def set_structure_output(self, pH_values):
        structure_output = self["structure_output"].split(",")
        msg = (
            'CLI Example: "structure_output": ("structure.pdb", 7, "amber")\n '
            "API Example: structure_output = structure.pdb, 7, amber"
        )
        if len(structure_output) != 3:
            raise ValueError(
                'Input parameter "structure_output" is not a tuple containing a filename, '
                "the desired pH value and force field naming scheme.\n{0}".format(msg)
            )

        outfilename = structure_output[0].strip("()\"' ")
        if not outfilename:
            raise ValueError("structure_output requires a nonempty filename")
        pH = structure_output[1].strip("()\"' ")
        ff_out = structure_output[2].strip("()\"' ").lower()

        pH = self.check_param_type("structure_output_pH", pH, float, msg)

        self["f_structure_out"] = outfilename
        self["f_structure_out_pH"] = pH
        self["ff_structure_out"] = ff_out

        if pH not in pH_values:
            pH_values.append(pH)
            pH_values.sort()
            # raise Exception(
            #    f"pH value specified in structure_output ({pH}) must be compatible "
            #    f"with pH values being calculated ({pH_values})."
            # )

    def readTermini(self):
        self.sts_path = "{0}/{1}/{2}/".format(self.ffs_dir, self.ffID, self.sts)

        NTR_atoms = []
        ntr_fname = "{}/NTRtau1.st".format(self.sts_path)
        with open(ntr_fname) as f:
            for line in f:
                parts = line.split()
                if len(parts) > 1:
                    NTR_atoms.append(parts[1].strip())
        CTR_atoms = []
        ctr_fname = "{}/CTRtau1.st".format(self.sts_path)
        with open(ctr_fname) as f:
            for line in f:
                parts = line.split()
                if len(parts) > 1:
                    CTR_atoms.append(parts[1].strip())
        self.NTR_atoms = NTR_atoms
        self.CTR_atoms = CTR_atoms

    def redefine_f_in(self, new_f_in):
        self["f_in"] = new_f_in
        self.set_structure_extension()


class DelPhiConfig(ParametersDict):
    """DelPhi configuration parameters"""

    def __init__(self):
        super().__init__()

        self.name = "DelPhi"
        self.not_to_print = [
            "reference_charges",
            "input_type",
            "input_special_conditions",
            "lookup_atoms",
            "focusing_scales",
        ]

        self.perfil = 0.9
        self.adaptive_focusing = True
        # Grid scales of the focusing stages, set once the sites are known
        self.focusing_scales = None
        self.gsize = 81
        self.scaleP = 1
        self.scaleM = 4
        self.precision = "single"
        self.ionicstr = 0.1
        self.bndcon = 3
        self.maxc = 1e-4
        self.nlit = 500
        self.nlit_fine = 500
        self.nonit = 0
        self.relfac = 0.75
        self.relpar = 0.75
        self.pbx = False
        self.pby = False
        self.epssol = 80.0
        self.pbc_dim = 0
        self.epsin = 20.0

        self.truncated_grid = False
        self.lookup_atoms = None

        # -1 NanoShaper off
        # 0 connolly surface
        # 1 skin
        # 2 blobby
        # 3 mesh
        # 4 msms
        self.nanoshaper = -1

        self.reference_charges = None

        # Poisson-Boltzmann solver: "delphi4py" or "ngpb_lite"
        self.pb_solver = "ngpb_lite"
        # ngpb_lite only. "graded": finest around the charged atoms of the site
        # "local": fine octree only in a box around the titrating site
        # "octree": uniform fine octree covering the whole solute
        self.ngpb_mesh = "graded"

        self.input_type = {
            "perfil": float,
            "adaptive_focusing": bool,
            "gsize": int,
            "scaleP": float,
            "scaleM": float,
            "precision": str,
            "ionicstr": float,
            "bndcon": int,
            "maxc": float,
            "nlit": int,
            "nlit_fine": int,
            "nonit": int,
            "relfac": float,
            "relpar": float,
            "pbx": bool,
            "pby": bool,
            "epssol": float,
            "pbc_dim": int,
            "epsin": float,
            "nanoshaper": int,
            "truncated_grid": bool,
            "pb_solver": str,
            "ngpb_mesh": str,
        }

        self.input_special_conditions = {
            "scaleP": ">0",
            "scaleM": ">0",
            "maxc": ">0",
            "gsize": ">0",
            "perfil": ">0",
            "ionicstr": ">0",
            "nlit": ">0",
            "nlit_fine": ">0",
            "epssol": ">0",
            "epsin": ">0",
            "bndcon": (1, 2, 3, 4),
            "precision": ("single", "double"),
            "pbc_dim": (0, 2),
            "nanoshaper": (0, 1, 2, 3, 4, -1),
            "pb_solver": PB_SOLVERS,
            "ngpb_mesh": NGPB_MESHES,
        }

    def check_conditions(self, param_name, param_value):
        value = super().check_conditions(param_name, param_value)
        if param_name == "gsize" and (value < 3 or value % 2 == 0):
            raise ValueError("gsize must be an odd integer of at least 3")
        if param_name == "nonit" and value < 0:
            raise ValueError("nonit cannot be negative")
        if param_name == "perfil" and value > 1:
            raise ValueError("grid_fill (perfil) cannot exceed 1")
        if param_name == "relfac" and not 0 <= value <= 1:
            raise ValueError("relfac must be in [0, 1]")
        if param_name == "relpar" and not 0 <= value <= 2:
            raise ValueError("relpar must be in [0, 2]")
        return value

    def set_nonlinear_params(self, pypka_config, input_params):
        if self["relfac"] != 0.2 and "relfac" not in input_params:
            self["relfac"] = 0.2
        if self["nonit"] != 5 and "nonit" not in input_params:
            self["nonit"] = 5
        if pypka_config["cutoff"] == -1 and "cutoff" not in input_params:
            pypka_config["cutoff"] = 5

    def check_solver_support(self):
        """Raise if the selected solver can not handle the requested system."""
        if self["pb_solver"] != "ngpb_lite":
            return

        if delphi_supported():
            hint = ' Install with pip install "pypka[delphi]" and set pb_solver = delphi4py.'
        else:
            hint = " DelPhi (pb_solver = delphi4py) is only available on x86-64 Linux."
        if self["pbc_dim"] == 2:
            raise ValueError(
                'pb_solver "ngpb_lite" does not support periodic boundary '
                "conditions (pbc_dimensions = 2)." + hint
            )
        if self["nonit"] > 0:
            raise ValueError(
                'pb_solver "ngpb_lite" only solves the linearized '
                "Poisson-Boltzmann equation (nonit must be 0)." + hint
            )

    @property
    def use_adaptive_focusing(self):
        return (
            self.adaptive_focusing
            and self.pb_solver == "delphi4py"
            and self.pbc_dim == 0
            and self.bndcon == 3
            and not self.truncated_grid
        )

    def redefineScale(self, box):
        scaleP = (self["gsize"] - 1) / box[0]
        scaleM = int(4 / scaleP + 0.5) * scaleP

        self["scaleP"] = scaleP
        self["scaleM"] = scaleM


class MCConfig(ParametersDict):
    """Monte Carlo configuration parameters"""

    convergence_targets = {
        "disabled": None,
        "conservative": 0.003,
        "balanced": 0.004,
        "fast": 0.005,
    }

    def __init__(self):
        super().__init__()

        self.name = "Monte Carlo"
        self.not_to_print = ["input_type", "input_special_conditions"]
        self.pHmin = 0
        self.pHmax = 14
        self.pHstep = 0.25
        self.seed = 1234567
        self.couple_min = 2.0
        self.mcsteps = 200000
        self.mc_convergence = "balanced"
        self.eqsteps = 1000

        self.pH_values = []

        self.input_special_conditions = {
            "pHstep": ">0",
            "mcsteps": ">0",
            "mc_convergence": tuple(self.convergence_targets),
            "eqsteps": ">0",
        }
        self.input_type = {
            "pHmin": float,
            "pHmax": float,
            "pHstep": float,
            "seed": int,
            "couple_min": float,
            "mcsteps": int,
            "mc_convergence": str,
            "eqsteps": int,
        }

    def check_conditions(self, param_name, param_value):
        if param_name == "mc_convergence":
            value = str(param_value).strip().lower()
            for mode, target in self.convergence_targets.items():
                if target is not None and value == str(target):
                    return mode
            param_value = value
        value = super().check_conditions(param_name, param_value)
        if param_name == "couple_min" and value < 0:
            raise ValueError("couple_min cannot be negative")
        if (
            param_name in ("seed", "mcsteps", "eqsteps")
            and not -(2**31) <= value < 2**31
        ):
            raise ValueError(f"{param_name} must fit a signed 32-bit integer")
        return value

    @property
    def mc_target(self):
        return self.convergence_targets[self.mc_convergence]

    def set_pH_values(self, parameters):
        pH = str(parameters.get("pH", f"{self.pHmin},{self.pHmax}")).strip()

        pH_error_info = (
            "pH can be a single value or a range. "
            "As default pH is set to [0, 14]\n"
            "API Example: pH = 7 or pH = 5,8\n"
            'CLI Example: "pH": 7 or "pH": "5,18"'
        )

        pH_parts = pH.split(",")
        if len(pH_parts) == 1:
            pH_parts = re.split(r"(?<=[\d.])\s*-\s*", pH, maxsplit=1)
        if len(pH_parts) == 2:
            self.pHmin = self.check_param_type("pHmin", pH_parts[0], float)
            self.pHmax = self.check_param_type("pHmax", pH_parts[1], float)

            diff = self.pHmax - self.pHmin
            if diff < 0:
                raise ValueError(
                    'Input parameter "pH" is not correctly defined.\n '
                    "{0}".format(pH_error_info)
                )
            # Cover the upper bound without adding a spurious step for decimal grids.
            start = Decimal(str(self.pHmin))
            step = Decimal(str(self.pHstep))
            intervals = ceil((Decimal(str(self.pHmax)) - start) / step)
            if intervals >= 1_000_000:
                raise ValueError("pH range and pHstep exceed one million grid points")
            self.pH_values = [float(start + i * step) for i in range(intervals + 1)]
            if not isfinite(self.pH_values[-1]):
                raise ValueError("pH grid must contain finite values")
            self.pHmax = self.pH_values[-1]
        elif len(pH_parts) == 1:
            pH = self.check_param_type("pH", pH, float)
            self.pH_values = [pH]
            self.pHmin = pH
            self.pHmax = pH
        else:
            raise ValueError(
                'Input parameter "pH" is not correctly defined.\n '
                "{0}".format(pH_error_info)
            )


class ParallelConfig:
    mc_diagnostics: dict[float, dict]

    def __init__(self):
        self.interactions_look = None
        self.all_sites = None

        self.npossible_states = None
        self.possible_states_g = None
        self.possible_states_occ = None
        self.interactions = None
