"""Force-field nomenclature data. See tables/NOTICE for provenance."""

from pypka.constants import PROTEIN_RESIDUES

FAMILIES = {"G54A7": "GROMOS", "CHARMM36m": "CHARMM", "AMBER14SB": "AMBER"}
DISULFIDE_ATOMS = {
    "GROMOS": {"N", "CA", "CB", "SG", "C", "O", "H"},
    "CHARMM": {"N", "CA", "CB", "SG", "C", "O", "HN", "HA", "HB1", "HB2"},
    "AMBER": {"N", "CA", "CB", "SG", "C", "O", "H", "HA", "HB1", "HB2"},
}
CTR_NAMES = {"GROMOS": ("O", "HO"), "CHARMM": ("OT", "HT"), "AMBER": ("OC", "HC")}
_HISTIDINES = {"CHARMM": ("HSD", "HSE", "HSP"), "AMBER": ("HID", "HIE", "HIP")}
_SOLVER_HIS = {"CHARMM": "HSP", "AMBER": "HI2"}
TERMINAL_ATOMS = {"O1", "O2", "OT1", "OT2", "OXT", "H1", "H2", "H3", "HN1", "HN2"}
_METHYLENES = {"HA3", "HB3", "HG3", "HD3", "HE3", "HG13"}

main_chains = {
    "AMBER": {"main": ("N", "H", "HA", "CA", "C", "O"), "NTR": (), "CTR": ()},
    "GROMOS": {"main": ("N", "H", "CA", "C", "O"), "NTR": (), "CTR": ("N", "H", "CA")},
    "CHARMM": {
        "main": ("N", "HN", "HA", "CA", "C", "O"),
        "NTR": ("C", "O"),
        "CTR": ("N", "HN", "HA", "CA"),
    },
}

gromos2amber = {
    "ASP": {
        0: {"HD11": "HD2", "OD1": "OD2", "OD2": "OD1"},
        1: {"HD21": "HD2"},
        2: {"HD12": "HD2", "OD1": "OD2", "OD2": "OD1"},
        3: {"HD22": "HD2"},
    },
    "CYS": {0: {"HG1": "HG"}, 1: {"HG2": "HG"}, 2: {"HG3": "HG"}},
    "GLU": {
        0: {"HE11": "HE2", "OE1": "OE2", "OE2": "OE1"},
        1: {"HE21": "HE2"},
        2: {"HE12": "HE2", "OE1": "OE2", "OE2": "OE1"},
        3: {"HE22": "HE2"},
    },
    "HIS": {},
    "TYR": {0: {"HH1": "HH"}, 1: {"HH2": "HH"}},
    "LYS": {0: {"HZ3": "HZ1"}, 1: {"HZ3": "HZ2"}},
    "SER": {0: {"HG1": "HG"}, 1: {"HG2": "HG"}, 2: {"HG3": "HG"}},
    "THR": {0: {"HG1": "HG1"}, 1: {"HG2": "HG1"}, 2: {"HG3": "HG1"}},
    "NTR": {0: {"H3": "H1"}, 1: {"H3": "H2"}},
    "CTR": {
        0: {"HO11": "HO", "O1": "O", "O2": "OXT", "C": "C"},
        1: {"HO21": "HO", "O2": "O", "O1": "OXT", "C": "C"},
        2: {"HO12": "HO", "O1": "O", "O2": "OXT", "C": "C"},
        3: {"HO22": "HO", "O2": "O", "O1": "OXT", "C": "C"},
        4: {"O1": "O", "O2": "OXT", "C": "C"},
    },
}

gromos2charmm = {
    "ASP": {
        0: {"HD11": "HD2", "OD1": "OD2", "OD2": "OD1"},
        1: {"HD21": "HD2"},
        2: {"HD12": "HD2", "OD1": "OD2", "OD2": "OD1"},
        3: {"HD22": "HD2"},
    },
    "CYS": {0: {"HG1": "HG1"}, 1: {"HG2": "HG1"}, 2: {"HG3": "HG1"}},
    "GLU": {
        0: {"HE11": "HE2", "OE1": "OE2", "OE2": "OE1"},
        1: {"HE21": "HE2"},
        2: {"HE12": "HE2", "OE1": "OE2", "OE2": "OE1"},
        3: {"HE22": "HE2"},
    },
    "HIS": {},
    "TYR": {0: {"HH1": "HH"}, 1: {"HH2": "HH"}},
    "LYS": {0: {"HZ3": "HZ1"}, 1: {"HZ3": "HZ2"}},
    "SER": {0: {"HG1": "HG1"}, 1: {"HG2": "HG1"}, 2: {"HG3": "HG1"}},
    "THR": {0: {"HG1": "HG1"}, 1: {"HG2": "HG1"}, 2: {"HG3": "HG1"}},
    "NTR": {0: {"H3": "H1"}, 1: {"H3": "H2"}},
    "CTR": {
        0: {"HO11": "HO", "O1": "O", "O2": "OXT", "C": "C"},
        1: {"HO21": "HO", "O2": "O", "O1": "OXT", "C": "C"},
        2: {"HO12": "HO", "O1": "O", "O2": "OXT", "C": "C"},
        3: {"HO22": "HO", "O2": "O", "O1": "OXT", "C": "C"},
        4: {"O1": "O", "O2": "OXT", "C": "C"},
    },
}

AMBER_Hs = {
    "NTR": ["H1", "H2", "H3"],
    "CTR": ["HO"],
    "ASP": ["HD2"],
    "CYS": ["HG"],
    "GLH": ["HE2"],
    "HIP": ["HD1", "HE2"],
    "HID": ["HD1"],
    "HIE": ["HE2"],
    "LYS": ["HZ1", "HZ2", "HZ3"],
    "LYN": ["HZ2", "HZ3"],
    "SER": ["HG"],
    "THR": ["HG1"],
    "TYR": ["HH"],
}

CHARMM_Hs = {
    "NTR": ["H1", "H2", "H3"],
    "CTR": ["HO"],
    "ASP": ["HD2"],
    "CYS": ["HG1"],
    "GLU": ["HE2"],
    "HSP": ["HD1", "HE2"],
    "HSD": ["HD1"],
    "HSE": ["HE2"],
    "LYS": ["HZ1", "HZ2", "HZ3"],
    "LSN": ["HZ1", "HZ2"],
    "SER": ["HG1"],
    "THR": ["HG1"],
    "TYR": ["HH"],
}

AMBER_mainchain_Hs = ["H", "HA"]

CHARMM_mainchain_Hs = ["HN", "HA"]

AMBER_protomers = {
    "ASP": {
        "ASH": {
            0: ("HD21", "HD12", "HD22"),
            1: ("HD11", "HD12", "HD22"),
            2: ("HD11", "HD21", "HD22"),
            3: ("HD11", "HD21", "HD21"),
        },
        "ASP": {4: ("HD11", "HD12", "HD21", "HD22")},
    },
    "CYS": {
        "CYS": {0: ("HG2", "HG3"), 1: ("HG1", "HG3"), 2: ("HG1", "HG2")},
        "CYM": {3: ("HG1", "HG2", "HG3")},
    },
    "GLU": {
        "GLH": {
            0: ("HE21", "HE12", "HE22"),
            1: ("HE11", "HE12", "HE22"),
            2: ("HE11", "HE21", "HE22"),
            3: ("HE11", "HE12", "HE21"),
        },
        "GLU": {4: ("HE11", "HE12", "HE21", "HE22")},
    },
    "HIS": {"HID": {0: ["HE2"]}, "HIE": {1: ["HD1"]}, "HIP": {2: ""}},
    "TYR": {"TYR": {0: ["HH2"], 1: ["HH1"]}, "TYM": {2: ("HH1", "HH2")}},
    "LYS": {"LYN": {0: ["HZ1"], 1: ["HZ2"], 2: ["HZ3"]}, "LYS": {3: ""}},
    "SER": {
        "SER": {0: ("HG2", "HG3"), 1: ("HG1", "HG3"), 2: ("HG1", "HG2")},
        "SEM": {3: ("HG1", "HG2", "HG3")},
    },
    "THR": {
        "THR": {0: ("HG2", "HG3"), 1: ("HG1", "HG3"), 2: ("HG1", "HG2")},
        "THM": {3: ("HG1", "HG2", "HG3")},
    },
    "NTR": {"NTR": {0: ["H1"], 1: ["H2"], 2: ["H3"]}, "NTN": {3: ""}},
    "CTR": {
        "CTH": {
            0: ("HO21", "HO12", "HO22"),
            1: ("HO11", "HO12", "HO22"),
            2: ("HO11", "HO21", "HO22"),
            3: ("HO11", "HO12", "HO21"),
        },
        "CTR": {4: ("HO11", "HO12", "HO21", "HO22")},
    },
}

CHARMM_protomers = {
    "ASP": {
        "ASPP": {
            0: ("HD21", "HD12", "HD22"),
            1: ("HD11", "HD12", "HD22"),
            2: ("HD11", "HD21", "HD22"),
            3: ("HD11", "HD21", "HD21"),
        },
        "ASP": {4: ("HD11", "HD12", "HD21", "HD22")},
    },
    "CYS": {
        "CYS": {0: ("HG2", "HG3"), 1: ("HG1", "HG3"), 2: ("HG1", "HG2")},
        "CYSM": {3: ("HG1", "HG2", "HG3")},
    },
    "GLU": {
        "GLUP": {
            0: ("HE21", "HE12", "HE22"),
            1: ("HE11", "HE12", "HE22"),
            2: ("HE11", "HE21", "HE22"),
            3: ("HE11", "HE12", "HE21"),
        },
        "GLU": {4: ("HE11", "HE12", "HE21", "HE22")},
    },
    "HIS": {"HSD": {0: ["HE2"]}, "HSE": {1: ["HD1"]}, "HSP": {2: ""}},
    "TYR": {"TYRP": {0: ["HH2"], 1: ["HH1"]}, "TYR": {2: ("HH1", "HH2")}},
    "LYS": {"LSN": {0: ["HZ1"], 1: ["HZ2"], 2: ["HZ3"]}, "LYS": {3: ""}},
    "SER": {
        "SER": {0: ("HG2", "HG3"), 1: ("HG1", "HG3"), 2: ("HG1", "HG2")},
        "SERN": {3: ("HG1", "HG2", "HG3")},
    },
    "THR": {
        "THRP": {0: ("HG2", "HG3"), 1: ("HG1", "HG3"), 2: ("HG1", "HG2")},
        "THR": {3: ("HG1", "HG2", "HG3")},
    },
    "NTR": {"NTR": {0: ["H1"], 1: ["H2"], 2: ["H3"]}, "NTRN": {3: ""}},
    "CTR": {
        "CTRH": {
            0: ("HO21", "HO12", "HO22"),
            1: ("HO11", "HO12", "HO22"),
            2: ("HO11", "HO21", "HO22"),
            3: ("HO11", "HO12", "HO21"),
        },
        "CTR": {4: ("HO11", "HO12", "HO21", "HO22")},
    },
}

GROMOS_protomers = {
    "ASP": {
        "AS0": {0: ()},
        "AS1": {1: ()},
        "AS2": {2: ()},
        "AS3": {3: ()},
        "AS4": {4: ()},
    },
    "CYS": {"CY0": {0: ()}, "CY1": {1: ()}, "CY2": {2: ()}, "CY3": {3: ()}},
    "GLU": {
        "GL0": {0: ()},
        "GL1": {1: ()},
        "GL2": {2: ()},
        "GL3": {3: ()},
        "GL4": {4: ()},
    },
    "HIS": {"HI0": {0: ()}, "HI1": {1: ()}, "HI2": {2: ()}},
    "TYR": {"TY0": {0: ()}, "TY1": {1: ()}, "TY2": {2: ()}},
    "LYS": {"LY0": {0: ()}, "LY1": {1: ()}, "LY2": {2: ()}, "LY3": {3: ()}},
    "SER": {"SE0": {0: ()}, "SE1": {1: ()}, "SE2": {2: ()}, "SE3": {3: ()}},
    "THR": {"TH0": {0: ()}, "TH1": {1: ()}, "TH2": {2: ()}, "TH3": {3: ()}},
    "NTR": {"NT0": {0: ()}, "NT1": {1: ()}, "NT2": {2: ()}, "NT3": {3: ()}},
    "CTR": {
        "CT0": {0: ()},
        "CT1": {1: ()},
        "CT2": {2: ()},
        "CT3": {3: ()},
        "CT4": {4: ()},
    },
}

RENAME_ATOMS = {
    "CTR": {},
    "NTR": {"H": "H1"},
    "ILE": {"CD1": "CD"},
    "CYS": {"HG": "HG1"},
    "SER": {"HG": "HG1"},
    "TYR": {"HH": "HH1"},
}

RESIDUE_REFSTATE = {
    "HSD": "HIS",
    "HSE": "HIS",
    "HSP": "HIS",
    "ARGN": "ARG",
    "ASPH": "ASP",
    "CYS1": "CYS",
    "CYS2": "CYS",
    "CYSH": "CYS",
    "GLUH": "GLU",
    "HISD": "HIS",
    "HISE": "HIS",
    "HISH": "HIS",
    "HISA": "HIS",
    "HISB": "HIS",
    "HISP": "HIS",
    "LYSH": "LYS",
    "LYSN": "LYS",
    "ISU": "CYS",
}

_CHARMM_NAMES = {
    alias: name for name, aliases in CHARMM_protomers.items() for alias in aliases
}
OUTPUT_STATES = {
    "amber": (AMBER_protomers, gromos2amber),
    "charmm": (CHARMM_protomers, gromos2charmm),
    "gromos_cph": (GROMOS_protomers, {}),
}
OUTPUT_HYDROGENS = {
    "charmm": (CHARMM_Hs, CHARMM_mainchain_Hs),
    "amber": (AMBER_Hs, AMBER_mainchain_Hs),
    "gromos_cph": (AMBER_Hs, AMBER_mainchain_Hs),
}


def input_residue(name, family, *, automatic=False):
    if automatic:
        return _CHARMM_NAMES.get(name, name) if family == "CHARMM" else name
    return "HIS" if name in _HISTIDINES.get(family, ()) else name


def preparation_residue(name, family):
    aliases = _HISTIDINES.get(family)
    return aliases[-1] if aliases and name in aliases else name


def solver_residue(name, family, fixed):
    if name == "HIS" and not fixed:
        return _SOLVER_HIS.get(family, name)
    return name


def amber_name(atom, atoms):
    """Match the GROMACS AMBER topology used by the charge database."""
    if "HD13" in atoms and "CD2" not in atoms and atom.startswith(("CD1", "HD1")):
        return atom.replace("D1", "D", 1)
    first = atom[:-1] + "1"
    if atom in _METHYLENES and first not in atoms:
        return first
    return atom


def prepared_atom(atom, residue, terminal, family):
    if terminal == "CTR" and atom in ("O", "OXT"):
        atom = CTR_NAMES[family][0] + ("1" if atom == "O" else "2")
    elif terminal:
        atom = RENAME_ATOMS[terminal].get(atom, atom)
    elif atom in TERMINAL_ATOMS and residue in PROTEIN_RESIDUES:
        amide = "HN" if family == "CHARMM" else "H"
        atom = {"O1": "O", "OT1": "O", "H1": amide}.get(atom)
    return atom


def site_atom(atom, residue, site):
    atom = RENAME_ATOMS.get(site, {}).get(atom, atom)
    if residue == "CYS" and atom in ("1CB", "1SG"):
        return atom[1:]
    return atom
