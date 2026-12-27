"""Legacy conversion tables. New preparation code uses clean.forcefield."""

from copy import deepcopy

from pypka.clean import forcefield as ff

gromos2amber = deepcopy(ff.gromos2amber)
gromos2charmm = deepcopy(ff.gromos2charmm)
ffconversions = {"GROMOS": {"AMBER": gromos2amber, "CHARMM": gromos2charmm}}
AMBER_Hs = deepcopy(ff.AMBER_Hs)
CHARMM_Hs = deepcopy(ff.CHARMM_Hs)
AMBER_mainchain_Hs = ff.AMBER_mainchain_Hs.copy()
CHARMM_mainchain_Hs = ff.CHARMM_mainchain_Hs.copy()
mainchain_Hs: dict[str, dict[int, tuple]] = {}
AMBER_protomers = deepcopy(ff.AMBER_protomers)
GROMOS_protomers = deepcopy(ff.GROMOS_protomers)
CHARMM_protomers = deepcopy(ff.CHARMM_protomers)
# Historical names and removal lists differ from the active output scheme.
CHARMM_protomers["CYS"] = {
    "CYSN": {0: ("HG2", "HG3"), 1: ("HG1", "HG3"), 2: ("HG1", "HG2")},
    "CYS": {3: ("HG1", "HG2", "HG3")},
}
CHARMM_protomers["HIS"] = {"HSD": {0: ["HE2"]}, "HSE": {1: ["HD1"]}, "HIP": {2: ""}}
main_chains = {name: ff.main_chains[name].copy() for name in ("GROMOS", "CHARMM")}
