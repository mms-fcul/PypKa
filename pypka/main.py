import logging
import os
from contextlib import contextmanager, nullcontext
from copy import deepcopy
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory, mkdtemp
from threading import Lock
from pypka.clean.formats import gro2pdb, get_chains_from_file
from pypka.clean.sites import identify_tit_sites

from pypka.clean.checksites import (
    check_sites_integrity,
    make_delphi_inputfile,
    fix_fixed_sites,
)
from pypka.clean.cleaning import cleanPDB, inputPDBCheck
from pypka.clean.pdb_out import write_output_structure
from pypka.clean.prepare import normalize_structure
from pypka.concurrency import create_solver, run_pb, run_interactions
from pypka.config import Config, validate_fixed_sites
from pypka.constants import (
    KBOLTZ,
    TITRABLETAUTOMERS,
    TERMINAL_OFFSET,
)
from pypka.molecule import Molecule
from pypka.manifest import snapshot_inputs
from pypka.pb_backends import get_backend
from pypka.site_id import SiteID
from pypka.mc.energies import load_energies
from pypka.mc.run_mc import MonteCarlo

# The calculation workspace changes the process-wide working directory.
_calculation_lock = Lock()
logger = logging.getLogger(__name__)


@contextmanager
def _workspace(params, debug):
    # DelPhi creates files relative to the process directory.
    inputs = ("f_in", "f_crg", "f_siz", "load_mc_energies")
    outputs = (
        "f_out",
        "f_prot_out",
        "f_all_prot_out",
        "f_structure_out",
        "coupled_sites_output",
        "save_pdb",
        "save_mc_energies",
    )
    for key in inputs + outputs:
        if params[key]:
            params[key] = os.path.abspath(params[key])
    sources = [params[k] for k in inputs if params[k] and os.path.exists(params[k])]
    for key in outputs:
        path = params[key]
        if not path or not os.path.exists(path):
            continue
        if any(os.path.samefile(path, source) for source in sources):
            raise ValueError(f"{key} would overwrite input {path}")

    original = os.getcwd()
    if debug:
        directory = nullcontext(mkdtemp(prefix="pypka-", dir=original))
    else:
        directory = TemporaryDirectory(prefix="pypka-")
    with directory as workspace:
        if debug:
            print(f"Keeping debug files in {workspace}")
        os.chdir(workspace)
        try:
            yield
        finally:
            os.chdir(original)


class Titration:
    """
    Main PypKa class

    Attributes:
        config (Config): parameters and state owned by this calculation
        mc_steps_by_ph (dict): sampling steps per pH, excluding equilibration
        molecules (dict): titrating molecules ordered by chain
    """

    def __init__(
        self,
        parameters,
        sites="all",
        fixed_sites=None,
        debug=False,
        run="all",
        *,
        mp_context=None,
    ):
        """
        Runs the pKa prediction

        Args:
            parameters (dict): input parameters to overwrite the default configuration.
            sites (dict, optional): tuple titrable residue numbers indexed by chain.
                                    Defaults to 'all' which will titrate all titrable residues.
            debug (boolean, optional): debug mode switch. Defaults to False.
            mp_context: multiprocessing context for DelPhi (default: forkserver, or spawn
                        where it is not available).
        """
        self.molecules = {}
        self.pKas = {}
        self.mc_steps_by_ph = {}
        self.mc_diagnostics = {}
        self.preprocessing_report = None
        self.isoelectric_point = None
        self.isoelectric_point_limit = None

        with _calculation_lock:
            sites = deepcopy(sites)
            self.config = Config(parameters, sites, debug, mp_context)
            fixed_sites = validate_fixed_sites(fixed_sites, sites)
            if fixed_sites:
                sites = {chain: list(values) for chain, values in sites.items()}
            with _workspace(self.config.pypka_params, self.config.debug):
                if (
                    self.config.pypka_params["load_mc_energies"]
                    or self.config.pypka_params["load_mc_energies_dict"]
                ):
                    self.mc_only_run()
                else:
                    self.normal_run(sites, fixed_sites, run)

            if self.config.pypka_params.progress:
                print("Results")
                print(self)

    def _progress(self, message, end="\n"):
        if self.config.pypka_params.progress:
            print(message, end=end)

    def normal_run(self, sites, fixed_sites, run):
        self._progress("Start Preprocessing")
        self.preprocessing(sites, fixed_sites)
        self.processDelPhiParams()

        if run == "preprocess":
            return

        self._progress("Start PB Calculations")
        self._launch_pb()

        if run == "PB":
            return

        self._progress("Calculating site-site interactions")
        self.calcSiteInteractionsParallel()

        self._progress("Start MC", end="\r")
        self.run_mc()

        if self.config.pypka_params["f_structure_out"]:
            sites = self.get_all_sites(get_list=True)
            write_output_structure(
                self.config, sites, self.molecules, self.delphi_input_content
            )

    def mc_only_run(self):
        self._manifest_inputs = snapshot_inputs(self.config)
        params = self.config.pypka_params
        self.molecules = load_energies(self.config)
        self.sequence = self.config.parallel_params.sequence
        self._missing_charge_metadata = self.sequence is None
        if self._missing_charge_metadata and (
            params.isoelectric_point or params.f_all_prot_out
        ):
            raise ValueError(
                "Saved energies lack sequence metadata required for charge and pI"
            )
        self.run_mc()

    def preprocessing(self, sites, fixed_sites):  # noqa: C901
        self._manifest_inputs = snapshot_inputs(self.config, fixed_sites)

        def create_tit_sites(fname, chains_res):
            for _, molecule in self.molecules.items():
                molecule.deleteAllSites()
            check_sites_integrity(self.config, fname, self.molecules, chains_res)

        requested = deepcopy(sites)
        if fixed_sites:
            for chain, fixed_sites_info in fixed_sites.items():
                if chain not in sites:
                    sites[chain] = []
                for sitenumb in fixed_sites_info.keys():
                    sites[chain].append(sitenumb)

        f_in = "input.pdb"
        if self.config.pypka_params.f_in_extension in ("cif", "mmcif"):
            from pypka.clean.mmcif import convert_mmcif

            convert_mmcif(self.config.pypka_params.f_in, "converted.pdb")
            self.config.pypka_params.redefine_f_in("converted.pdb")
        if self.config.pypka_params["f_in_extension"] == "gro":
            groname = self.config.pypka_params["f_in"]
            box = gro2pdb(groname, "converted.pdb")
            self.config.pypka_params.setBox(box)
            self.config.pypka_params.redefine_f_in("converted.pdb")

        self.preprocessing_report = {"requested": requested, "repaired_atoms": []}
        renumbered = normalize_structure(
            self.config.pypka_params.f_in, f_in, self.preprocessing_report
        )
        self.preprocessing_report["insertions"] = renumbered

        if self.config.pypka_params["f_in_extension"] != "pdb":
            f_format = self.config.pypka_params["f_in_extension"]
            raise Exception(
                "{0} file format is not currently supported".format(f_format)
            )
        automatic_sites = self.create_molecule(sites, renumbered)

        # f_in = self.config.pypka_params["f_in"]
        if not automatic_sites:
            # Reading .st files
            # If the titrable residues are defined
            clean_pdb = self.config.pypka_params["clean_pdb"]
            _, chains_res = inputPDBCheck(self.config, f_in, sites, clean_pdb)
            for chain, molecule in self.molecules.items():
                molecule.loadSites(chains_res[chain])

        else:
            # If the titrable residues are not defined
            chains_res = identify_tit_sites(
                f_in,
                self.molecules.keys(),
                nomenclature=self.config.pypka_params["ffinput"],
                add_ser_thr=self.config.pypka_params["ser_thr_titration"],
            )
            self.assign_residues_to_molecule(chains_res)

        candidates = {SiteID.from_site(site) for site in self}
        if self.config.pypka_params["clean_pdb"]:
            # Creates a .pdb input for DelPhi
            # where residues are in their standard state
            f_out = "TMP.pdb"
            chains_res = cleanPDB(
                self.config,
                f_in,
                f_out,
                self.molecules,
                chains_res,
                automatic_sites,
                report=self.preprocessing_report,
            )
            if not self.config.debug and os.path.isfile(f_in):
                os.remove(f_in)
            f_in = f_out

        create_tit_sites(f_in, chains_res)

        f_out = "delphi_in_stmod.pdb"
        self.sequence = make_delphi_inputfile(
            self.config, f_in, f_out, self.molecules, fixed_sites
        )

        if fixed_sites:
            fix_fixed_sites(self.molecules, fixed_sites, f_out)

        accepted = [SiteID.from_site(site) for site in self]
        bridges = {
            SiteID(m.chain, *m.icodes.get(number, (number, "")))
            for m in self.molecules.values()
            for number in m.getCYS_bridges()
        }
        excluded = []
        for site in sorted(candidates.difference(accepted), key=str):
            if site in bridges:
                reason = "disulfide"
            elif site.to_internal(renumbered.get(site.chain)) in fixed_sites.get(
                site.chain, {}
            ):
                reason = "fixed"
            else:
                reason = "failed integrity check"
            excluded.append((site, reason))
        if not automatic_sites:
            for chain, selectors in requested.items():
                for selector in selectors:
                    site = SiteID.from_legacy(chain, selector)
                    if site not in candidates and site not in accepted:
                        excluded.append((site, "not found"))
        self.preprocessing_report.update(
            accepted=accepted,
            disulfides=sorted(bridges, key=str),
            excluded=excluded,
        )

        if not self.config.debug and os.path.isfile(f_in):
            os.remove(f_in)

    def create_molecule(self, sites, renumbered):
        # Creating instance of TitratingMolecule
        automatic_sites = False
        if sites == "all":
            f_in = self.config.pypka_params["f_in"]
            chains = get_chains_from_file(f_in)
            sites = {chain: ["all"] for chain in chains}

        for chain, site_list in sites.items():
            if list(site_list) == ["all"]:
                site_list = "all"
            else:
                selectors = [SiteID.from_legacy(chain, site) for site in site_list]
                keys = [site.to_internal(renumbered.get(chain)) for site in selectors]
                if len(set(keys)) != len(keys):
                    raise ValueError(f"Colliding site numbers in chain {chain!r}")
                site_list = [
                    (
                        str(key - TERMINAL_OFFSET) + site.terminal[0]
                        if site.terminal
                        else str(key)
                    )
                    for site, key in zip(selectors, keys)
                ]
                sites[chain] = site_list
            renumbered_chain = renumbered[chain] if chain in renumbered.keys() else {}
            self.molecules[chain] = Molecule(
                chain, site_list, renumbered_chain, self.config
            )
            if site_list == "all":
                automatic_sites = True
        return automatic_sites

    def assign_residues_to_molecule(self, chains_res):
        if not chains_res:
            f_in = self.config.pypka_params["f_in"]
            raise Exception("Not one titrable residue was found in {}".format(f_in))

        for chain, residues in chains_res.items():
            molecule = self.molecules[chain]
            for resnumb, resname in residues.items():
                if resname in ("NTR", "CTR"):
                    resnumb = int(resnumb)
                    if resname == "NTR":
                        molecule.NTR += [resnumb]
                    elif resname == "CTR":
                        molecule.CTR += [resnumb]
                    resnumb += TERMINAL_OFFSET

                sID = molecule.addSite(resnumb)
                ntautomers = TITRABLETAUTOMERS[resname]
                molecule.addTautomers(sID, ntautomers, resname)

        for molecule in self.molecules.values():
            # Adding the reference tautomer to each site
            molecule.addReferenceTautomers()
            # Assigning a charge set to each tautomer
            molecule.addTautomersChargeSets()

    def get_total_atoms(self):
        return sum(molecule.getNAtoms() for molecule in self.molecules.values())

    def get_all_sites(self, get_list=False):
        sites = [] if get_list else {}
        for chain, molecule in self.molecules.items():
            chain_sites = molecule.getSitesOrdered()
            if get_list:
                # if isinstance(chain_sites, dict):
                #    chain_sites = chain_sites.values()
                sites += chain_sites
            else:
                sites[chain] = chain_sites
        return sites

    def get_molecule_sites(self):
        sites = {}
        for chain, molecule in self.molecules.items():
            chain_sites = molecule.getSites()
            sites[chain] = chain_sites
        return sites

    def get_total_sites(self):
        return sum(len(sites) for sites in self.get_all_sites().values())

    def processDelPhiParams(self):
        pdb_file = "delphi_in_stmod.pdb"
        self._solver = create_solver(self.config, pdb_file)
        self._solver_input = Path(pdb_file).read_bytes()
        site_centers = [site.getCenter() for site in self.get_all_sites(get_list=True)]
        get_backend(self.config).adapt_grid(self._solver, site_centers)

        if self.config.pypka_params["f_structure_out"]:
            self.delphi_input_content = self._solver_input.decode().splitlines(True)
        if self.config.pypka_params["save_pdb"]:
            Path(self.config.pypka_params.save_pdb).write_bytes(self._solver_input)

        if not self.config.debug:
            os.remove("delphi_in_stmod.pdb")

        lookup_atoms = {}
        for molecule in self.molecules.values():
            for atom_name, atom_id, atom_position in molecule.iterAtoms():
                lookup_atoms[atom_position] = (atom_id, atom_name)

        self.config.delphi_params.reference_charges = list(self._solver.p_chrgv4)
        self.config.delphi_params.lookup_atoms = lookup_atoms

        if self.config.debug:
            for chain, molecule in self.molecules.items():
                print("### CHAIN {chain} ###".format(chain=chain))
                molecule.printAllSites()
                molecule.printAllTautomers()
            print(self._solver)

    def iterAllSitesTautomers(self):
        """
        Generator that iterates through all Tautomer instances.

        The iteration is sorted by site and within each site the first
        to be yielded is the reference tautomer and then the rest of
        the tautomers by order
        """
        for molecule in self.molecules.values():
            for site in molecule.sites_order:
                yield site.ref_tautomer
                for tautomer in sorted(site.tautomers.values()):
                    yield tautomer

    def calcpKint(self, results):
        """Calculation the pKint of all tautomers."""
        if self.config.debug:
            print("############ results ############")
        pkints = ""
        contributions = ""
        for index, tautomer in enumerate(self.iterAllSitesTautomers()):
            tautomer.saveDelPhiResults(*results[index])
            if self.config.debug:
                print("### new tautomer ###")
                print(
                    (
                        tautomer.name,
                        tautomer.esolvationS,
                        len(tautomer.sitpotS),
                        tautomer.esolvationM,
                        len(tautomer.sitpotM),
                    )
                )

            tautomer.calcBackEnergy(self._solver)
            if not tautomer.isRefTautomer():
                tautomer.calcpKint()
                if self.config.debug:
                    print(("pkint", tautomer.name, tautomer.dg, id(tautomer)))
                    pkints += "{} {} {} {} {}\n".format(
                        tautomer.site.molecule.chain,
                        tautomer.name,
                        tautomer.site.res_number,
                        tautomer.dg,
                        tautomer.pKint,
                    )
                    contributions += "{}{} {} {} {} {}\n".format(
                        tautomer.site.res_number,
                        tautomer.name,
                        tautomer.dG_solvationM,
                        tautomer.dG_solvationS,
                        tautomer.dG_solvationM - tautomer.dG_solvationS,
                        tautomer.dG_back,
                    )
        if self.config.debug:
            with open("pkint", "w") as f_new1, open("contributions", "w") as f_new2:
                f_new1.write(pkints)
                f_new2.write(contributions)

    def calcSiteInteractionsParallel(self):  # noqa: C901
        """Calculate both directions of each pair and average the energies."""

        def writeDatHeader(sites):
            """Writes pKint energies in .dat file header."""
            to_write = "{0}\n".format(len(sites))
            for site in sites:
                to_write += "{0:3s}-{1:<7}{2:>2}  P  *\n".format(
                    site.res_name, site.res_number, len(site.tautomers) + 1
                )
                if site.type == "c":
                    tau_prot_state = 0
                    ref_prot_state = 1
                elif site.type == "a":
                    tau_prot_state = 1
                    ref_prot_state = 0

                for tautomer in site.iterOrderedTautomersWithoutRef():
                    to_write += "{0:1d} {1:13.6e}\n".format(tau_prot_state, tautomer.dg)
                to_write += "{0:1d}  0.000000e+00\n".format(ref_prot_state)
            if self.config.debug:
                with open("interactions.dat", "w") as f_new:
                    f_new.write(to_write)

        sites = self.get_all_sites(get_list=True)
        if self.config.debug:
            writeDatHeader(sites)

        npossible_states = [len(site.tautomers) + 1 for site in sites]
        self.config.parallel_params.npossible_states = npossible_states

        interactions_look = []
        offset = 0
        for nstates in npossible_states:
            interactions_look.append(list(range(offset, offset + nstates)))
            offset += nstates

        self.config.parallel_params.interactions_look = interactions_look
        self.config.parallel_params.all_sites = sites
        interactions = [[-999999] * offset for _ in range(offset)]
        self.config.parallel_params.interactions = interactions
        if len(sites) < 2:
            return

        blocks = run_interactions(self.config, sites)
        to_write = []
        for i, j in combinations(range(len(sites)), 2):
            for b, col in enumerate(interactions_look[j]):
                for a, row in enumerate(interactions_look[i]):
                    value = (float(blocks[i][a, col]) + float(blocks[j][b, row])) / 2
                    interactions[row][col] = interactions[col][row] = value
                    if self.config.debug:
                        energy = value * (KBOLTZ * self.config.pypka_params.temp)
                        to_write.append(
                            f"   {i:3} {a:2}   {j:3} {b:2} {energy:13.6e}\n"
                        )
        if self.config.debug:
            with open("interactions.dat", "a") as f_new:
                f_new.writelines(to_write)

    def DelPhiLaunch(self):
        """Resume a preprocessed calculation in a fresh scratch directory."""
        with _calculation_lock, _workspace(self.config.pypka_params, self.config.debug):
            self._launch_pb()

    def _launch_pb(self):
        if self.get_total_sites() < 1:
            raise Exception("At least one site has to be correctly defined.")

        all_tautomers = list(self.iterAllSitesTautomers())

        results = run_pb(self.config, all_tautomers, self._solver_input, self._solver)

        self._progress("\rPB Runs Ended{:>80}".format(""))

        # Calculates the pKint of all tautomers
        self._progress("Calculating intrinsic pK values")
        self.calcpKint(results)

    def run_mc(self):

        sites = self.get_all_sites(get_list=True)
        self.isoelectric_point = None
        self.isoelectric_point_limit = None

        self.config.parallel_params.sequence = getattr(self, "sequence", None)
        mc = MonteCarlo(sites, self.config)
        self.mc_steps_by_ph = dict(zip(mc.pH_values, mc.steps))
        self.mc_diagnostics = self.config.parallel_params.mc_diagnostics
        text_pks, self.tit_curve = (mc.text_pks, mc.total_tit_curve)

        self._progress("\rMC Runs Ended{:>80}\n".format(""))

        if self.config.pypka_params["isoelectric_point"]:
            self.getIsoelectricPoint()
            if self.isoelectric_point is not None:
                text_pks += "\nPredicted Isoelectric Point: {0}\n".format(
                    self.isoelectric_point
                )
            elif self.isoelectric_point_limit:
                pH, limit, charge = self.isoelectric_point_limit
                text_pks += (
                    "\nPredicted Isoelectric Point: {0} Limit: {1} \n"
                    "Charge at pH {0}: {2}\n"
                ).format(pH, limit, charge)

        if self.config.pypka_params["f_out"]:
            with open(self.config.pypka_params["f_out"], "w") as f:
                f.write(text_pks)
        if self.config.pypka_params["f_prot_out"]:
            with open(self.config.pypka_params["f_prot_out"], "w") as f:
                f.write(mc.text_prots)
        if self.config.pypka_params["f_all_prot_out"]:
            titration_curve = self.getTitrationCurve()
            text_tit_curve = "\n".join(
                f"{pH}\t{value}" for pH, value in titration_curve.items()
            )
            with open(self.config.pypka_params["f_all_prot_out"], "w") as f:
                f.write(text_tit_curve)
        if self.config.pypka_params["coupled_sites_output"]:
            with open(self.config.pypka_params["coupled_sites_output"], "w") as f:
                f.write(mc.text_coupled_sites)

    def getTotalProtonationCurve(self):
        return self.tit_curve

    @property
    def results(self):
        """Return an independent snapshot of the completed titration."""
        from pypka.results import TitrationResults

        return TitrationResults.from_titration(self)

    def to_dict(self):
        return self.results.to_dict()

    def to_json(self, path=None):
        return self.results.to_json(path)

    def to_csv(self, path=None):
        return self.results.to_csv(path)

    def getTitrationCurve(self):
        if getattr(self, "_missing_charge_metadata", False):
            raise ValueError(
                "Saved energies lack sequence metadata required for charge and pI"
            )
        if self.config.pypka_params["sites"] != "all":
            raise ValueError(
                "The titration curve weighted by charges can only be calculated "
                "when titrating all sites."
            )

        sites = self.get_all_sites(get_list=True)
        nsites = len(sites)
        total_anionic_titres = sum(site.type == "a" for site in sites)
        total_arg_charge = 0
        for _, aas in self.sequence.items():
            for _, resname in aas.items():
                if resname == "ARG":
                    total_arg_charge += 1

        titration_curve = {}
        for pH, prot in self.tit_curve.items():
            prot = prot * nsites
            charge = prot - total_anionic_titres + total_arg_charge
            titration_curve[pH] = charge
        return titration_curve

    def getIsoelectricPoint(self):
        if self.isoelectric_point is not None:
            return self.isoelectric_point

        curve = sorted(self.getTitrationCurve().items())
        if not curve:
            raise ValueError("Cannot determine pI without charge samples")
        for i, (pH, charge) in enumerate(curve):
            if charge == 0:
                self.isoelectric_point = float(pH)
                return self.isoelectric_point
            if charge < 0:
                if i == 0:
                    break
                previous_pH, previous_charge = curve[i - 1]
                self.isoelectric_point = pH - charge * (previous_pH - pH) / (
                    previous_charge - charge
                )
                return self.isoelectric_point

        limit = "-" if charge < 0 else "+"
        self.isoelectric_point_limit = (pH, limit, round(charge, 2))
        logger.warning(
            "Not enough points to interpolate the Isoelectric Point\n"
            f"Boundary pH value: {pH}\tCharge: {round(charge, 2)}"
        )
        return self.isoelectric_point_limit

    def __iter__(self):
        return iter(self.get_all_sites(get_list=True))

    def __next__(self):
        if not hasattr(self, "_site_iterator"):
            self._site_iterator = iter(self)
        return next(self._site_iterator)

    def getParameters(self):
        """Get the parameters used in the calculations."""
        return "{}\n{}\n{}".format(
            self.config.pypka_params.__str__(),
            self.config.delphi_params.__str__(),
            self.config.mc_params.__str__(),
        )

    def getParametersDict(self):
        return (
            self.config.pypka_params.get_clean_params(),
            self.config.delphi_params.get_clean_params(),
            self.config.mc_params.get_clean_params(),
        )

    def getSiteInteractions(self):

        return (
            self.config.parallel_params.all_sites,
            self.config.parallel_params.npossible_states,
            self.config.parallel_params.interactions_look,
            self.config.parallel_params.interactions,
        )

    def __getitem__(self, chain):
        return self.molecules[chain]

    def __str__(self, str_format="print"):
        if str_format == "print":
            output = "Chain  Site   Name      pK"
        elif str_format == "file":
            output = ""
        sites = self.get_all_sites()

        for chain in sites.keys():
            for site in sites[chain]:
                pk = site.pK
                if pk is not None and str_format == "print":
                    pk = "{:.2f}".format(round(pk, 2))
                elif pk is None:
                    pk = "Not In Range"
                output += "\n{0:>4} {1:>6}    {2:3}    {3:>5}".format(
                    chain, site.getResNumber(correct_icode=True), site.res_name, pk
                )

        if self.isoelectric_point is not None:
            output += "\n\nPredicted Isoelectric Point: {0}\n".format(
                self.isoelectric_point
            )

        return output


def getTitrableSites(pdb, ser_thr_titration=True, debug=False):
    """
    Gets the all titrable sites from the pdb

    Returns an input structure to the Titration class containing all
    titrable sites found in the pdb file.

    Args:
        pdb (str): The filename a PDB file

    Returns:
        A dict mapping all titrable sites found in the pdb file
    """
    if Path(pdb).suffix.lower() in (".cif", ".mmcif"):
        from pypka.clean.mmcif import convert_mmcif

        with TemporaryDirectory() as directory:
            converted = Path(directory) / "converted.pdb"
            convert_mmcif(pdb, converted)
            return getTitrableSites(str(converted), ser_thr_titration, debug)

    with TemporaryDirectory() as directory:
        normalized = str(Path(directory) / "sites.pdb")
        insertions = normalize_structure(pdb, normalized, {})
        chains = get_chains_from_file(normalized)
        chains_res = identify_tit_sites(
            normalized, chains, add_ser_thr=ser_thr_titration
        )

    out_sites = {chain: [] for chain in chains_res.keys()}

    for chain, sites in chains_res.items():
        for resnumb, resname in sites.items():
            out_site = resnumb
            if int(resnumb) in insertions.get(chain, {}):
                terminal = resname if resname in ("NTR", "CTR") else None
                out_site = SiteID(chain, *insertions[chain][int(resnumb)], terminal)
            elif resname == "NTR":
                out_site += "N"
            elif resname == "CTR":
                out_site += "C"

            out_sites[chain].append(out_site)

    return out_sites, chains_res
