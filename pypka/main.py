import logging
import os
from contextlib import contextmanager, nullcontext
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory, mkdtemp
from threading import Lock
from pypka.clean.formats import get_chains_from_file
from pypka.clean.sites import identify_tit_sites

from pypka.clean import pipeline
from pypka.clean.pdb_out import write_output_structure
from pypka.clean.prepare import normalize_structure
from pypka.concurrency import create_solver, run_pb, run_interactions
from pypka.config import Config, validate_fixed_sites
from pypka.constants import KBOLTZ
from pypka.manifest import snapshot_inputs
from pypka.pb_backends import get_backend
from pypka.site_id import SiteID
from pypka.mc.energies import load_energies
from pypka.mc.run_mc import MonteCarlo

# The calculation workspace changes the process-wide working directory.
_calculation_lock = Lock()
logger = logging.getLogger(__name__)


@contextmanager
def _workspace(config):
    # DelPhi creates files relative to the process directory.
    config.resolve_paths()
    debug = config.debug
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


def _load_replay(config):
    molecules = load_energies(config)
    params = config.pypka_params
    if config.parallel_params.sequence is None and (
        params.isoelectric_point or params.f_all_prot_out
    ):
        raise ValueError("Saved energies lack sequence metadata required for charge and pI")
    return molecules


def validate_inputs(parameters, sites, fixed_sites, debug=False):
    """Run the preparation or replay reader without starting either solver."""
    with _calculation_lock:
        config = Config(parameters, sites, debug)
        with _workspace(config):
            params = config.pypka_params
            if params.load_mc_energies or params.load_mc_energies_dict:
                _load_replay(config)
            else:
                pipeline.prepare(config, params.sites, fixed_sites)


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
            self.config = Config(parameters, sites, debug, mp_context)
            sites = self.config.pypka_params.sites
            fixed_sites = validate_fixed_sites(fixed_sites, sites)
            with _workspace(self.config):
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

    def _progress(self, message):
        if self.config.pypka_params.progress:
            print(message)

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

        self._progress("Start MC")
        self.run_mc()

        if self.config.pypka_params["f_structure_out"]:
            sites = self.get_all_sites(get_list=True)
            write_output_structure(
                self.config, sites, self.molecules, self.delphi_input_content
            )

    def mc_only_run(self):
        self._manifest_inputs = snapshot_inputs(self.config)
        self.molecules = _load_replay(self.config)
        self.sequence = self.config.parallel_params.sequence
        self._missing_charge_metadata = self.sequence is None
        self.run_mc()

    def preprocessing(self, sites, fixed_sites):
        self._manifest_inputs = snapshot_inputs(self.config, fixed_sites)
        prepared = pipeline.prepare(self.config, sites, fixed_sites)
        self.molecules = prepared.molecules
        self.sequence = prepared.sequence
        self._solver_input = prepared.solver_input
        self.preprocessing_report = prepared.report

    def create_molecule(self, sites, renumbered):
        return pipeline.create_molecules(
            self.config, self.molecules, sites, renumbered, self.config.pypka_params.f_in
        )

    def assign_residues_to_molecule(self, chains_res):
        pipeline.assign_residues(self.molecules, chains_res, self.config.pypka_params.f_in)

    def get_total_atoms(self):
        return sum(molecule.getNAtoms() for molecule in self.molecules.values())

    def get_all_sites(self, get_list=False):
        sites = [] if get_list else {}
        for chain, molecule in self.molecules.items():
            chain_sites = molecule.getSitesOrdered()
            if get_list:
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
        self._solver = create_solver(self.config, pipeline.SOLVER_INPUT)
        site_centers = [site.getCenter() for site in self.get_all_sites(get_list=True)]
        get_backend(self.config).adapt_grid(self._solver, site_centers)

        if self.config.pypka_params["f_structure_out"]:
            self.delphi_input_content = self._solver_input.decode().splitlines(True)
        if self.config.pypka_params["save_pdb"]:
            Path(self.config.pypka_params.save_pdb).write_bytes(self._solver_input)

        if not self.config.debug:
            os.remove(pipeline.SOLVER_INPUT)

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
        with _calculation_lock, _workspace(self.config):
            self._launch_pb()

    def _launch_pb(self):
        if self.get_total_sites() < 1:
            raise Exception("At least one site has to be correctly defined.")

        all_tautomers = list(self.iterAllSitesTautomers())

        results = run_pb(self.config, all_tautomers, self._solver_input, self._solver)

        self._progress("PB Runs Ended")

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

        self._progress("MC Runs Ended")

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
