class PBBackend:
    """Poisson-Boltzmann solver used to compute the PypKa energies.

    A backend provides the molecule data structure PypKa stores the atoms in
    and runs the two calculations needed for every tautomer. It is bound to
    the Config of the calculation it serves.

    The molecule object exposes the number of atoms ``natoms``, the arrays
    ``p_atpos`` (x, y, z), ``p_rad3``, ``p_chrgv4``, ``atinf`` and ``p_iatmed``,
    the ``get_*`` accessors of these arrays and ``changeStructureSize``. PypKa sets
    ``charged_atoms`` to the indexes of the atoms charged in any tautomer of the site and
    ``charge_sets`` to the charges by atom index of the tautomers that are solved next,
    including the current one, for the backends that can solve them together.
    """

    name: str

    def __init__(self, config):
        self.config = config

    def create_molecule(self, in_crg, in_siz, in_pdb, logfile):
        """Reads the atoms of in_pdb and assigns their charges and radii."""
        raise NotImplementedError

    def adapt_grid(self, molecule, site_centers):
        """Adapts the solver settings to the molecule and all site centers.

        It runs once in the main process, before the molecule is shared with
        the workers. Settings that the workers need are stored in the Config.
        """

    def solve_titrating_molecule(self, molecule, acent, filename, logfile):
        """Solves the whole molecule where only the titrating site is charged.

        Args:
            molecule: molecule with the charges of a single site tautomer
            acent (list): center of the site
            filename (str): name used for the solver parameter file
            logfile (str): name used for the solver log file

        Returns:
            tuple: solvation energy (kT) and the potential (kT/e) at all atoms
        """
        raise NotImplementedError

    def solve_model_compound(self, molecule, acent, filename, logfile):
        """Solves the isolated site tautomer.

        Takes and returns the same as solve_titrating_molecule
        """
        raise NotImplementedError

    def close(self):
        """Frees what was kept to speed up the following calculations."""
