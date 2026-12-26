from pypka.log import checkDelPhiErrors
from pypka.pb_backends.base import PBBackend


class DelPhiBackend(PBBackend):
    """DelPhi through delphi4py. Uses focusing for the whole molecule."""

    name = "delphi4py"

    def create_molecule(self, in_crg, in_siz, in_pdb, logfile):
        from delphi4py import DelPhi4py

        params = self.config.delphi_params
        molecule = DelPhi4py(
            in_crg,
            in_siz,
            in_pdb,
            igrid=params.gsize,
            scale=params.scaleM,
            precision=params.precision,
            epsin=params.epsin,
            epsout=params.epssol,
            conc=params.ionicstr,
            ibctyp=params.bndcon,
            res2=params.maxc,
            nlit=params.nlit,
            nonit=params.nonit,
            relfac=0.0,
            relpar=0.0,
            pbx=params.pbx,
            pby=params.pby,
            isurftype=params.nanoshaper,
            debug=self.config.debug,
            outputfile=logfile,
        )
        checkDelPhiErrors(logfile, "readFiles", self.config.debug)
        return molecule

    def regular_run(self, molecule, acent, filename, logfile, ibctyp=None):
        molecule.runDelPhi(
            scale=self.config.delphi_params["scaleM"],
            nonit=0,
            nlit=self.config.delphi_params["nlit_fine"],
            relpar=0,
            relfac=0,
            acent=acent,
            pbx=False,
            pby=False,
            ibctyp=ibctyp,
            debug=self.config.debug,
            filename=filename,
            outputfile=logfile,
        )

    def solve_model_compound(self, molecule, acent, filename, logfile):
        params = self.config.delphi_params
        ibctyp = 4 if params["bndcon"] == 3 else params["bndcon"]

        self.regular_run(molecule, acent, filename, logfile, ibctyp=ibctyp)
        checkDelPhiErrors(logfile, "runDelPhi", self.config.debug)

        return molecule.getSolvation(), molecule.getSitePotential()

    def solve_titrating_molecule(self, molecule, acent, filename, logfile):
        params = self.config.delphi_params
        pbc_dim = params["pbc_dim"]

        if pbc_dim == 2 or (pbc_dim == 0 and params["bndcon"] == 3):
            # coarse run followed by a focused run around the site
            periodic = pbc_dim == 2
            stages = [
                {
                    "scale": params["scaleP"],
                    "scale_prefocus": params["scaleP"],
                    "nlit": params["nlit"],
                    "nonit": params["nonit"],
                    "relfac": params["relfac"],
                    "relpar": params["relpar"],
                    "pbx": periodic,
                    "pby": periodic,
                    "outputfile": logfile,
                    "debug": self.config.debug,
                    "filename": filename,
                },
                {
                    "scale": params["scaleM"],
                    "scale_prefocus": params["scaleP"],
                    "nlit": params["nlit_fine"],
                    "nonit": 0,
                    "relfac": 0,
                    "relpar": 0,
                    "pbx": False,
                    "pby": False,
                    "outputfile": logfile + "_focusing",
                    "debug": self.config.debug,
                    "filename": filename,
                },
            ]
            molecule.runFocusing(4, acent, 1, params=stages)
        else:
            self.regular_run(molecule, acent, filename, logfile)

        checkDelPhiErrors(logfile, "runDelPhi", self.config.debug)

        return molecule.getSolvation(), molecule.getSitePotential()
