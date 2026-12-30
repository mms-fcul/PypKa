import logging
from contextlib import contextmanager
from math import ceil

import numpy as np

from pypka.log import checkDelPhiErrors
from pypka.pb_backends import delphi_supported
from pypka.pb_backends.base import PBBackend
from pypka.pb_backends.exit_guard import set_running

logger = logging.getLogger(__name__)

# Scale of the added outer stage, unless the molecule needs a wider grid
MAX_OUTER_SCALE = 0.5
# DelPhi crashes on large molecules when the grid is much coarser than this
MIN_OUTER_SCALE = 0.1


@contextmanager
def fail_on_exit():
    """DelPhi can end the process with status 0. Turn that into a failure."""
    set_running(True)
    try:
        yield
    finally:
        set_running(False)


class DelPhiBackend(PBBackend):
    """DelPhi through delphi4py. Uses focusing for the whole molecule."""

    name = "delphi4py"

    def create_molecule(self, in_crg, in_siz, in_pdb, logfile):
        try:
            from delphi4py import DelPhi4py
        except ModuleNotFoundError as err:
            if err.name != "delphi4py":
                raise
            if delphi_supported():
                hint = 'Install it with pip install "pypka[delphi]".'
            else:
                hint = "It is only available on x86-64 Linux."
            raise ImportError(
                f"pb_solver = delphi4py requires the optional DelPhi backend. {hint}"
            ) from err

        params = self.config.delphi_params
        with fail_on_exit():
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

    def adapt_grid(self, molecule, site_centers):
        """Chooses focusing scales whose first grid encloses the whole molecule."""
        params = self.config.delphi_params
        if not params.use_adaptive_focusing:
            return

        coarse, fine = params["scaleP"], params["scaleM"]
        if fine <= coarse:
            raise ValueError("Adaptive focusing requires scaleM > scaleP.")

        # Match DelPhi's atom extrema, including radii, without forming all
        # site-atom pairs. The most distant center can differ on each axis.
        centers = np.array(site_centers, dtype=float)
        positions = np.asarray(molecule.p_atpos, dtype=float)
        radii = np.asarray(molecule.p_rad3, dtype=float)[:, None]
        lower = (positions - radii).min(axis=0)
        upper = (positions + radii).max(axis=0)
        reach = max((upper - centers).max(), (centers - lower).max())

        scales: tuple[float, ...] = (coarse, fine)
        filled = (molecule.igrid - 1) // 2 * params["grid_fill"]
        if reach * coarse > filled:
            outer = min(MAX_OUTER_SCALE, filled / reach)
            if outer < MIN_OUTER_SCALE:
                size = 2 * ceil(reach * MIN_OUTER_SCALE / params["grid_fill"]) + 1
                raise ValueError(
                    f"The molecule is too large for gsize={molecule.igrid}. "
                    f"Adaptive focusing requires gsize >= {size}."
                )
            scales = (outer, coarse, fine)
            logger.info("Adaptive DelPhi focusing: scales=%s", scales)
        params.focusing_scales = scales

    def regular_run(self, molecule, acent, filename, logfile, ibctyp):
        with fail_on_exit():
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
            # coarse runs followed by a focused run around the site
            periodic = pbc_dim == 2
            scales = params.focusing_scales or (params["scaleP"], params["scaleM"])
            stages = []
            for step, scale in enumerate(scales):
                first = step == 0
                last = step == len(scales) - 1
                suffix = "_focusing" if last else "_intermediate"
                stages.append(
                    {
                        "scale": scale,
                        "scale_prefocus": scales[max(0, step - 1)],
                        "nlit": params["nlit_fine"] if last else params["nlit"],
                        "nonit": params["nonit"] if first else 0,
                        "relfac": params["relfac"] if first else 0,
                        "relpar": params["relpar"] if first else 0,
                        "pbx": first and periodic,
                        "pby": first and periodic,
                        "outputfile": logfile if first else logfile + suffix,
                        "debug": self.config.debug,
                        "filename": filename,
                    }
                )
            with fail_on_exit():
                molecule.runFocusing(4, acent, len(stages) - 1, params=stages)

            # the first grid has to enclose the molecule, the focused ones
            # are meant to cut it
            mode = "outer" if params.use_adaptive_focusing else "runDelPhi"
            checkDelPhiErrors(logfile, mode, self.config.debug)
            for stage in stages[1:]:
                checkDelPhiErrors(stage["outputfile"], "runDelPhi", self.config.debug)
        else:
            self.regular_run(
                molecule, acent, filename, logfile, ibctyp=params["bndcon"]
            )
            checkDelPhiErrors(logfile, "runDelPhi", self.config.debug)

        return molecule.getSolvation(), molecule.getSitePotential()
