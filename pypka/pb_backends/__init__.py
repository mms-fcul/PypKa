import platform
import sys


def delphi_supported():
    """delphi4py only publishes x86-64 Linux wheels."""
    return sys.platform == "linux" and platform.machine() == "x86_64"


def get_backend(config):
    """Returns the Poisson-Boltzmann backend of a calculation.

    The solver packages are only imported when they are used.
    """
    if config.delphi_params["pb_solver"] == "ngpb_lite":
        from pypka.pb_backends.ngpb import NGPBBackend

        return NGPBBackend(config)

    from pypka.pb_backends.delphi import DelPhiBackend

    return DelPhiBackend(config)
