def get_backend(config):
    """Returns the Poisson-Boltzmann backend of a calculation.

    The solver packages are only imported when they are used.
    """
    from pypka.pb_backends.delphi import DelPhiBackend

    return DelPhiBackend(config)
