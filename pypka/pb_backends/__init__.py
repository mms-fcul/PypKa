def get_backend(config):
    """Returns the Poisson-Boltzmann backend of a calculation.

    The solver packages are only imported when they are used.
    """
    if config.delphi_params["pb_solver"] == "ngpb_lite":
        from pypka.pb_backends.ngpb import NGPBBackend

        return NGPBBackend(config)

    from pypka.pb_backends.delphi import DelPhiBackend

    return DelPhiBackend(config)
