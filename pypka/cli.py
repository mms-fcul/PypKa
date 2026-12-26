import argparse
import os
import re

from pypka.config import SITE_PARAMETER, validate_fixed_sites, validate_sites
from pypka.main import Titration
from pypka import __version__


def _parse_fixed_sites(text):
    """Read decimal residue/state pairs, allowing quoted terminal identifiers."""
    if not text.startswith("{") or not text.endswith("}"):
        raise ValueError("fixed_sites must be a dictionary")
    body = text[1:-1].strip()
    states = {}
    if not body:
        return states
    for entry in body.removesuffix(",").split(","):
        match = re.fullmatch(
            r"""\s*(?:(-?\d+)|(['"])(-?\d+[NC]?)\2)\s*:\s*(\d+)\s*""", entry
        )
        if not match:
            raise ValueError(f"Invalid fixed_sites entry {entry!r}")
        number, _, quoted, state = match.groups()
        key = number or quoted
        if key[-1] not in "NC":
            key = int(key)
        if key in states:
            raise ValueError(f"Duplicate fixed_sites identifier {key}")
        states[key] = int(state)
    return states


def read_settings(filename):  # noqa: C901
    """
    Reads the settings file.

    This file should have the following format:
      - commented lines should being with a '#'
      - every parameter should be declared as such: name = value

    All parameter values are interpreted as strings, however, a type
        check is later performed for each declared input value.
    All parameter names not recognizable are reported as a warning.
    """
    parameters = {"lipid_definition": {}}
    sites = {}
    fixed_sites = {}
    with open(filename) as f:
        for nline, line in enumerate(f, 1):
            line = line.partition("#")[0].strip()
            if not line:
                continue
            location = f"{filename}:{nline}"
            parts = [value.strip() for value in line.split("=")]
            if len(parts) != 2 or not all(parts):
                raise IOError(f"Incorrect format in {location}: {line}")
            name, value = parts
            if name == "lipid_definition" or name.startswith("lipid_definition_"):
                names = [part.strip() for part in value.split(":")]
                if len(names) != 2 or not all(names):
                    raise ValueError(f"{location}: invalid lipid_definition")
                old, new = names
                if old in parameters["lipid_definition"]:
                    raise ValueError(
                        f"{location}: duplicate lipid_definition for {old}"
                    )
                parameters["lipid_definition"][old] = new
                continue
            if name in parameters:
                raise ValueError(f"{location}: duplicate parameter {name}")
            parameters[name] = value
            match = SITE_PARAMETER.fullmatch(name)
            if match:
                kind, chain = match.groups()
                chain = chain or " "
                if kind == "sites":
                    sites[chain] = [item.strip() for item in value.split(",")]
                else:
                    try:
                        fixed_sites[chain] = _parse_fixed_sites(value)
                    except ValueError as error:
                        raise ValueError(f"{location}: {error}") from error

    if not sites:
        raise ValueError('Missing mandatory "sites" parameter')
    if " " in sites and len(sites) != 1:
        raise ValueError("Cannot combine sites and sites_X parameters")
    if sites == {" ": ["all"]}:
        sites = "all"

    validate_sites(sites)
    return sites, validate_fixed_sites(fixed_sites, sites), parameters


def check_cli_args():
    """Gets the CLI arguments and interprets them"""
    parser = argparse.ArgumentParser(
        formatter_class=argparse.RawDescriptionHelpFormatter,
        description="""
PypKa
A python module for flexible Poisson-Boltzmann based pKa calculations with proton tautomerism

Documentation can be found at https://pypka.readthedocs.io/en/latest/

PypKa is distributed under the GPL-3.0, however delphi4py depends on DelPhi which is proprietary.
To use DelPhi the user is required to download the DelPhi license
https://honiglab.c2b2.columbia.edu/software/cgi-bin/software.pl?input=DelPhi
The optional nextgenpb-lite solver (pb_solver = ngpb_lite) is distributed under the
GPL-3.0-or-later.

Example:
python3 pypka.py params.dat --debug""",
    )

    # Mandatory Arguments
    parser.add_argument(
        "settings", help=" settings file name", default="settings.dat", action="store"
    )

    # Optional Arguments
    parser.add_argument(
        "--debug",
        help="activation of the debug mode " "to print extra information",
        action="store_true",
    )

    parser.add_argument(
        "--strict", action="store_true", help="reject unknown parameters"
    )
    parser.add_argument("--version", action="version", version=__version__)
    parser.add_argument(
        "--quiet", action="store_true", help="suppress progress and result summaries"
    )

    args = parser.parse_args()

    # Apply some criteria to input arguments
    if not os.path.isfile(args.settings):
        raise IOError("File {0} does not exist.".format(args.settings))

    # Read Settings File
    sites, fixed_sites, parameters = read_settings(args.settings)
    if args.strict:
        parameters["strict"] = True
    if args.quiet:
        parameters["progress"] = False

    return sites, fixed_sites, parameters, args.debug


def CLI():
    # Read command line arguments
    sites, fixed_sites, parameters, debug = check_cli_args()

    run = Titration(parameters, sites=sites, fixed_sites=fixed_sites, debug=debug)
    if run.config.pypka_params.progress:
        print("CLI exited successfully")
