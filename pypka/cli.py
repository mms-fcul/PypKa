import argparse
import json
import platform
import re
import sys
from importlib import import_module, metadata
from pathlib import Path
from typing import Literal, Optional, Union

from rich_argparse import RawDescriptionRichHelpFormatter

from pypka import __version__
from pypka.config import SITE_PARAMETER, validate_fixed_sites, validate_sites
from pypka.main import Titration, validate_inputs
from pypka.manifest import build_manifest
from pypka.pb_backends import delphi_supported

Sites = Union[Literal["all"], dict[str, list[str]]]
States = dict[Union[int, str], int]
Settings = tuple[Sites, dict[str, States], dict[str, object]]


def _parse_fixed_sites(text: str) -> States:
    """Read decimal residue/state pairs, allowing quoted terminal identifiers."""
    if not text.startswith("{") or not text.endswith("}"):
        raise ValueError("fixed_sites must be a dictionary")
    body = text[1:-1].strip()
    states: States = {}
    if not body:
        return states
    for entry in body.removesuffix(",").split(","):
        match = re.fullmatch(r"""\s*(?:(-?\d+)|(['"])(-?\d+[NC]?)\2)\s*:\s*(\d+)\s*""", entry)
        if not match:
            raise ValueError(f"Invalid fixed_sites entry {entry!r}")
        number, _, quoted, state = match.groups()
        token = number or quoted
        key: Union[str, int] = token if token[-1] in "NC" else int(token)
        if key in states:
            raise ValueError(f"Duplicate fixed_sites identifier {key}")
        states[key] = int(state)
    return states


def read_settings(filename: Union[str, Path]) -> Settings:  # noqa: C901
    """
    Reads the settings file.

    This file should have the following format:
      - commented lines should being with a '#'
      - every parameter should be declared as such: name = value

    All parameter values are interpreted as strings, however, a type
        check is later performed for each declared input value.
    All parameter names not recognizable are reported as a warning.
    """
    lipids: dict[str, str] = {}
    parameters: dict[str, object] = {"lipid_definition": lipids}
    sites: dict[str, list[str]] = {}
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
                if old in lipids:
                    raise ValueError(f"{location}: duplicate lipid_definition for {old}")
                lipids[old] = new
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
    selection: Sites = "all" if sites == {" ": ["all"]} else sites
    validate_sites(selection)
    return selection, validate_fixed_sites(fixed_sites, selection), parameters


def _parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        prog="pypka",
        description="Predict pKa values and protonation states.",
        formatter_class=RawDescriptionRichHelpFormatter,
        epilog="""Examples:
  pypka predict protein.cif --workers 4 --json results.json
  pypka validate --settings parameters.dat
  pypka parameters.dat  (legacy syntax)

Documentation: https://pypka.readthedocs.io/en/latest/
PypKa: LGPL-3.0. Default nextgenpb-lite: GPL-3.0-or-later.
Optional DelPhi is proprietary and requires a license:
https://honiglab.c2b2.columbia.edu/software/cgi-bin/software.pl?input=DelPhi""",
    )
    parser.add_argument("--version", action="version", version=__version__)
    commands = parser.add_subparsers(title="commands", dest="command", required=True)

    def add_command(name: str, description: str) -> argparse.ArgumentParser:
        return commands.add_parser(
            name,
            help=description,
            description=description,
            formatter_class=RawDescriptionRichHelpFormatter,
        )

    add_command("doctor", "Check the runtime and solver installations.")
    predict = add_command("predict", "Run a titration.")
    validate = add_command("validate", "Prepare inputs without running PB or MC.")
    for command in (predict, validate):
        source = command.add_mutually_exclusive_group(required=True)
        source.add_argument("structure", nargs="?", help="PDB, PQR, GRO or mmCIF file")
        source.add_argument("--settings", type=Path, help="read a parameter file instead")
        command.add_argument("--workers", type=int, help="worker count (-1: all physical cores)")
        command.add_argument("--ph", help="single pH or range, e.g. 7 or 4,10")
        command.add_argument("--strict", action="store_true", help="reject unknown settings")
        command.add_argument("--quiet", action="store_true", help="suppress progress and summaries")
        command.add_argument(
            "--debug", action="store_true", help="show tracebacks and keep workspace"
        )
    exports = predict.add_argument_group("result files")
    for name, description in (
        ("json", "titration results as JSON"),
        ("csv", "one CSV row per site and pH"),
        ("manifest", "run settings and provenance as JSON"),
    ):
        exports.add_argument(
            f"--{name}", type=Path, metavar="FILE", help=f"write {description} (new file)"
        )

    argv = sys.argv[1:]
    legacy = bool(argv and argv[0] not in (*commands.choices, "-h", "--help", "--version"))
    args = parser.parse_args(["predict", *argv] if legacy else argv)
    if legacy and args.structure:
        args.settings = Path(args.structure)
    return args


def check_cli_args(
    args: Optional[argparse.Namespace] = None,
) -> tuple[Sites, dict[str, States], dict[str, object], bool]:
    if args is None:
        args = _parse_args()
    if args.settings:
        sites, fixed_sites, parameters = read_settings(args.settings)
    else:
        sites, fixed_sites = "all", {}
        parameters = {"structure": args.structure, "ncpus": 1}
    if args.workers is not None:
        parameters["ncpus"] = args.workers
    if args.ph is not None:
        parameters.pop("pHmin", None)
        parameters.pop("pHmax", None)
        parameters["pH"] = args.ph
    if args.strict:
        parameters["strict"] = True
    if args.quiet:
        parameters["progress"] = False

    return sites, fixed_sites, parameters, args.debug


def _doctor() -> None:
    print(f"PypKa {__version__} | Python {platform.python_version()} | {platform.platform()}")
    for module in ("pypka.mc.mc", "pypka.pb_backends.exit_guard"):
        import_module(module)
        print(f"{module}: available")
    for package in ("numpy", "pdb2pqr", "gemmi", "delphi4py", "nextgenpb-lite"):
        try:
            version = metadata.version(package)
        except metadata.PackageNotFoundError:
            if package != "delphi4py":
                raise
            note = "optional" if delphi_supported() else "x86-64 Linux only"
            print(f"delphi4py: not installed ({note})")
            continue
        import_module(package.replace("-", "_"))
        print(f"{package}: {version}")


def _predict(args: argparse.Namespace) -> None:
    sites, fixed_sites, parameters, debug = check_cli_args(args)
    exports: dict[str, Path] = {
        name: path for name in ("json", "csv", "manifest") if (path := getattr(args, name))
    }
    paths = [path.resolve() for path in exports.values()]
    if len(set(paths)) != len(paths):
        raise ValueError("Each export needs a distinct path")
    for path in paths:
        if path.exists():
            raise FileExistsError(f"Refusing to overwrite {path}")
        if not path.parent.is_dir():
            raise FileNotFoundError(f"Missing export directory: {path.parent}")
    run = Titration(parameters, sites=sites, fixed_sites=fixed_sites, debug=debug)
    for kind, path in exports.items():
        if kind == "manifest":
            text = json.dumps(build_manifest(run), indent=2, allow_nan=False)
        else:
            text = run.to_json() if kind == "json" else run.to_csv()
        with path.open("x", encoding="utf-8", newline="") as stream:
            stream.write(text)
    if run.config.pypka_params.progress:
        print("CLI exited successfully")


def CLI() -> None:
    args = _parse_args()
    try:
        if args.command == "doctor":
            _doctor()
        elif args.command == "validate":
            sites, fixed_sites, parameters, debug = check_cli_args(args)
            validate_inputs(parameters, sites, fixed_sites, debug)
            if not args.quiet:
                print("Input validation passed")
        else:
            _predict(args)
    except (ValueError, OSError, ImportError, RuntimeError) as exc:
        if getattr(args, "debug", False):
            raise
        raise SystemExit(f"pypka {args.command}: {exc}") from exc
