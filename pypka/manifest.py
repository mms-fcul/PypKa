"""Portable provenance for a calculation, independent of its workspace."""

import hashlib
import json
import platform
from dataclasses import asdict
from importlib import metadata
from pathlib import Path

from pypka import __version__


def _file_info(filename):
    path = Path(filename)
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return {"name": path.name, "sha256": digest.hexdigest()}


def snapshot_inputs(config, fixed_sites=None):
    """Capture original inputs before preprocessing can replace the structure."""
    params = config.pypka_params
    if params.load_mc_energies:
        source = {"kind": "energies", **_file_info(params.load_mc_energies)}
    elif params.load_mc_energies_dict:
        encoder = json.JSONEncoder(sort_keys=True, separators=(",", ":"))
        digest = hashlib.sha256()
        for chunk in encoder.iterencode(params.load_mc_energies_dict):
            digest.update(chunk.encode("utf-8"))
        source = {"kind": "energies_dict", "sha256": digest.hexdigest()}
    else:
        source = {"kind": "structure", **_file_info(params.f_in)}

    preparation = []
    if source["kind"] == "structure" and params.clean_pdb:
        tables = Path(__file__).parent / "clean" / "tables"
        preparation = [
            _file_info(tables / f"{params.ff_family}.{suffix}")
            for suffix in ("DAT", "names")
        ]
    return {
        "input": source,
        "force_field": {
            "id": params.ffID,
            "preparation": preparation,
            "charges": _file_info(params.f_crg),
            "radii": _file_info(params.f_siz),
            "states": [
                _file_info(path) for path in sorted(Path(params.sts_path).glob("*.st"))
            ],
        },
        "sites": json.loads(json.dumps(params.sites, default=asdict)),
        "fixed_sites": json.loads(json.dumps(fixed_sites or {})),
    }


def _version(package):
    try:
        return metadata.version(package)
    except metadata.PackageNotFoundError:
        return None


def build_manifest(titration):
    """Return a detached, JSON-compatible record of inputs and run settings."""
    config = titration.config
    params = config.pypka_params
    pb = config.delphi_params
    mc = config.mc_params
    inputs = getattr(titration, "_manifest_inputs", None)
    if inputs is None:
        inputs = snapshot_inputs(config)
    manifest = {
        "schema_version": 1,
        **inputs,
        "versions": {
            "pypka": __version__,
            "python": platform.python_version(),
            **{
                name: _version(name)
                for name in ("nextgenpb-lite", "delphi4py", "pdb2pqr", "numpy", "gemmi")
            },
        },
        "settings": {
            key: getattr(params, key)
            for key in (
                "temp",
                "ncpus",
                "ffinput",
                "clean_pdb",
                "pdb2pqr_h_opt",
                "preserve_heavy_atoms",
                "remove_hs",
                "keep_ions",
                "ser_thr_titration",
                "cutoff",
                "slice",
                "box",
                "CpHMD_mode",
                "isoelectric_point",
            )
        },
        "delphi": {key: getattr(pb, key) for key in pb.input_type},
        "mc": {key: getattr(mc, key) for key in (*mc.input_type, "pH_values")},
        "mc_diagnostics": titration.mc_diagnostics,
    }
    # Make numeric pH keys strings and detach lists from the running calculation.
    return json.loads(json.dumps(manifest, allow_nan=False))
