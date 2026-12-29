Calculation manifests
=====================

Save a portable record alongside the results of a ``Titration``::

    import json
    from pathlib import Path
    from pypka.manifest import build_manifest

    manifest = build_manifest(calculation)
    Path("manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True, allow_nan=False)
    )

Schema version 1 records Python and package versions, the selected sites,
the effective calculation and PB settings (the ``delphi`` key covers
both solvers), the Monte Carlo seed and pH
grid, and per-pH diagnostics. Diagnostics use string keys such as ``"7.0"``.
Export before modifying the calculation's settings.

``input`` identifies the original structure **before** any conversion, or
the energy source on replay. File digests are SHA-256 over the original
bytes. For ``load_mc_energies_dict`` the digest covers compact, sorted-key
JSON (``json.dumps(data, sort_keys=True, separators=(",", ":"))`` encoded
as UTF-8). ``force_field`` includes the charge and radius databases and
each ``.st`` file in the selected state directory. Only base filenames
are included, not their directories or contents.

On replay, ``force_field`` and ``delphi`` describe the current configuration,
not necessarily the settings used to generate the energies. Consult the
saved energy file's ``provenance`` for the original settings, if available.
Keep the input files: a manifest identifies them but cannot reconstruct them.
