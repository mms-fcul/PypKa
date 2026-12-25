import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

from pypka import Titration, __version__
from pypka.config import Config
from pypka.manifest import build_manifest, snapshot_inputs

ENERGIES = Path(__file__).parent / "proteins/2A25_decoupledmc/energies.json"
PARAMS = dict(structure="unused.pdb", pH=7, seed=42, mcsteps=50, eqsteps=10, ncpus=1)


def test_manifest_preserves_original_inputs(tmp_path):
    structure = tmp_path / "sample.gro"
    structure.write_bytes(b"original")
    charges = tmp_path / "custom.crg"
    charges.write_bytes(b"charges")
    config = Config(
        dict(PARAMS, structure=str(structure), f_crg=str(charges)), {"A": (2,)}
    )
    inputs = snapshot_inputs(config, {"A": {3: 0, "4C": 1}})
    config.pypka_params.redefine_f_in("input.pdb")
    structure.unlink()
    charges.write_bytes(b"changed")
    run = SimpleNamespace(config=config, _manifest_inputs=inputs, mc_diagnostics={})
    manifest = build_manifest(run)
    assert manifest["input"] == {
        "kind": "structure",
        "name": "sample.gro",
        "sha256": hashlib.sha256(b"original").hexdigest(),
    }
    assert manifest["fixed_sites"] == {"A": {"3": 0, "4C": 1}}
    field = manifest["force_field"]
    assert field["charges"]["sha256"] == hashlib.sha256(b"charges").hexdigest()
    radii = Path(config.pypka_params.f_siz)
    assert field["radii"]["sha256"] == hashlib.sha256(radii.read_bytes()).hexdigest()
    state = field["states"][0]
    path = Path(config.pypka_params.sts_path) / state["name"]
    assert state["sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()
    assert str(tmp_path) not in json.dumps(manifest)


def test_manifest_replay_records_sampling_and_not_placeholder_structure():
    run = Titration(dict(PARAMS, load_mc_energies=str(ENERGIES)))
    manifest = build_manifest(run)
    serialized = json.dumps(manifest, allow_nan=False, sort_keys=True)
    assert json.loads(serialized) == manifest
    assert str(ENERGIES.parent) not in serialized
    assert "unused.pdb" not in serialized
    assert (
        manifest["input"]["sha256"] == hashlib.sha256(ENERGIES.read_bytes()).hexdigest()
    )
    assert manifest["versions"]["pypka"] == __version__
    assert manifest["mc"]["seed"] == 42
    assert manifest["mc"]["pH_values"] == [7]
    assert manifest["mc_diagnostics"]["7.0"] == run.mc_diagnostics[7]
    manifest["mc_diagnostics"]["7.0"]["steps"] = 0
    assert run.mc_diagnostics[7]["steps"] == 50


def test_dictionary_hash_is_order_independent_and_content_sensitive():
    def source(data):
        config = Config(dict(PARAMS, load_mc_energies_dict=data), "all")
        return snapshot_inputs(config)["input"]

    first = source({"a": [1], "b": {"x": 2}})
    assert first == source({"b": {"x": 2}, "a": [1]})
    assert first != source({"a": [1], "b": {"x": 3}})
