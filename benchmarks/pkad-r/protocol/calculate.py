"""Run one predictor in a private directory containing protein.pdb."""

import json
import math
import os
import re
import shutil
import subprocess
import sys
from itertools import groupby
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SOURCE = "protein.pdb"


def add(results, chain, number, group, value):
    key = f"{chain}:{int(number)}:{group}"
    if key in results:
        raise ValueError(f"duplicate group: {key}")
    if value is not None and not math.isfinite(value):
        raise ValueError(f"nonfinite pKa: {key} {value}")
    results[key] = value


def run_pypka(method, workers):
    checkout = ROOT.parents[2]
    if method == "pypka_dev":
        sys.path.insert(0, str(checkout))
    import pypka

    module = Path(pypka.__file__).resolve()
    print(pypka.__version__, module, flush=True)
    if method == "pypka_dev":
        if module != checkout / "pypka" / "__init__.py":
            raise RuntimeError(f"Expected PypKa from {checkout}, got {module}")
    elif "site-packages" not in module.parts or pypka.__version__ != "2.10.0":
        raise RuntimeError(
            "The reference run requires the PyPI release of PypKa 2.10.0"
        )

    return pypka.Titration(
        {
            "structure": SOURCE,
            "ncpus": int(workers),
            "ffID": "G54A7",
            "temp": 298,
            "epsin": 20.0,
            "epssol": 80.0,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "ser_thr_titration": True,
            "pH": "0-14",
            "pHstep": 0.25,
            "seed": 1234567,
            "eqsteps": 1000,
            "mcsteps": 200000,
        }
    )


def delphi_input(pdb):
    # Both the focusing grid and the titration network need intact side chains.
    extra = json.loads((ROOT / "delphi_atoms.json").read_text()).get(pdb)
    if not extra:
        return SOURCE
    lines = []
    for residue, block in groupby(
        Path(SOURCE).read_text().splitlines(), key=lambda line: line[17:26]
    ):
        records = list(block)
        if residue in extra:
            at = len(records) - int(records[-1][12:16].strip() == "OXT")
            records[at:at] = extra.pop(residue)
        lines.extend(records)
    if extra:
        raise ValueError(f"Unmatched rebuilt residues: {pdb} {list(extra)}")
    Path("complete.pdb").write_text("\n".join(lines) + "\n")
    return "complete.pdb"


def delphi_config(base, pdb, method):
    source = delphi_input(pdb)
    Path("param2").symlink_to(base / "param2", target_is_directory=True)
    config = (base / "run.prm").read_text().replace("sample.pdb", source)
    config = config.replace("param/", "param2/").replace(
        "Calculate More Residues            : F",
        "Calculate More Residues            : T",
    )
    config = config.replace(
        "Salt Concentration                 : 0.15",
        "Salt Concentration                 : 0.10",
    )
    config = config.replace(
        "Cluster Delimitation Threshold (A) : 12.0",
        "Cluster Delimitation Threshold (A) : 10.1",
    )
    if method == "delphi_pb":
        config = config.replace(
            "Do pKa's  Calculation              : T",
            "Do pKa's  Calculation              : F",
        )
    else:
        config = config.replace(
            "Do Energy Calculation              : T",
            "Do Energy Calculation              : F",
        )
        folder = ROOT / "jobs/delphi_pb" / pdb
        if (folder / source).read_bytes() != Path(source).read_bytes():
            raise RuntimeError("Inconsistent DelPhiPKa input")
        for fn in ("energies.txt", "pairwise.txt"):
            shutil.copyfile(folder / fn, fn)
    Path("run.prm").write_text(config)


def run_delphi(method, workers):
    import resource

    base = ROOT / "DelphiPka"
    pdb = Path.cwd().name
    delphi_config(base, pdb, method)
    resource.setrlimit(resource.RLIMIT_AS, (8 * 1024**3, 8 * 1024**3))
    if method == "delphi_fit" and pdb in ("1FEZ", "1GYM"):
        os.environ.update(
            OMP_NUM_THREADS="4", OMP_THREAD_LIMIT="4", OMP_WAIT_POLICY="PASSIVE"
        )
        command = [base / "bin/delphiPKa_omp"]
    elif int(workers) > 1:
        mpi = ROOT / "mpi"
        os.environ["LD_LIBRARY_PATH"] = f"{mpi}/lib:" + os.environ["LD_LIBRARY_PATH"]
        command = [mpi / "bin/mpiexec", "-n", workers, mpi / "DelphiPka/bin/delphiPKa"]
    else:
        command = [base / "bin/delphiPKa"]
    print("DelPhiPKa command:", *command, flush=True)
    subprocess.run([*command, "run.prm"], check=True)
    n = (len(Path("energies.txt").read_text().splitlines()) - 1) // 2
    if n < 1 or sum(1 for _ in Path("pairwise.txt").open()) != 4 * n * n + 1:
        raise ValueError("Incomplete DelPhiPKa energies")
    if method == "delphi_pb":
        return {"groups": n}
    results = {}
    for line in Path("pKa.csv").read_text().splitlines()[1:]:
        label, value, *_ = line.split()
        group, number, chain = re.fullmatch(r"([A-Z]{3})(\d{4})(.)", label).groups()
        add(
            results,
            chain,
            number,
            group,
            None if value == "undetermined" else float(value),
        )
    if len(results) != n or len(Path("clusters.txt").read_text().splitlines()) != n:
        raise ValueError("Incomplete DelPhiPKa network or fits")
    return results


def run_mcce(workers):
    base = ROOT / "MCCE4-Alpha/bin"
    source = SOURCE
    tmp = Path.cwd() / "scratch"
    tmp.mkdir()
    if Path.cwd().name == "7M2Z":
        # The legacy DelPhi grid fails in this deposit's far-offset frame.
        lines = Path(source).read_text().splitlines()
        for i, line in enumerate(lines):
            if line.startswith("ATOM  "):
                coords = "".join(
                    f"{float(line[k:k + 8]) - shift:8.3f}"
                    for k, shift in zip((30, 38, 46), (173, 196, 228))
                )
                lines[i] = line[:30] + coords + line[54:]
        source = "centered.pdb"
        Path(source).write_text("\n".join(lines) + "\n")
    Path("energies").mkdir()
    for step, args in enumerate(
        [
            [source, "--dry"],
            ["-l", "1"],
            ["-s", "delphi", "-p", workers, "-salt", "0.1", "-t", str(tmp)],
            ["-u", "MONTE_SEED=1234567"],
        ],
        1,
    ):
        subprocess.run([sys.executable, base / f"step{step}.py", *args], check=True)
    results = {}
    for line in Path("pK.out").read_text().splitlines()[1:]:
        label, value, *_ = line.split()
        prediction = float(value) if re.fullmatch(r"-?\d+\.?\d*", value) else None
        add(results, label[4], label[5:9], label[:3], prediction)
    return results


def calculate(method, workers):
    results = {}
    if method in ("pypka_ref", "pypka_dev"):
        for site in run_pypka(method, workers):
            add(
                results,
                site.molecule.chain,
                site.getResNumber(),
                site.res_name,
                site.pK,
            )
    elif method == "propka":
        from propka.run import single

        molecule = single(SOURCE, optargs=["-q"], write_pka=False)
        for g in molecule.conformations["AVR"].get_titratable_groups():
            kind = {"N+": "NTR", "C-": "CTR"}.get(g.residue_type, g.residue_type)
            add(results, g.atom.chain_id, g.atom.res_num, kind, g.pka_value)
    elif method in ("pkai", "pkai_plus"):
        from pkai.pKAI import pKAI

        name = "pKAI" if method == "pkai" else "pKAI+"
        for site in pKAI(SOURCE, model_name=name, device="cpu", threads=1):
            add(results, *site)
    elif method in ("delphi_pb", "delphi_fit"):
        return run_delphi(method, workers)
    elif method == "mcce":
        return run_mcce(workers)
    else:
        raise ValueError(method)
    return results


if __name__ == "__main__":
    method, workers = sys.argv[1:]
    results = calculate(method, workers)
    if not results:
        raise RuntimeError(f"No predictions from {method}")
    Path("result.json").write_text(
        json.dumps(results, indent=1, sort_keys=True, allow_nan=False)
    )
