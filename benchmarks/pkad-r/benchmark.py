"""Rescore the frozen PKAD-R predictions, optionally replacing just checkout PypKa."""

import argparse
import csv
import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
TIERS = ("smoke", "development", "validation")
METHODS = (
    "null",
    "pypka_ref",
    "pypka_dev",
    "propka",
    "pkai",
    "pkai_plus",
    "delphipka",
    "mcce",
)
TERMINI = ("NTR", "CTR")
TERMINAL_METHODS = ("null", "pypka_ref", "pypka_dev", "propka", "mcce")


def read_rows(path):
    with path.open(newline="", encoding="utf-8") as file:
        return list(csv.DictReader(file))


def write_rows(file, rows):
    writer = csv.DictWriter(file, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


def key(row):
    return f"{row['chain']}:{row['input_number']}:{row['group']}"


def select(rows, tier):
    return [r for r in rows if TIERS.index(r["tier"]) <= TIERS.index(tier)]


def score(tier, subset, rows, method, reference="experiment"):
    matched = [r for r in rows if r[method] != "" and r[reference] != ""]
    errors = [float(r[method]) - float(r[reference]) for r in matched]
    if not all(math.isfinite(e) for e in errors):
        raise ValueError(f"Non-finite error: {tier}, {subset}, {method}")
    n = len(errors)
    return {
        "tier": tier,
        "subset": subset,
        "method": method,
        "reference": reference,
        "eligible": len(rows),
        "n": n,
        "coverage": f"{n / len(rows):.6f}" if rows else "",
        "pdbs_scored": len({r["pdb"] for r in matched}),
        "rmse": f"{math.sqrt(math.fsum(e*e for e in errors) / n):.6f}" if n else "",
        "mae": f"{math.fsum(map(abs, errors)) / n:.6f}" if n else "",
        "bias": f"{math.fsum(errors) / n:.6f}" if n else "",
        "max_abs": f"{max(map(abs, errors)):.6f}" if n else "",
    }


def subsets(rows):
    """Use the same cumulative tiers and matched sites for both score tables."""
    for tier in TIERS:
        if not any(r["tier"] == tier for r in rows):
            continue
        candidates = select(rows, tier)
        clean = [r for r in candidates if not r["flag"]]
        ends = [r for r in clean if r["group"] in TERMINI]
        yield tier, {
            "candidates": candidates,
            "unflagged": clean,
            "side_chains": [r for r in clean if r["group"] not in TERMINI],
            "termini": ends,
            "common": [r for r in clean if all(r[m] != "" for m in METHODS)],
            "common_termini": [
                r for r in ends if all(r[m] != "" for m in TERMINAL_METHODS)
            ],
        }


def summarize(rows):
    for tier, groups in subsets(rows):
        for name, sites in groups.items():
            methods = TERMINAL_METHODS if name == "common_termini" else METHODS
            for method in methods:
                yield score(tier, name, sites, method)
        for name in ("candidates", "unflagged"):
            yield score(tier, name, groups[name], "pypka_dev", "pypka_ref")


def rerun(rows, cpus, out):
    hashes = {r["pdb"]: r["input_sha256"] for r in read_rows(HERE / "structures.csv")}
    env = dict(
        os.environ,
        PYTHONHASHSEED="0",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        NUMEXPR_NUM_THREADS="1",
    )
    for pdb in sorted({r["pdb"] for r in rows}):
        coordinates = (HERE / "inputs" / f"{pdb}.pdb").read_bytes()
        if hashlib.sha256(coordinates).hexdigest() != hashes[pdb]:
            raise ValueError(f"Changed input coordinates: {pdb}")
        print(f"Running PypKa: {pdb}", file=sys.stderr)
        # PypKa uses global configuration and creates fixed filenames in its cwd.
        with tempfile.TemporaryDirectory() as work, (out / f"{pdb}.log").open(
            "w"
        ) as log:
            (Path(work) / "protein.pdb").write_bytes(coordinates)
            try:
                subprocess.run(
                    [
                        sys.executable,
                        HERE / "protocol/calculate.py",
                        "pypka_dev",
                        str(cpus),
                    ],
                    cwd=work,
                    env=env,
                    stdout=log,
                    stderr=subprocess.STDOUT,
                    check=True,
                )
            except subprocess.CalledProcessError as exc:
                raise RuntimeError(f"PypKa failed for {pdb}; see {log.name}") from exc
            results = json.loads((Path(work) / "result.json").read_text())
        for row in rows:
            if row["pdb"] == pdb:
                value = results.get(key(row))
                row["pypka_dev"] = "" if value is None else value
                if value is None:
                    reason = "out_of_range" if key(row) in results else "not_reported"
                    print(f"{pdb} {key(row)} {reason}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--rerun", choices=TIERS, help="Rerun checkout PypKa up to this tier"
    )
    parser.add_argument("--cpus", type=int, default=2)
    parser.add_argument("--out", type=Path, help="New output directory for a rerun")
    args = parser.parse_args()
    rows = read_rows(HERE / "predictions.csv")
    if not args.rerun:
        if args.out:
            parser.error("--out requires --rerun")
        write_rows(sys.stdout, list(summarize(rows)))
        return
    if not args.out or not 1 <= args.cpus <= 64:
        parser.error("--rerun requires --out and 1 to 64 CPUs")
    args.out.mkdir(parents=True, exist_ok=False)
    rows = select(rows, args.rerun)
    rerun(rows, args.cpus, args.out)
    with (args.out / "predictions.csv").open("w", newline="") as file:
        write_rows(file, rows)
    with (args.out / "metrics.csv").open("w", newline="") as file:
        write_rows(file, list(summarize(rows)))


if __name__ == "__main__":
    main()
