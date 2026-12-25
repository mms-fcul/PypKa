"""Replay candidate MC stopping rules on saved energies, without changing production runs."""

import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from pypka.constants import MAXNPKHALFS, PKAPLACEHOLDER
from pypka.mc.mc import prepare_mc, sample_chunks, sample_mc
from pypka.mc.run_mc import calcpKhalfs

PH = np.arange(0, 14.25, 0.25)
SEEDS = (1234567, 314159, 271828)
REFERENCE_SEEDS = (161803, 141421, 173205)
BATCH = 2500
FIRST_CHECK = 50000 // BATCH
CHECK_INTERVAL = 5000 // BATCH
LIMIT = 200000
EQ = 1000
TARGETS = (0.001, 0.002, 0.003, 0.004, 0.005, 0.0075, 0.01)


def totals(result):
    protonation, counts, _ = result
    return np.concatenate((protonation, counts.ravel()))


def trajectory(prepared, seed, ph):
    chunks = sample_chunks(prepared, LIMIT, EQ, seed, ph, BATCH, snapshots=True)
    cumulative = np.stack([totals(result) for result in chunks])
    batches = np.diff(cumulative, axis=0, prepend=0) / BATCH
    n = np.arange(1, len(batches) + 1)[:, None]
    # Standard error of the mean across non-overlapping batch means.
    means = cumulative / (BATCH * n)
    ss = np.cumsum(batches**2, axis=0) - n * means**2
    checks = np.arange(FIRST_CHECK, len(batches) + 1, CHECK_INTERVAL)
    sizes = checks[:, None]
    error = np.sqrt(np.maximum(ss[checks - 1], 0) / (sizes * (sizes - 1)))
    worst = error.max(axis=1)
    results = [(LIMIT, means[-1])]
    for target in TARGETS:
        # Check every 5k steps from 50k; require three consecutive passes.
        passed = worst <= target
        hits = np.flatnonzero(passed[:-2] & passed[1:-1] & passed[2:])
        stop = checks[hits[0] + 2] if hits.size else len(batches)
        results.append((stop * BATCH, means[stop - 1]))
    return results


def pkas(curve):
    sites = curve.shape[1]
    values = np.full((sites, MAXNPKHALFS), PKAPLACEHOLDER, dtype=object)
    for i in range(1, len(PH)):
        calcpKhalfs(PH[i], sites, curve[i], curve[i - 1], values, PH[i] - PH[i - 1])
    return values[:, 0].astype(float)


def calibrate(path, workers):
    data = json.loads(path.read_text())
    prepared = prepare_mc(
        data["npossible_states"],
        data["possible_states_g"],
        data["possible_states_occ"],
        data["interactions"],
        data["interactions_look"],
        couple_min=2,
    )
    sites = len(prepared.sizes)

    def reference(job):
        seed, ph = job
        return totals(sample_mc(prepared, 2 * LIMIT, EQ, seed, ph)) / (2 * LIMIT)

    with ThreadPoolExecutor(max_workers=workers) as pool:
        jobs = [(seed, ph) for seed in REFERENCE_SEEDS for ph in PH]
        refs = np.stack(list(pool.map(reference, jobs)))
        ref = refs.reshape(len(REFERENCE_SEEDS), len(PH), -1).mean(axis=0)
        jobs = [(seed, ph) for seed in SEEDS for ph in PH]
        trials = list(pool.map(lambda job: trajectory(prepared, *job), jobs))

    ref_pk = pkas(ref[:, :sites])
    print(f"{path}: {sites} sites, {len(prepared.pair1)} coupled pairs")
    print("target saved% capped% max_prot max_state pKa_p95 pKa_max crossings_changed")
    for i, target in enumerate(("fixed", *TARGETS)):
        steps, probabilities = zip(*(trial[i] for trial in trials))
        curves = np.stack(probabilities).reshape(len(SEEDS), len(PH), -1)
        delta = np.abs(curves - ref)
        pk = np.stack([pkas(curve[:, :sites]) for curve in curves])
        changed = np.count_nonzero(np.isnan(pk) != np.isnan(ref_pk))
        errors = np.abs(pk - ref_pk)
        finite = errors[np.isfinite(errors)]
        p95, maximum = (
            np.percentile(finite, [95, 100]) if finite.size else (np.nan, np.nan)
        )
        print(
            f"{target!s:>6} {100 * (1 - np.mean(steps) / LIMIT):6.1f} "
            f"{100 * np.mean(np.array(steps) == LIMIT):7.1f} "
            f"{delta[:, :, :sites].max():8.5f} {delta[:, :, sites:].max():9.5f} "
            f"{p95:7.5f} {maximum:7.5f} {changed}"
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("energies", nargs="+", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    for path in args.energies:
        calibrate(path, args.workers)
