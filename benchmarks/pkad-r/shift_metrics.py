"""Compare RMSE profiles across experimental pKa shift bands."""

import argparse
import math
import sys
from decimal import Decimal
from pathlib import Path
from statistics import mean

from benchmark import HERE, METHODS, read_rows, subsets, write_rows

BANDS = (("small", 0, 1), ("medium", 1, 2), ("large", 2, math.inf))


def rmse(values):
    return math.sqrt(mean(x * x for x in values))


def profile(tier, subset, rows, method):
    pairs = []
    for r in rows:
        if r[method] == "":
            continue
        measured = Decimal(str(r["experiment"]))
        # Subtract the reported decimal values before classifying exact 1 and 2 shifts.
        shift = float(measured - Decimal(str(r["null"])))
        error = float(Decimal(str(r[method])) - measured)
        if not math.isfinite(shift) or not math.isfinite(error):
            raise ValueError(f"Non-finite value: {r['pkadr_id']}, {method}")
        pairs.append((shift, error))

    result = dict(
        tier=tier, subset=subset, method=method, eligible=len(rows), n=len(pairs)
    )
    result["rmse"] = f"{rmse(e for _, e in pairs):.6f}" if pairs else ""
    model, baseline = [], []
    for name, lo, hi in BANDS:
        band = [(x, e) for x, e in pairs if lo <= abs(x) < hi]
        result[f"{name}_n"] = len(band)
        if not band:
            result[f"{name}_rmse"] = result[f"{name}_null_rmse"] = ""
            continue
        model_rmse = rmse(e for _, e in band)
        null_rmse = rmse(x for x, _ in band)
        result[f"{name}_rmse"] = f"{model_rmse:.6f}"
        result[f"{name}_null_rmse"] = f"{null_rmse:.6f}"
        model.append(model_rmse)
        baseline.append(null_rmse)

    result["mean_bin_rmse"] = result["shift_skill_pct"] = ""
    if len(model) == len(BANDS):
        result["mean_bin_rmse"] = f"{mean(model):.6f}"
        result["shift_skill_pct"] = f"{100 * (1 - mean(model) / mean(baseline)):.6f}"

    result["error_slope"] = result["shift_response"] = ""
    if len({x for x, _ in pairs}) > 1:
        x_mean = mean(x for x, _ in pairs)
        e_mean = mean(e for _, e in pairs)
        cross = math.fsum((x - x_mean) * (e - e_mean) for x, e in pairs)
        slope = cross / math.fsum((x - x_mean) ** 2 for x, _ in pairs)
        result["error_slope"] = f"{slope:.6f}"
        result["shift_response"] = f"{1 + slope:.6f}"
    return result


def summarize_shifts(rows):
    for tier, groups in subsets(rows):
        for name in ("unflagged", "side_chains", "common"):
            for method in METHODS:
                yield profile(tier, name, groups[name], method)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "predictions", type=Path, nargs="?", default=HERE / "predictions.csv"
    )
    args = parser.parse_args()
    scores = list(summarize_shifts(read_rows(args.predictions)))
    if not scores:
        parser.error(f"No benchmark tiers found in {args.predictions}")
    write_rows(sys.stdout, scores)
