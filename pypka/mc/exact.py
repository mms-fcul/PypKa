"""Exact equilibrium statistics for small prepared Monte Carlo systems."""

import math
from dataclasses import dataclass
from numbers import Integral

import numpy as np


@dataclass(frozen=True)
class ExactResult:
    """Joint distribution in lexicographic order and padded site marginals."""

    configurations: np.ndarray
    log_weights: np.ndarray
    log_partition: float
    probabilities: np.ndarray
    state_probabilities: np.ndarray
    mean_occupancy: np.ndarray


def exact_mc(prepared, pH, *, max_configurations=100_000):
    """Enumerate a ``prepare_mc`` result at one pH, without sampling.

    ``log_weights`` are unnormalized natural logs. ``state_probabilities``
    matches the shape of ``prepared.energies``, with zeros for padding.
    Raises ValueError before enumeration if the configuration cap is exceeded.
    """
    if (
        isinstance(max_configurations, bool)
        or not isinstance(max_configurations, Integral)
        or max_configurations <= 0
    ):
        raise ValueError("max_configurations must be a positive integer")
    pH = float(pH)
    if not math.isfinite(pH):
        raise ValueError("pH must be finite")

    sizes = tuple(map(int, prepared.sizes))
    count = math.prod(sizes)
    if count > int(max_configurations):
        raise ValueError(
            f"{count} configurations exceed max_configurations={max_configurations}"
        )

    # Mixed-radix digits enumerate the last site fastest.
    configurations = np.empty((count, len(sizes)), dtype=np.intc)
    indices = np.arange(count)
    for i in reversed(range(len(sizes))):
        indices, configurations[:, i] = np.divmod(indices, sizes[i])

    log_weights = np.zeros(count)
    columns: list[np.ndarray] = []
    for i, states in enumerate(configurations.T):
        log_weights -= prepared.energies[i, states]
        log_weights -= math.log(10) * pH * prepared.occupancy[i, states]
        current = prepared.lookup[i, states]
        # Coupled move proposals do not determine which pairs contribute.
        for previous in columns:
            log_weights -= prepared.interactions[previous, current]
        columns.append(current)

    if not np.isfinite(log_weights).all():
        raise ValueError("Non-finite configuration log weight")
    peak = float(log_weights.max())
    probabilities = np.exp(log_weights - peak)
    total = probabilities.sum()
    probabilities /= total

    marginals = np.zeros(prepared.energies.shape)
    for i, states in enumerate(configurations.T):
        marginals[i, : sizes[i]] = np.bincount(states, weights=probabilities)
    return ExactResult(
        configurations=configurations,
        log_weights=log_weights,
        log_partition=peak + math.log(total),
        probabilities=probabilities,
        state_probabilities=marginals,
        mean_occupancy=(marginals * prepared.occupancy).sum(axis=1),
    )
