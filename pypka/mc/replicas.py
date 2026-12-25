"""Between-seed variation for repeated sampling of one saved energy model."""

from collections.abc import Sequence
from dataclasses import asdict
from statistics import mean, stdev

from pypka.config import Config
from pypka.main import _calculation_lock
from pypka.mc.energies import load_energies
from pypka.mc.run_mc import MonteCarlo
from pypka.site_id import SiteID


def _validate_seeds(seeds):
    if not isinstance(seeds, Sequence) or isinstance(seeds, (str, bytes, bytearray)):
        raise ValueError("seeds must be an ordered sequence of integers")
    seeds = tuple(seeds)
    if len(seeds) < 2:
        raise ValueError("At least two seeds are required")
    if any(type(seed) is not int or not -(2**31) <= seed < 2**31 for seed in seeds):
        raise ValueError("Each seed must be a signed 32-bit integer")
    # In the signed 32-bit domain each seed has a unique low 32-bit RNG key.
    if len(set(seeds)) != len(seeds):
        raise ValueError("Replica seeds must be distinct")
    return seeds


def _spread(values):
    values = list(values)
    observed = [v for v in values if v is not None]
    return {
        "values": values,
        "count": len(observed),
        "mean": mean(observed) if observed else None,
        "stdev": stdev(observed) if len(observed) > 1 else None,
    }


def run_replicas(parameters, seeds):
    """Replay saved energies with explicit seeds and return a JSON-ready report.

    Each run contributes equally, even with adaptive stopping. The values in
    every summary follow seed order; missing pKas are excluded from statistics.
    """
    seeds = _validate_seeds(seeds)
    # Resolve relative inputs while no Titration workspace can change cwd.
    with _calculation_lock:
        config = Config(dict(parameters, seed=seeds[0]), sites="all")
        params = config.pypka_params
        if not (params.load_mc_energies or params.load_mc_energies_dict):
            raise ValueError("Replicas require saved MC energies")
        if any(
            (
                params.f_out,
                params.f_prot_out,
                params.f_all_prot_out,
                params.coupled_sites_output,
                params.f_structure_out,
                params.save_pdb,
                params.save_mc_energies,
            )
        ):
            raise ValueError("Replica analysis does not accept output paths")
        load_energies(config)

    parallel = config.parallel_params
    sites = parallel.all_sites
    phs = config.mc_params.pH_values
    runs = []
    pkas = []
    probabilities = []
    protonations = []
    for seed in seeds:
        config.mc_params.seed = seed
        MonteCarlo(sites, config)
        runs.append(
            {
                "seed": seed,
                "mc_diagnostics": [
                    {"ph": ph, **info} for ph, info in parallel.mc_diagnostics.items()
                ],
            }
        )
        pkas.append([site.getpK() for site in sites])
        protonations.append([[s.getSampledProt(ph) for ph in phs] for s in sites])
        probabilities.append([[s.getTautsProb(ph) for ph in phs] for s in sites])

    results = []
    for i, site in enumerate(sites):
        samples = []
        for j, ph in enumerate(phs):
            samples.append(
                {
                    "ph": ph,
                    "sampled_protonation": _spread(
                        float(p[i][j]) for p in protonations
                    ),
                    "tautomer_probabilities": [
                        _spread(float(p[i][j][k]) for p in probabilities)
                        for k in range(parallel.npossible_states[i])
                    ],
                }
            )
        results.append(
            {
                "site_id": asdict(SiteID.from_site(site)),
                "residue_name": site.getName(),
                "pka": _spread(row[i] for row in pkas),
                "samples": samples,
            }
        )
    return {"runs": runs, "sites": results}
