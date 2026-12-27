import os
import sys
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from contextlib import contextmanager, nullcontext
from contextvars import ContextVar
from copy import copy
from functools import partial
from itertools import groupby
from multiprocessing.util import Finalize
from operator import itemgetter
from pathlib import Path
from queue import SimpleQueue
from tempfile import mkdtemp
from typing import Callable

import numpy as np

from pypka.constants import KBOLTZ
from pypka.mc.mc import interaction_rows, prepare_mc, sample_chunks
from pypka.pb_backends import get_backend

# Each DelPhi process installs its own solver job.
_worker: ContextVar[Callable[[int], object]] = ContextVar("worker")


def _initialize_worker(job):
    _worker.set(job)


def _execute(argument):
    return _worker.get()(argument)


@contextmanager
def _single_threaded_workers():
    """Keeps numpy from starting one thread per CPU in every new process."""
    name = "OPENBLAS_NUM_THREADS"
    if name in os.environ:
        yield
        return
    os.environ[name] = "1"
    try:
        yield
    finally:
        os.environ.pop(name, None)


@contextmanager
def _progress(label, total):
    if not label or sys.stderr is None or not sys.stderr.isatty():
        yield None
        return

    from rich.console import Console
    from rich.progress import BarColumn, MofNCompleteColumn, Progress, TimeRemainingColumn

    # Refresh in the parent only, without starting a thread before PB workers fork.
    with Progress(
        "[bold cyan]{task.description}",
        BarColumn(),
        "{task.percentage:>3.0f}%",
        MofNCompleteColumn(),
        TimeRemainingColumn(),
        console=Console(stderr=True),
        auto_refresh=False,
        redirect_stdout=False,
        redirect_stderr=False,
    ) as display:
        task = display.add_task(label, total=total)
        yield partial(display.update, task, advance=1, refresh=True)


def run_jobs(config, job, arguments, label=None, *, processes=False):
    """Use threads for GIL-free kernels and isolated processes for DelPhi."""
    count = len(arguments)
    if label and not config.pypka_params.progress:
        label = None
    workers = min(config.pypka_params.ncpus, count)
    if not workers:
        return []

    if workers == 1:
        results = []
        with _progress(label, count) as advance:
            for argument in arguments:
                results.append(job(argument))
                if advance:
                    advance()
        return results

    if processes:
        executor = ProcessPoolExecutor(
            max_workers=workers,
            mp_context=config.mp_context,
            initializer=_initialize_worker,
            initargs=(job,),
        )
        job = _execute
    else:
        executor = ThreadPoolExecutor(max_workers=workers)
    with _single_threaded_workers() if processes else nullcontext(), executor as pool:
        if not label:
            return list(pool.map(job, arguments))
        pending = {pool.submit(job, arg): i for i, arg in enumerate(arguments)}
        results = [None] * count
        with _progress(label, count) as advance:
            for future in as_completed(pending):
                results[pending[future]] = future.result()
                if advance:
                    advance()
        return results


def create_solver(config, pdb_file):
    return get_backend(config).create_molecule(
        config.pypka_params.f_crg,
        config.pypka_params.f_siz,
        pdb_file,
        "LOG_readFiles",
    )


class _PBJob:
    def __init__(self, tautomers, pdb_content, solver):
        self.tautomers = tautomers
        self.pdb_content = pdb_content
        self.solver = solver

    def __call__(self, argument):
        calculation, indexes = argument
        tautomers = [copy(self.tautomers[i]) for i in indexes]
        for tautomer in tautomers:
            tautomer.batch = tautomers
        config = tautomers[0].molecule.config
        if self.solver is None:
            # DelPhi owns ctypes pointers. Rebuild it once per child, with
            # private filenames for identical residue numbers across chains.
            os.chdir(mkdtemp(prefix="pb-", dir=os.getcwd()))
            pdb_file = "delphi_in_stmod.pdb"
            Path(pdb_file).write_bytes(self.pdb_content)
            self.solver = create_solver(config, pdb_file)
            # The backend may keep data for the next sites until the child exits.
            Finalize(None, get_backend(config).close, exitpriority=0)
        return [getattr(t, calculation)(self.solver) for t in tautomers]


def run_pb(config, tautomers, pdb_content, solver):
    serial = config.pypka_params.ncpus == 1
    job = _PBJob(tautomers, pdb_content, solver if serial else None)
    size = 1
    if config.delphi_params["pb_solver"] == "ngpb_lite":
        # Tautomers of a site share most of the work. Split the sites only if
        # there are too few of them to keep all the CPUs busy.
        size = -(-len(tautomers) // config.pypka_params.ncpus)
    batches = []
    for _, group in groupby(range(len(tautomers)), lambda i: id(tautomers[i].site)):
        site = list(group)
        batches += [site[i:i + size] for i in range(0, len(site), size)]
    # The longest jobs go first, so that all the CPUs finish at about the same time.
    batches.sort(key=len, reverse=True)
    model, whole = "CalcPotentialTautomer", "CalcPotentialTitratingMolecule"
    jobs = [(calculation, batch) for calculation in (whole, model) for batch in batches]
    energies = {}
    try:
        runs = run_jobs(config, job, jobs, "PB jobs", processes=True)
    finally:
        get_backend(config).close()
    for (calculation, batch), results in zip(jobs, runs):
        for i, result in zip(batch, results):
            energies[calculation, i] = result
    return [(*energies[model, i], *energies[whole, i]) for i in range(len(tautomers))]


def _interaction_block(site, states, references, charges):
    """Project all states onto just the atoms contributing to this site's rows."""
    # Match Molecule.getAtomsList order, including for non-contiguous atom IDs.
    molecule = site.molecule
    ids = sorted(site.getAtomNumbersList())
    positions = [molecule.getArrayPosition(i) for i in ids]
    names = [molecule.atoms[i] for i in ids]
    delta_q = np.array(
        [
            [charges[pos] - tau.getCharge(name) for pos, name in zip(positions, names)]
            for tau in site.getOrderedTautomersList()
        ],
        dtype=np.float64,
    )
    delta_phi = np.empty((len(states), len(ids)), dtype=np.float64)
    if positions:
        select = itemgetter(*positions)
        for i, (tau, ref) in enumerate(zip(states, references)):
            delta_phi[i] = select(ref.sitpotM)
            delta_phi[i] -= select(tau.sitpotM)
    delta_q.flags.writeable = False
    delta_phi.flags.writeable = False
    return site.getRefProtState(), delta_q, delta_phi


def _interaction_job(signs, temperature, blocks):
    return [interaction_rows(signs, KBOLTZ, temperature, *block) for block in blocks]


def run_interactions(config, sites):
    """Compute disjoint row blocks with shared, read-only inputs."""
    states = [tau for site in sites for tau in site.getOrderedTautomersList()]
    references = [tau.site.ref_tautomer for tau in states]
    signs = np.array([tau.site.getRefProtState() for tau in states], dtype=np.intc)
    signs.flags.writeable = False
    blocks = [
        _interaction_block(
            site, states, references, config.delphi_params.reference_charges
        )
        for site in sites
    ]
    return _interaction_rows(config, signs, blocks)


def _interaction_rows(config, signs, blocks):
    job = partial(_interaction_job, signs, config.pypka_params.temp)
    # Small kernels cost less than thread dispatch. Batch adjacent sites and
    # budget roughly a million atom products per worker before adding threads.
    products = len(signs) * sum(q.size for _, q, _ in blocks)
    workers = min(config.pypka_params.ncpus, products // 1_000_000)
    if workers < 2:
        return job(blocks)
    size = (len(blocks) + workers - 1) // workers
    batches = [blocks[i:i + size] for i in range(0, len(blocks), size)]
    return [row for batch in run_jobs(config, job, batches) for row in batch]


def _schedule_chains(chains, workers, progress=True):
    """Requeue each unfinished pH only after its previous slice has stopped."""
    label = "MC pH points" if progress else None
    results = [None] * len(chains)
    if workers == 1:
        with _progress(label, len(chains)) as advance:
            for i, chain in enumerate(chains):
                results[i] = next(result for result in chain if result is not None)
                if advance:
                    advance()
        return results
    completed = 0
    done = SimpleQueue()
    with ThreadPoolExecutor(max_workers=workers) as pool, _progress(label, len(chains)) as advance:

        def submit(i):
            future = pool.submit(next, chains[i])
            future.add_done_callback(lambda f: done.put((i, f)))

        for i in range(len(chains)):
            submit(i)
        while completed < len(chains):
            i, future = done.get()
            result = future.result()
            if result is None:
                submit(i)
            else:
                results[i] = result
                completed += 1
                if advance:
                    advance()
    return results


_MC_BATCH = 2500


def _sample_chain(prepared, limit, eqsteps, seed, ph, target, slice_steps):
    """Track batch means online without retaining the trajectory."""
    batch = _MC_BATCH
    totals = 0
    sum_squares = 0
    passes = 0
    next_slice = slice_steps
    chunks = sample_chunks(prepared, limit, eqsteps, seed, ph, batch, snapshots=True)
    for end, result in enumerate(chunks, 1):
        steps = min(end * batch, limit)
        n = steps // batch
        averages, counts, _ = result
        # Keep a partial final batch in the result but not in the MCSE.
        if steps % batch == 0:
            previous = totals
            totals = np.concatenate((averages, counts.ravel()))
            sum_squares += ((totals - previous) / batch) ** 2
        check = target is not None and steps >= 50000 and steps % 5000 == 0
        if n >= 2 and (check or steps == limit):
            ss = sum_squares - n * (totals / (n * batch)) ** 2
        if check:
            passes = passes + 1 if ss.max() <= target**2 * n * (n - 1) else 0
        if passes == 3 or steps == limit:
            break
        if check or steps >= next_slice:
            next_slice += slice_steps
            yield None

    site = state = mcse = None
    if n >= 2:
        index = int(ss.argmax())
        mcse = float(max(0.0, ss[index]) / (n * (n - 1))) ** 0.5
        if index < len(averages):
            site, state = index, "protonation"
        else:
            site, state = divmod(index - len(averages), counts.shape[1])
    status = "fixed" if target is None else "capped"
    yield result, {
        "steps": steps,
        "status": "converged" if passes == 3 else status,
        "reached_cap": steps == limit,
        "max_mcse": mcse,
        "limiting_site_index": site,
        "limiting_state": state,
    }


def run_mc(config, energies):
    params = config.mc_params
    prepared = prepare_mc(**energies, couple_min=params.couple_min)
    workers = config.pypka_params.ncpus
    count = len(params.pH_values)
    args = prepared, params.mcsteps, params.eqsteps, params.seed
    # Only split the last full wave and the uneven tail. Earlier waves can
    # already fill the pool, and short slices cost more to dispatch than save.
    tail = count % workers
    chunk = max(_MC_BATCH, (params.mcsteps + 15) // 16)
    split_at = count
    if params.mc_target is None and count > workers and tail:
        split_at -= workers + tail
    chains = [
        _sample_chain(
            *args, ph, params.mc_target, params.mcsteps if i < split_at else chunk
        )
        for i, ph in enumerate(params.pH_values)
    ]
    progress = getattr(config.pypka_params, "progress", True)
    runs = _schedule_chains(chains, min(workers, count), progress) if count else []
    results = [result for result, _ in runs]
    if hasattr(config, "parallel_params"):
        config.parallel_params.mc_diagnostics = {
            ph: info for ph, (_, info) in zip(params.pH_values, runs)
        }
    return results, zip(prepared.pair1, prepared.pair2)
