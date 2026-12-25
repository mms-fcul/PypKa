# cython: language_level=3
# cython: boundscheck=False
# cython: cdivision=True
# cython: wraparound=False

from collections import namedtuple
from libc.math cimport fabs
from libc.stdint cimport uint64_t
import numpy as np

cdef int MAXDELTA
cdef float LN10


LN10        = 2.302585092994
MAXDELTA    = 50
PreparedMC = namedtuple("PreparedMC", "sizes energies occupancy interactions lookup pair1 pair2",
                        module=__name__)


def interaction_rows(const int[::1] signs, double kboltz, double temperature,
                     int sign, const double[:, ::1] charges,
                     const double[:, ::1] potentials):
    """Calculate one site's directed interactions in the original atom order."""
    cdef Py_ssize_t i, j, atom
    cdef double value
    cdef double kt = kboltz * temperature
    if charges.shape[1] != potentials.shape[1] or signs.shape[0] != potentials.shape[0]:
        raise ValueError("Interaction blocks must match atom and target state counts")
    result = np.empty((charges.shape[0], potentials.shape[0]), dtype=np.float64)
    cdef double[:, ::1] rows = result
    with nogil:
        for i in range(charges.shape[0]):
            for j in range(potentials.shape[0]):
                value = 0
                for atom in range(charges.shape[1]):
                    value += charges[i, atom] * potentials[j, atom]
                rows[i, j] = sign * signs[j] * fabs(value * kboltz * temperature) / kt
    return result


cdef inline double next_random(uint64_t *rng) noexcept nogil:
    # POSIX drand48 recurrence, with a private 48-bit state per simulation.
    rng[0] = (rng[0] * <uint64_t>0x5DEECE66D + 0xB) & <uint64_t>0xFFFFFFFFFFFF
    return rng[0] * (1.0 / 281474976710656.0)

cdef void mc_step(int nsites, int[:] cur_states, int[::1] columns, const int[:] npossible_states,
                  const float[:, ::1] interactions, const int[:, ::1] interactions_lookup,
                  float[:, ::1] possible_states_u, int npairs, const int[:] pair1,
                  const int[:] pair2, uint64_t *rng) noexcept nogil:
    cdef int site, site2, state, newstate, site1i, site1newi, \
             state1, state2, site2i, site1, isite1, isite1new, \
             isite2, isite2new, site3, site3i, newstate1, newstate2

    cdef float dU, new_interaction, \
               old_interaction, U1_new, U2_new, U1, U2

    for site in range(nsites):
        state  = cur_states[site]
        newstate = <int>(next_random(rng) * npossible_states[site])
        # A self-proposal costs zero and never consumes an acceptance draw.
        if newstate == state:
            continue

        site1i    = columns[site]
        site1newi = interactions_lookup[site][newstate]

        dU = possible_states_u[site][newstate] - possible_states_u[site][state]

        # Cache only indices, not energy sums: rounding depends on site order.
        for site2 in range(site):
            site2i = columns[site2]
            dU += interactions[site1newi][site2i] - interactions[site1i][site2i]
        for site2 in range(site + 1, nsites):
            site2i = columns[site2]
            dU += interactions[site1newi][site2i] - interactions[site1i][site2i]

        if accept_move(dU, rng):
            cur_states[site] = newstate
            columns[site] = site1newi

    for npair in range(npairs):
        site1 = pair1[npair]
        site2 = pair2[npair]

        state1 = cur_states[site1]
        state2 = cur_states[site2]

        newstate1 = <int>(next_random(rng) * npossible_states[site1])
        newstate2 = <int>(next_random(rng) * npossible_states[site2])
        if newstate1 == state1 and newstate2 == state2:
            continue

        U1     = possible_states_u[site1][state1]
        U2     = possible_states_u[site2][state2]
        U1_new = possible_states_u[site1][newstate1]
        U2_new = possible_states_u[site2][newstate2]

        isite1    = columns[site1]
        isite1new = interactions_lookup[site1][newstate1]
        isite2    = columns[site2]
        isite2new = interactions_lookup[site2][newstate2]

        old_interaction = interactions[isite1][isite2]
        new_interaction = interactions[isite1new][isite2new]

        dU = U1_new - U1 + U2_new - U2 + new_interaction - old_interaction

        for site3 in range(nsites):
            if site3 != site1 and site3 != site2:
                site3i = columns[site3]

                dU += interactions[isite1new][site3i] - interactions[isite1][site3i] \
                    + interactions[isite2new][site3i] - interactions[isite2][site3i]

        if accept_move(dU, rng):
            cur_states[site1] = newstate1
            cur_states[site2] = newstate2
            columns[site1] = isite1new
            columns[site2] = isite2new


cdef int accept_move(float e, uint64_t *rng) noexcept nogil:
    if e > MAXDELTA:
        return 0
    if e <= 0:
        return 1
    if invexp(e) > next_random(rng):
        return 1
    else:
        return 0


cdef void compute_statistics(float t, int nsites, int [:] cur_states,
                             int [:] avgs, const int [:, ::1] possible_states_occ,
                             int [:, ::1] count) noexcept nogil:
    cdef int site, state
    for site in range(nsites):
        state = cur_states[site]
        avgs[site] += possible_states_occ[site][state]
        count[site][state] += 1


cdef void initialize_u(float pH, int nsites, float [:, :]
                       possible_states_u, const int [:] npossible_states,
                       const int [:, :] possible_states_occ,
                       const float [:, :] possible_states_g, int [:] avgs):
    cdef int site, state
    cdef float u
    for site in range(nsites):
        for state in range(npossible_states[site]):
            u = LN10 * pH * possible_states_occ[site][state] + possible_states_g[site][state]
            possible_states_u[site][state] = u
            #print site, state, LN10, pH, possible_states_occ[site][state], possible_states_g[site][state], possible_states_u[site][state]
        avgs[site] = 0


cdef float invexp(float x) noexcept nogil:
    """
    This function is a piecewise rational polynomial approximation of
    exp(-x) in the intervals [0,6], [6,13] and [13,70]. Thus, it may
    give significant (even drastic) errors outside the range [0,70].
    """
    cdef float x2, x3, x4
    if x > 13:
        return 8.194236147130614e-10 - 1.3290994520804703e-11 * x
    else:
        x2 = x * x
        x3 = x2 * x
        if x > 6:
            return (-0.0013245823657199278 + 0.00027464252539452071 * x - 0.000019314947607346905 * x2 + 4.598224667374957e-7 * x3) / (1.0 - 0.5165170691890946 * x + 0.09211442135429947 * x2 - 0.006143102546214945 * x3)
        else:
            x4 = x2 * x2
            return (0.9999965470613797 - 0.3960827416191208 * x + 0.06303500815508939 * x2 - 0.00476617578304489 * x3 + 0.00014392025197088043 * x4) / (1.0 + 0.6038220689877429 * x + 0.16732494517488303 * x2 + 0.026354026827091058 * x3 + 0.00289071552898347 * x4)


cdef select_pairs(int nsites, const int[:] npossible_states,
                  const int[:, ::1] interactions_lookup,
                  const float[:, ::1] interactions, float couple_min):
    cdef int site1, site2, state1, state2, s1, s2
    cdef bint coupled
    pair1 = []
    pair2 = []

    for site1 in range(nsites):
        for site2 in range(site1 + 1, nsites):
            coupled = False
            for state1 in range(npossible_states[site1]):
                s1 = interactions_lookup[site1][state1]
                for state2 in range(npossible_states[site2]):
                    s2 = interactions_lookup[site2][state2]
                    if abs(interactions[s1][s2]) >= LN10 * couple_min:
                        coupled = True
                        break
                if coupled:
                    pair1.append(site1)
                    pair2.append(site2)
                    break
    return np.array(pair1, dtype=np.intc), np.array(pair2, dtype=np.intc)


def prepare_mc(npossible_states, possible_states_g, possible_states_occ,
               interactions, interactions_look, float couple_min):
    """Build invariant inputs once per sweep, including saved-energy replays."""
    sizes = np.array(npossible_states, dtype=np.intc, order="C")
    energies = np.array(possible_states_g, dtype=np.single, order="C")
    occupancy = np.array(possible_states_occ, dtype=np.intc, order="C")
    matrix = np.array(interactions, dtype=np.single, order="C")
    lookup = np.array(interactions_look, dtype=np.intc, order="C")
    if sizes.ndim != 1 or not sizes.size or np.any(sizes <= 0):
        raise ValueError("Each MC site needs at least one state")
    shape = (len(sizes), int(sizes.max()))
    if energies.shape != shape or occupancy.shape != shape or lookup.shape != shape:
        raise ValueError("MC state arrays must match the site count and maximum state count")
    total = int(sizes.sum())
    if matrix.shape != (total, total):
        raise ValueError("MC interaction matrix does not match the state count")
    # Padded lookup entries are negative and must never reach the unchecked kernel.
    active = lookup[np.arange(shape[1]) < sizes[:, None]]
    if np.any(active < 0) or np.any(active >= total):
        raise ValueError("MC interaction lookup contains an invalid state index")
    pair1, pair2 = select_pairs(len(sizes), sizes, lookup, matrix, couple_min)
    prepared = PreparedMC(sizes, energies, occupancy, matrix, lookup, pair1, pair2)
    for array in prepared:
        array.flags.writeable = False
    return prepared


def sample_mc(prepared, int mcsteps, int eqsteps, int seed, float pH):
    """Sample one pH with independent mutable state and the original seed."""
    return next(sample_chunks(prepared, mcsteps, eqsteps, seed, pH, max(1, mcsteps)))


def sample_chunks(prepared, int mcsteps, int eqsteps, int seed, float pH, int chunk,
                  *, bint snapshots=False):
    """Yield None between slices, or independent cumulative snapshots for diagnostics."""
    if chunk <= 0:
        raise ValueError("MC chunk size must be positive")
    cdef const int[:] npossible_states = prepared.sizes
    cdef const float[:, ::1] possible_states_g = prepared.energies
    cdef const int[:, ::1] possible_states_occ = prepared.occupancy
    cdef const float[:, ::1] interactions = prepared.interactions
    cdef const int[:, ::1] interactions_lookup = prepared.lookup
    cdef const int[:] pair1 = prepared.pair1
    cdef const int[:] pair2 = prepared.pair2
    cdef int nsites = npossible_states.shape[0]
    cdef int npairs = pair1.shape[0]
    cdef int i, t, start, stop
    avgs_arr = np.zeros(nsites, dtype='intc')
    cdef int [:] avgs = avgs_arr
    possible_states_u_arr = np.empty_like(prepared.energies)
    cdef float [:, ::1] possible_states_u = possible_states_u_arr
    cur_states_arr = np.zeros(nsites, dtype='intc')
    cdef int [:] cur_states = cur_states_arr
    cdef int[::1] columns = prepared.lookup[:, 0].copy()
    count_arr = np.zeros_like(prepared.occupancy)
    cdef int [:, ::1] count = count_arr

    # srand48 uses the low 32 bits of the seed, including for negative seeds.
    cdef uint64_t rng = ((<uint64_t>seed & <uint64_t>0xFFFFFFFF) << 16) | 0x330E

    initialize_u(pH, nsites, possible_states_u, npossible_states,
                 possible_states_occ, possible_states_g, avgs)

    with nogil:
        for i in range(eqsteps):
            mc_step(nsites, cur_states, columns, npossible_states,
                    interactions, interactions_lookup,
                    possible_states_u, npairs, pair1, pair2, &rng)
    start = 0
    while start < mcsteps:
        stop = start + min(chunk, mcsteps - start)
        with nogil:
            for t in range(start, stop):
                mc_step(nsites, cur_states, columns, npossible_states,
                        interactions, interactions_lookup,
                        possible_states_u, npairs, pair1, pair2, &rng)
                compute_statistics(t, nsites, cur_states, avgs,
                                   possible_states_occ, count)
        start = stop
        if start < mcsteps:
            if snapshots:
                yield avgs_arr.copy(), count_arr.copy(), cur_states_arr.copy()
            else:
                yield None
    yield avgs_arr, count_arr, cur_states_arr


def MCrun(int nsites, npossible_states_aux,
          possible_states_g_aux, possible_states_occ_aux,
          interactions_aux, interactions_lookup_aux,
          int mcsteps_aux, int eqsteps, int seed,
          float couple_min, float pH):
    """Compatibility entry point for callers sampling a single pH."""
    if nsites != len(npossible_states_aux):
        raise ValueError("MC site count does not match the state counts")
    prepared = prepare_mc(npossible_states_aux, possible_states_g_aux,
                          possible_states_occ_aux, interactions_aux,
                          interactions_lookup_aux, couple_min)
    avgs, counts, states = sample_mc(prepared, mcsteps_aux, eqsteps, seed, pH)
    pairs = np.array(list(zip(prepared.pair1.tolist(), prepared.pair2.tolist())))
    return avgs, np.zeros(nsites, dtype=np.single), counts, states, pairs
