"""Two-dimensional square-lattice Ising model H = -J sum_<ij> s_i s_j - h sum_i s_i, J = k_B = 1, periodic
boundaries. Metropolis (random-site single-spin flips, any h) and Wolff cluster updates (h = 0).

Time unit: one sweep. For Metropolis a sweep is N attempted single-spin flips at random sites. For Wolff it is a fixed number of
cluster flips k = max(1, round(N / <C>)), with the mean cluster size <C> measured at the end of equilibration, so
that one sweep flips about N spins on average and autocorrelation times of both algorithms are in comparable units.
"""

from __future__ import annotations

import numpy as np
from numba import njit


@njit(cache=True)
def seed(s: int) -> None:
    np.random.seed(s)


def initial_state(L: int, start: str, rng: np.random.Generator) -> np.ndarray:
    if start == "cold":
        return np.ones((L, L), dtype=np.int8)
    if start == "cold_down":
        return -np.ones((L, L), dtype=np.int8)
    return rng.choice(np.array([-1, 1], dtype=np.int8), size=(L, L))


@njit(cache=True)
def energy(s: np.ndarray, h: float = 0.0) -> float:
    """Total energy (not per spin). Each bond counted once via the right and down neighbours."""
    L = s.shape[0]
    e = 0.0
    m = 0
    for i in range(L):
        for j in range(L):
            e -= s[i, j] * (s[(i + 1) % L, j] + s[i, (j + 1) % L])
            m += s[i, j]
    return e - h * m


@njit(cache=True)
def metropolis_sweep(s: np.ndarray, beta: float, h: float) -> None:
    """One sweep = N single-spin Metropolis steps at randomly chosen sites. Each step satisfies detailed balance with
    respect to exp(-beta H): accept with min(1, exp(-beta dE)), dE = 2 s_i (sum of neighbours + h).

    Sites are chosen at random, not in a fixed (checkerboard) order. With a fixed order, moves with dE <= 0 are
    forced, and the composite sweep is not irreducible: an exact analysis of the 3x3 and 4x4 tori at h = 0 finds
    closed 2-cycles that the main chain never reaches (writeup.md and validation/sweep_ergodicity_analysis.py)."""
    L = s.shape[0]
    for _ in range(L * L):
        i = np.random.randint(L)
        j = np.random.randint(L)
        nb = s[(i + 1) % L, j] + s[(i - 1) % L, j] + s[i, (j + 1) % L] + s[i, (j - 1) % L]
        de = 2.0 * s[i, j] * (nb + h)
        if de <= 0.0 or np.random.random() < np.exp(-beta * de):
            s[i, j] = -s[i, j]


@njit(cache=True)
def wolff_cluster(s: np.ndarray, beta: float, stack: np.ndarray) -> int:
    """Grow and flip one Wolff cluster. A neighbour with the seed's sign is added with p = 1 - exp(-2 beta J); spins
    are flipped as they are added, so a flipped spin can never be added twice. Requires h = 0."""
    L = s.shape[0]
    p_add = 1.0 - np.exp(-2.0 * beta)
    i = np.random.randint(L)
    j = np.random.randint(L)
    s0 = s[i, j]
    s[i, j] = -s0
    stack[0, 0] = i
    stack[0, 1] = j
    top = 1
    size = 1
    while top > 0:
        top -= 1
        a = stack[top, 0]
        b = stack[top, 1]
        for k in range(4):
            if k == 0:
                x, y = (a + 1) % L, b
            elif k == 1:
                x, y = (a - 1) % L, b
            elif k == 2:
                x, y = a, (b + 1) % L
            else:
                x, y = a, (b - 1) % L
            if s[x, y] == s0 and np.random.random() < p_add:
                s[x, y] = -s0
                stack[top, 0] = x
                stack[top, 1] = y
                top += 1
                size += 1
    return size


@njit(cache=True)
def wolff_sweep(s: np.ndarray, beta: float, stack: np.ndarray, k: int) -> int:
    """A fixed number k of cluster flips. Returns the number of spins flipped. k must not depend on the current
    state: stopping once a spin count is reached makes the measurement time state dependent and biases averages
    toward configurations that just produced a large cluster (observed on 4x4 at T = 2.5: e = -1.595 vs exact -1.379)."""
    flipped = 0
    for _ in range(k):
        flipped += wolff_cluster(s, beta, stack)
    return flipped


@njit(cache=True)
def wolff_equilibrate(s: np.ndarray, beta: float, n_sweeps: int) -> None:
    """Equilibration only: in each sweep, flip clusters until N spins have been flipped. The state-dependent stopping
    rule is harmless here because nothing is measured, and it adapts the work to cluster sizes that change as the
    lattice orders (a fixed k from a disordered start is far too large near Tc)."""
    n = s.shape[0] * s.shape[0]
    stack = np.empty((n + 1, 2), dtype=np.int64)
    for _ in range(n_sweeps):
        flipped = 0
        while flipped < n:
            flipped += wolff_cluster(s, beta, stack)


@njit(cache=True)
def mean_cluster_size(s: np.ndarray, beta: float, n_clusters: int) -> float:
    """Average Wolff cluster size over n_clusters flips (also advances the chain)."""
    stack = np.empty((s.shape[0] * s.shape[0] + 1, 2), dtype=np.int64)
    tot = 0
    for _ in range(n_clusters):
        tot += wolff_cluster(s, beta, stack)
    return tot / n_clusters


@njit(cache=True)
def run(s: np.ndarray, beta: float, h: float, algo: int, n_sweeps: int, k: int = 1) -> tuple:
    """algo 0 = Metropolis, 1 = Wolff. Returns per-sweep total energy E, magnetization M (sums, not per spin) and,
    for Wolff, the number of spins flipped in each sweep (k clusters per sweep)."""
    L = s.shape[0]
    stack = np.empty((L * L + 1, 2), dtype=np.int64)
    es = np.empty(n_sweeps)
    ms = np.empty(n_sweeps)
    cl = np.zeros(n_sweeps, dtype=np.int64)
    for t in range(n_sweeps):
        if algo == 0:
            metropolis_sweep(s, beta, h)
        else:
            cl[t] = wolff_sweep(s, beta, stack, k)
        es[t] = energy(s, h)
        ms[t] = s.sum()
    return es, ms, cl


@njit(cache=True)
def run_snapshots(s: np.ndarray, beta: float, algo: int, n_snap: int, every: int, k: int = 1) -> np.ndarray:
    """Configurations every `every` sweeps (h = 0)."""
    L = s.shape[0]
    stack = np.empty((L * L + 1, 2), dtype=np.int64)
    out = np.empty((n_snap, L, L), dtype=np.int8)
    for q in range(n_snap):
        for _ in range(every):
            if algo == 0:
                metropolis_sweep(s, beta, 0.0)
            else:
                wolff_sweep(s, beta, stack, k)
        out[q] = s
    return out


@njit(cache=True)
def state_histogram(s: np.ndarray, beta: float, h: float, algo: int, n_samples: int, every: int, k: int = 1) -> np.ndarray:
    """Visit counts of all 2^N states of a small lattice (N <= 16), one sample every `every` sweeps."""
    L = s.shape[0]
    n = L * L
    stack = np.empty((n + 1, 2), dtype=np.int64)
    counts = np.zeros(2**n, dtype=np.int64)
    for _ in range(n_samples):
        for _ in range(every):
            if algo == 0:
                metropolis_sweep(s, beta, h)
            else:
                wolff_sweep(s, beta, stack, k)
        idx = 0
        for i in range(L):
            for j in range(L):
                idx = 2 * idx + (1 if s[i, j] > 0 else 0)
        counts[idx] += 1
    return counts


def clusters_per_sweep(s: np.ndarray, T: float, n_probe: int = 200) -> int:
    return max(1, round(s.size / mean_cluster_size(s, 1.0 / T, n_probe)))


def prepare(L: int, T: float, algo: str, n_equilibrate: int, seed_: int, h: float = 0.0,
            start: str = "hot") -> tuple[np.ndarray, int, int]:
    """Seed, build the start configuration and equilibrate. Returns (state, algo code, k clusters per sweep)."""
    if algo == "wolff" and h != 0.0:
        raise ValueError("Wolff updates are implemented for h = 0 only")
    rng = np.random.default_rng(seed_)
    seed(int(rng.integers(1, 2**31 - 1)))
    s = initial_state(L, start, rng)
    if algo == "metropolis":
        if n_equilibrate:
            run(s, 1.0 / T, h, 0, n_equilibrate)  # discarded: equilibration sweeps are not used for estimates
        return s, 0, 1
    if n_equilibrate:
        wolff_equilibrate(s, 1.0 / T, n_equilibrate)
    return s, 1, clusters_per_sweep(s, T)


def simulate(L: int, T: float, algo: str, n_equilibrate: int, n_measure: int, seed_: int, h: float = 0.0,
             start: str = "hot") -> dict:
    """Equilibrate, then record one value per sweep. Returns per-spin series and, for Wolff, the number k of
    clusters per sweep (fixed after equilibration) and the spins flipped in each sweep."""
    s, a, k = prepare(L, T, algo, n_equilibrate, seed_, h, start)
    e, m, cl = run(s, 1.0 / T, h, a, n_measure, k)
    n = L * L
    return {"e": e / n, "m": m / n, "flipped": cl, "k": k, "state": s}
