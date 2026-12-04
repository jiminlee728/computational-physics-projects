"""Real-space renormalization by majority-rule block spins (b = 2) and Monte Carlo RG matching.

A 2x2 block gets the sign of its spin sum; a tied block (sum 0, 6 of the 16 block states) gets a random sign. The
blocked configuration is a sample of the renormalized model. Its couplings are not computed; instead, the flow is
measured by matching (Swendsen 1979): a lattice of size L blocked n times and one of size L/2 blocked n - 1 times
have the same final size, and the temperature T' at which the smaller system reproduces the short-range
correlations of the larger one at T defines one RG step T -> T'.
"""

from __future__ import annotations

import numpy as np


def block(s: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    L = s.shape[0]
    tot = s.reshape(L // 2, 2, L // 2, 2).sum(axis=(1, 3)).astype(np.int16)
    out = np.sign(tot).astype(np.int8)
    ties = out == 0
    out[ties] = rng.choice(np.array([-1, 1], dtype=np.int8), size=int(ties.sum()))
    return out


def observables(s: np.ndarray) -> np.ndarray:
    """(nearest-neighbour correlation, next-nearest (diagonal) correlation, |m|, m^2) of one configuration."""
    s = s.astype(np.float64)
    right, down = np.roll(s, -1, 1), np.roll(s, -1, 0)
    nn = 0.5 * float(np.mean(s * right + s * down))
    nnn = 0.5 * float(np.mean(s * np.roll(right, -1, 0) + s * np.roll(right, 1, 0)))
    m = float(s.mean())
    return np.array([nn, nnn, abs(m), m * m])


def level_observables(s: np.ndarray, levels: int, rng: np.random.Generator) -> np.ndarray:
    """Observables at block levels 0..levels; shape (levels + 1, 4)."""
    out = [observables(s)]
    for _ in range(levels):
        s = block(s, rng)
        out.append(observables(s))
    return np.array(out)


def match_temperature(target: float, T_grid: np.ndarray, values: np.ndarray) -> float:
    """T' with values(T') = target, by linear interpolation on a monotonic grid (nan if outside)."""
    order = np.argsort(values)
    v, t = values[order], T_grid[order]
    if not v[0] <= target <= v[-1]:
        return float("nan")
    return float(np.interp(target, v, t))
