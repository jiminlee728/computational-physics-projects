"""Exact results used for comparison: enumeration of small lattices and Onsager/Yang thermodynamic-limit formulas."""

from __future__ import annotations

import itertools
import math

import numpy as np
from scipy.special import ellipk

TC = 2.0 / math.log(1.0 + math.sqrt(2.0))
KC = 1.0 / TC


def enumerate_states(L: int) -> tuple[np.ndarray, np.ndarray]:
    """Energy (sum over bonds) and magnetization (sum) of all 2^(L*L) configurations, periodic boundaries."""
    s = np.array(list(itertools.product((-1, 1), repeat=L * L)), dtype=np.int8).reshape(-1, L, L)
    e = -(s * np.roll(s, 1, 1) + s * np.roll(s, 1, 2)).sum(axis=(1, 2)).astype(float)
    m = s.sum(axis=(1, 2)).astype(float)
    return e, m


def thermodynamics(e: np.ndarray, m: np.ndarray, n: int, T: float, h: float = 0.0) -> dict:
    """Exact canonical averages from enumerated (E, M). e, m are totals; outputs are per spin."""
    beta = 1.0 / T
    x = -beta * (e - h * m)
    w = np.exp(x - x.max())
    z = w.sum()
    avg = lambda f: float((w * f).sum() / z)  # noqa: E731
    E, E2 = avg(e), avg(e**2)
    am, m2, m4, mm = avg(np.abs(m)), avg(m**2), avg(m**4), avg(m)
    return {"e": E / n, "c": beta**2 * (E2 - E**2) / n, "abs_m": am / n, "m": mm / n, "m2": m2 / n**2,
            "chi": beta * (m2 - mm**2) / n, "chi_abs": beta * (m2 - am**2) / n, "binder": 1 - m4 / (3 * m2**2)}


def state_probabilities(L: int, T: float, h: float = 0.0) -> np.ndarray:
    """Boltzmann probabilities of all states, indexed by reading spins row by row as bits (+1 -> 1)."""
    e, m = enumerate_states(L)
    x = -(e - h * m) / T
    w = np.exp(x - x.max())
    return w / w.sum()


def onsager_energy(T: float) -> float:
    k = 1.0 / T
    kap = 2 * math.sinh(2 * k) / math.cosh(2 * k) ** 2
    if kap**2 >= 1 - 1e-15:  # at T_c the prefactor (2 tanh^2 2K - 1) vanishes while K(1) diverges: the term is 0
        return float(-1 / math.tanh(2 * k))
    return float(-1 / math.tanh(2 * k) * (1 + 2 / math.pi * (2 * math.tanh(2 * k) ** 2 - 1) * ellipk(kap**2)))


def yang_magnetization(T: float) -> float:
    return 0.0 if T >= TC else (1 - math.sinh(2 / T) ** -4) ** 0.125


def correlation_length_exact(T: float) -> float:
    """Exponential correlation length along a lattice axis for T > Tc: 1/xi = 2 (K* - K), tanh K* = exp(-2K)."""
    k = 1.0 / T
    kstar = math.atanh(math.exp(-2 * k))
    return 1.0 / (2.0 * (kstar - k)) if k < KC else float("nan")


EXPONENTS = {"beta": 0.125, "gamma": 1.75, "nu": 1.0, "eta": 0.25, "alpha": 0.0}
