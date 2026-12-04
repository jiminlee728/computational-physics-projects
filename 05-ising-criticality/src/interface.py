"""Small public interface for testing the Metropolis sampler from outside, through the project's own code."""

from __future__ import annotations

import ising


def sample(L: int, T: float, n_equilibrate: int, n_measure: int, seed: int) -> dict:
    r = ising.simulate(int(L), float(T), "metropolis", int(n_equilibrate), int(n_measure), int(seed))
    return {"energy": r["e"].tolist(), "magnetization": r["m"].tolist()}


def sample_wolff(L: int, T: float, n_equilibrate: int, n_measure: int, seed: int) -> dict:
    r = ising.simulate(int(L), float(T), "wolff", int(n_equilibrate), int(n_measure), int(seed))
    return {"energy": r["e"].tolist(), "magnetization": r["m"].tolist(), "clusters_per_sweep": r["k"]}
