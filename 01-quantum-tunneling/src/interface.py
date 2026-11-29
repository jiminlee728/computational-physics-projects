"""Small public interface to the solvers, used for testing them from outside with arbitrary barriers and packets.
The experiments go through the same propagators."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from split_operator import SplitOperator  # noqa: E402


def propagate(psi0: np.ndarray, x: np.ndarray, V: np.ndarray, dt: float, n_steps: int) -> np.ndarray:  # noqa: N803
    """Evolve psi0 for n_steps of size dt with the Strang split-operator method on the periodic grid x."""
    return SplitOperator(np.asarray(x), np.asarray(V, dtype=float), float(dt)).evolve(
        np.asarray(psi0, dtype=complex), int(n_steps))
