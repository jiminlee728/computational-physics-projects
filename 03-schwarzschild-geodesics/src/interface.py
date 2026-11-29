"""Small public interface to the geodesic code, so it can be tested from outside with arbitrary parameters. The
experiments call the same
functions, so the validated code path is the one that produced the reported results."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import geodesics as g  # noqa: E402


def integrate_geodesic(state0: np.ndarray, M: float, tau_max: float, n_out: int) -> np.ndarray:  # noqa: N803
    lam, ys, _ = g.integrate(np.asarray(state0, float), float(M), float(tau_max), int(n_out))
    return np.column_stack([lam, ys])


def deflection_angle(b: float, M: float) -> float:  # noqa: N803
    return g.deflection(float(b), float(M))


def precession_angle(r_p: float, r_a: float, M: float) -> float:  # noqa: N803
    return g.precession(float(r_p), float(r_a), float(M))
