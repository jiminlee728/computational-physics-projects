"""Small public interface for testing the mode sums from outside with arbitrary parameters. The experiments call
the same functions in casimir.py.
Units hbar = c = 1."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import casimir as cs  # noqa: E402

DPS = 30


def regulated_energy_difference(a: float, eps: float, bc: str) -> float:
    return cs.energy_difference(float(a), float(eps), str(bc), "exp", DPS)


def casimir_force(a: float, eps: float, bc: str) -> float:
    return cs.force(float(a), float(eps), str(bc), "exp", DPS)


def em_energy_difference(a: float, eps: float) -> float:
    return cs.em_energy_difference(float(a), float(eps), DPS)


def em_pressure(a: float, eps: float) -> float:
    return cs.em_pressure(float(a), float(eps), DPS)
