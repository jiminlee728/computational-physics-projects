"""Small public interface for testing the simulator from outside with arbitrary generators and states."""

from __future__ import annotations

import numpy as np

import lindblad as lb


def evolve(rho0, H, jump_ops, rates, times):
    rho0, H = np.asarray(rho0, complex), np.asarray(H, complex)
    Ls = [np.asarray(L, complex) for L in np.asarray(jump_ops)]
    return lb.evolve(rho0, H, Ls, [float(g) for g in np.asarray(rates).ravel()], np.asarray(times, float))


def concurrence(rho):
    return np.array(lb.concurrence(np.asarray(rho, complex)))
