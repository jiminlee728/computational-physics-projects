"""Independent solver: Crank-Nicolson time stepping with a second-order finite-difference Laplacian and
homogeneous Dirichlet walls (psi = 0 outside the grid).

(1 + i dt H/2) psi^{n+1} = (1 - i dt H/2) psi^n is unitary for Hermitian H and second order in dt and dx.
"""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu


def hamiltonian(n: int, dx: float, v: np.ndarray, w: np.ndarray | None = None) -> sp.csc_matrix:
    lap = sp.diags([np.ones(n - 1), -2 * np.ones(n), np.ones(n - 1)], [-1, 0, 1], dtype=complex) / dx**2
    vc = v.astype(complex) - 1j * (w if w is not None else 0.0)
    return sp.csc_matrix(-0.5 * lap + sp.diags(vc, 0, dtype=complex))


class CrankNicolson:
    def __init__(self, x: np.ndarray, v: np.ndarray, dt: float, w: np.ndarray | None = None) -> None:
        self.h = hamiltonian(len(x), x[1] - x[0], v, w)
        eye = sp.identity(len(x), dtype=complex, format="csc")
        self.lu = splu(sp.csc_matrix(eye + 0.5j * dt * self.h))
        self.rhs = sp.csc_matrix(eye - 0.5j * dt * self.h)
        self.dt = dt

    def step(self, psi: np.ndarray) -> np.ndarray:
        return self.lu.solve(self.rhs @ psi)

    def evolve(self, psi: np.ndarray, n_steps: int) -> np.ndarray:
        for _ in range(n_steps):
            psi = self.step(psi)
        return psi

    def energy(self, psi: np.ndarray, dx: float) -> float:
        """Discrete energy <psi|H|psi>/<psi|psi>; conserved exactly by CN when H is Hermitian."""
        return float(np.real(np.vdot(psi, self.h @ psi)) / np.real(np.vdot(psi, psi)))
