"""Strang split-operator Fourier propagator on a periodic grid (second order in dt).

U(dt) = exp(-i V dt/2) F^-1 exp(-i k^2 dt/2) F exp(-i V dt/2). Each factor is unitary for real V, so the
discrete evolution conserves the norm exactly; a complex absorbing potential V - iW removes outgoing flux.
"""

from __future__ import annotations

from collections.abc import Callable

import numpy as np


class SplitOperator:
    def __init__(self, x: np.ndarray, v: np.ndarray, dt: float, w: np.ndarray | None = None) -> None:
        dx = x[1] - x[0]
        self.k = 2 * np.pi * np.fft.fftfreq(len(x), d=dx)
        self.dt = dt
        vc = v.astype(complex) - 1j * (w if w is not None else 0.0)
        self.half = np.exp(-0.5j * vc * dt)
        self.kin = np.exp(-0.5j * self.k**2 * dt)

    def step(self, psi: np.ndarray) -> np.ndarray:
        return self.half * np.fft.ifft(self.kin * np.fft.fft(self.half * psi))

    def evolve(self, psi: np.ndarray, n_steps: int, every: int = 0,
               observe: Callable[[int, np.ndarray], None] | None = None) -> np.ndarray:
        for n in range(1, n_steps + 1):
            psi = self.step(psi)
            if observe is not None and every and n % every == 0:
                observe(n, psi)
        return psi
