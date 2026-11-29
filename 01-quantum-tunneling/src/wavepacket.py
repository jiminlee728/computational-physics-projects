"""Grid, initial states, potentials and observables for the 1D time-dependent Schrodinger equation.

Units: hbar = m = 1. Lengths in units of a reference length l0, energies in hbar^2/(m l0^2), times in m l0^2/hbar.
"""

from __future__ import annotations

import numpy as np


def make_grid(n: int, length: float) -> tuple[np.ndarray, np.ndarray, float]:
    """Uniform periodic, cell-centred grid x_j = (j - n/2 + 1/2) dx and FFT wavenumbers k.

    Cell centring places grid points midway between multiples of dx, so barriers whose edges sit on multiples of
    dx are represented exactly as piecewise-constant cells (sampled barrier = continuum barrier)."""
    dx = length / n
    x = (np.arange(n) - n // 2 + 0.5) * dx
    k = 2 * np.pi * np.fft.fftfreq(n, d=dx)
    return x, k, dx


def gaussian(x: np.ndarray, x0: float, sigma: float, k0: float) -> np.ndarray:
    """psi(x,0) = (2 pi sigma^2)^(-1/4) exp(-(x-x0)^2/(4 sigma^2) + i k0 x); |psi|^2 has standard deviation sigma."""
    return (2 * np.pi * sigma**2) ** -0.25 * np.exp(-((x - x0) ** 2) / (4 * sigma**2) + 1j * k0 * x)


def free_gaussian(x: np.ndarray, x0: float, sigma: float, k0: float, t: float) -> np.ndarray:
    """Exact free evolution of `gaussian` on the infinite line (complex width a = sigma^2 + i t/2)."""
    a = sigma**2 + 0.5j * t
    return ((2 * np.pi) ** -0.25 * np.sqrt(sigma / a)
            * np.exp(-((x - x0 - k0 * t) ** 2) / (4 * a) + 1j * k0 * (x - x0) - 0.5j * k0**2 * t + 1j * k0 * x0))


def rect_barrier(x: np.ndarray, height: float, width: float, center: float = 0.0, edge: float = 0.0) -> np.ndarray:
    """Rectangular barrier; edge > 0 replaces the jumps by tanh ramps of length `edge` (smooth barrier)."""
    if edge <= 0:
        return np.where(np.abs(x - center) <= width / 2, height, 0.0)
    return 0.5 * height * (np.tanh((x - center + width / 2) / edge) - np.tanh((x - center - width / 2) / edge))


def double_barrier(x: np.ndarray, height: float, width: float, separation: float) -> np.ndarray:
    """Two barriers of `width` whose inner edges are at +-separation/2 (well width = separation)."""
    c = separation / 2 + width / 2
    return rect_barrier(x, height, width, -c) + rect_barrier(x, height, width, c)


def double_barrier_edges(height: float, width: float, separation: float) -> tuple[list[float], list[float]]:
    """Interfaces and region heights of the double barrier for the transfer-matrix method."""
    s, w = separation / 2, width
    return [-s - w, -s, s, s + w], [height, 0.0, height]


def absorber(x: np.ndarray, start: float, strength: float) -> np.ndarray:
    """Quadratic complex absorbing potential W(x) >= 0 used as V -> V - i W beyond |x| > start."""
    return strength * np.clip(np.abs(x) - start, 0, None) ** 2


# ------------------------------------------------------------------------------------------- observables
def norm(psi: np.ndarray, dx: float) -> float:
    return float(np.sum(np.abs(psi) ** 2) * dx)


def mean_x(psi: np.ndarray, x: np.ndarray, dx: float) -> float:
    return float(np.sum(x * np.abs(psi) ** 2) * dx / norm(psi, dx))


def derivative(psi: np.ndarray, k: np.ndarray) -> np.ndarray:
    """Spectral derivative d psi/dx on the periodic grid."""
    return np.fft.ifft(1j * k * np.fft.fft(psi))


def current(psi: np.ndarray, k: np.ndarray) -> np.ndarray:
    """Probability current j = (hbar/m) Im(psi* d psi/dx)."""
    return np.imag(np.conj(psi) * derivative(psi, k))


def energy(psi: np.ndarray, k: np.ndarray, v: np.ndarray, dx: float) -> float:
    """<H> = <T> + <V>, kinetic part evaluated in momentum space."""
    pk = np.abs(np.fft.fft(psi)) ** 2
    kinetic = float(np.sum(pk * k**2 / 2) / np.sum(pk)) * norm(psi, dx)
    return (kinetic + float(np.sum(v * np.abs(psi) ** 2) * dx)) / norm(psi, dx)


def momentum_density(psi: np.ndarray, x: np.ndarray, dx: float) -> tuple[np.ndarray, np.ndarray]:
    """|phi(k)|^2 with phi(k) = (2 pi)^(-1/2) int psi(x) e^{-ikx} dx, normalized so that sum |phi|^2 dk = norm."""
    n = len(x)
    k = 2 * np.pi * np.fft.fftfreq(n, d=dx)
    phi = np.fft.fft(psi) * dx / np.sqrt(2 * np.pi) * np.exp(-1j * k * x[0])
    order = np.argsort(k)
    return k[order], np.abs(phi[order]) ** 2
