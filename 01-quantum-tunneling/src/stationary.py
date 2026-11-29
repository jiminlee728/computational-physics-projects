"""Stationary scattering: analytic rectangular-barrier transmission, the transfer-matrix method for
piecewise-constant potentials, and the bandwidth average that predicts wavepacket transmission."""

from __future__ import annotations

import numpy as np


def transmission_rect(energy: np.ndarray | float, height: float, width: float) -> np.ndarray:
    """|t|^2 for a rectangular barrier (hbar = m = 1), valid for E < V0, E = V0 and E > V0."""
    e = np.atleast_1d(np.asarray(energy, dtype=float))
    out = np.empty_like(e)
    below, above, equal = e < height - 1e-12, e > height + 1e-12, np.abs(e - height) <= 1e-12
    kap = np.sqrt(2 * (height - e[below]))
    out[below] = 1 / (1 + height**2 * np.sinh(kap * width) ** 2 / (4 * e[below] * (height - e[below])))
    kp = np.sqrt(2 * (e[above] - height))
    out[above] = 1 / (1 + height**2 * np.sin(kp * width) ** 2 / (4 * e[above] * (e[above] - height)))
    out[equal] = 1 / (1 + height * width**2 / 2)
    return out


def transmission_tmm(energy: np.ndarray | float, edges: list[float], heights: list[float]) -> np.ndarray:
    """|t|^2 for V = heights[j] on (edges[j], edges[j+1]) and V = 0 outside, by matching psi and psi' at each
    interface. In region j, psi = A_j e^{i k_j x} + B_j e^{-i k_j x}, k_j = sqrt(2(E - V_j)) (complex below V_j).
    Writing D_j(x) = [[e^{ik_j x}, e^{-ik_j x}], [ik_j e^{ik_j x}, -ik_j e^{-ik_j x}]], continuity gives
    (A_j, B_j) = D_j(x)^{-1} D_{j+1}(x) (A_{j+1}, B_{j+1}). With the outgoing solution (t, 0) on the right and
    (1, r) on the left, t = 1/M_11 and T = |t|^2 because the asymptotic regions have equal potential."""
    e = np.atleast_1d(np.asarray(energy, dtype=float))
    v = np.array([0.0, *heights, 0.0])
    out = np.empty_like(e)

    def d(kj: complex, xb: float) -> np.ndarray:
        if kj == 0:  # E = V_j: the general solution is A + B x
            return np.array([[1.0, xb], [0.0, 1.0]], dtype=complex)
        return np.array([[np.exp(1j * kj * xb), np.exp(-1j * kj * xb)],
                         [1j * kj * np.exp(1j * kj * xb), -1j * kj * np.exp(-1j * kj * xb)]])

    for i, en in enumerate(e):
        kk = np.sqrt(2 * (en - v) + 0j)
        kk[np.abs(en - v) < 1e-14] = 0
        m = np.eye(2, dtype=complex)
        for j, xb in enumerate(edges):
            m = m @ np.linalg.solve(d(kk[j], xb), d(kk[j + 1], xb))
        out[i] = 1 / abs(m[0, 0]) ** 2
    return out


def sampled_edges(x: np.ndarray, v: np.ndarray) -> tuple[list[float], list[float]]:
    """Piecewise-constant representation of a potential sampled on the grid (cells centered on grid points)."""
    dx = x[1] - x[0]
    nz = np.nonzero(np.abs(v) > 0)[0]
    lo, hi = nz.min(), nz.max()
    edges = [float(x[lo] - dx / 2)] + [float(x[j] + dx / 2) for j in range(lo, hi + 1)]
    return edges, [float(v[j]) for j in range(lo, hi + 1)]


def packet_average(k0: float, sigma: float, t_of_e, n_sigma: float = 8.0, nk: int = 4001) -> float:
    """Asymptotic transmission of the Gaussian packet: P_T = int |phi(k)|^2 T(k^2/2) dk with
    |phi(k)|^2 Gaussian of mean k0 and standard deviation sigma_k = 1/(2 sigma)."""
    sk = 1 / (2 * sigma)
    k = np.linspace(max(k0 - n_sigma * sk, 1e-6), k0 + n_sigma * sk, nk)
    wgt = np.exp(-((k - k0) ** 2) / (2 * sk**2))
    return float(np.trapezoid(wgt * t_of_e(k**2 / 2), k) / np.trapezoid(wgt, k))


def resonances(e: np.ndarray, t: np.ndarray, threshold: float = 0.5) -> list[dict[str, float]]:
    """Local maxima of T(E) above `threshold`, with full width at half maximum from linear interpolation."""
    out = []
    peaks = np.nonzero((t[1:-1] > t[:-2]) & (t[1:-1] >= t[2:]) & (t[1:-1] > threshold))[0] + 1
    for p in peaks:
        half = t[p] / 2
        lo = p
        while lo > 0 and t[lo] > half:
            lo -= 1
        hi = p
        while hi < len(t) - 1 and t[hi] > half:
            hi += 1
        el = np.interp(half, [t[lo], t[lo + 1]], [e[lo], e[lo + 1]])
        eh = np.interp(half, [t[hi], t[hi - 1]], [e[hi], e[hi - 1]])
        out.append({"energy": float(e[p]), "peak": float(t[p]), "fwhm": float(eh - el)})
    return out
