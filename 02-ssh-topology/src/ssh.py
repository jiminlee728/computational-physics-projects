"""Su-Schrieffer-Heeger chain: Bloch and real-space Hamiltonians, topological invariants, edge states.

Conventions (derivation.md, Section 1): unit cell n holds sites A_n, B_n; intracell hopping v (A_n-B_n), intercell
hopping w (B_n-A_{n+1}); hoppings enter the Hamiltonian with a + sign, H = sum v c+_An c_Bn + w c+_Bn c_An+1 + h.c.
Open chains start with a v bond, so they have 2N sites and end on a B site.
"""

from __future__ import annotations

import numpy as np

# ---------------------------------------------------------------- momentum space


def h_offdiag(k: np.ndarray, v: float, w: float, embed: float = 0.0) -> np.ndarray:
    """h(k) = <A|H(k)|B>. embed = 0: periodic ('basis') gauge h = v + w e^{-ik}, H(k + 2pi) = H(k).
    embed = d: B placed at distance d inside the cell (Bloch phases from site positions): h = e^{ikd}(v + w e^{-ik})."""
    k = np.asarray(k, float)
    return np.exp(1j * k * embed) * (v + w * np.exp(-1j * k))


def bloch_h(k: float, v: float, w: float, embed: float = 0.0) -> np.ndarray:
    h = complex(h_offdiag(np.array(k), v, w, embed))
    return np.array([[0, h], [np.conj(h), 0]])


def bands(k: np.ndarray, v: float, w: float) -> np.ndarray:
    """(len(k), 2): lower, upper band, E = -+|v + w e^{ik}|."""
    e = np.abs(h_offdiag(k, v, w))
    return np.stack([-e, e], axis=1)


def winding_phase(v: float, w: float, nk: int = 2001) -> float:
    """Winding of h(k) = d_x - i d_y around the origin from the accumulated phase of h along k in [-pi, pi].
    Sign convention: nu = +1 for w > v (counted for d(k) = (Re h, -Im h), which circles counter-clockwise)."""
    k = np.linspace(-np.pi, np.pi, nk)
    ph = np.unwrap(np.angle(np.conj(h_offdiag(k, v, w))))
    return float((ph[-1] - ph[0]) / (2 * np.pi))


def winding_integral(v: float, w: float, nk: int = 4096) -> float:
    """nu = (1/2 pi i) oint d ln h*(k), evaluated with the analytic derivative on a periodic grid (spectral)."""
    k = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    h = np.conj(h_offdiag(k, v, w))
    dh = np.conj(-1j * w * np.exp(-1j * k))
    return float(np.real(np.mean(dh / h) / 1j))


def lower_band_states(k: np.ndarray, v: float, w: float, embed: float = 0.0) -> np.ndarray:
    """Normalized lower-band eigenvectors (len(k), 2) in an arbitrary numerical gauge (numpy's eigh)."""
    out = np.empty((len(k), 2), complex)
    for i, kk in enumerate(k):
        _, u = np.linalg.eigh(bloch_h(kk, v, w, embed))
        out[i] = u[:, 0]
    return out


def zak_phase(v: float, w: float, nk: int = 400, embed: float = 0.0, gauge_seed: int | None = None) -> float:
    """Berry phase of the lower band across the Brillouin zone as a discrete Wilson loop,
    gamma = -arg prod_j <u_j|u_{j+1}>, closed with u(k + 2pi) = e^{-i 2pi X} u(k) (X = diag(0, embed)).
    gauge_seed multiplies every u_j by a random phase; the loop is invariant under this."""
    k = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    u = lower_band_states(k, v, w, embed)
    if gauge_seed is not None:
        u *= np.exp(2j * np.pi * np.random.default_rng(gauge_seed).random(nk))[:, None]
    u_end = u[0] * np.array([1.0, np.exp(-2j * np.pi * embed)])
    prod = np.prod([np.vdot(u[j], u[j + 1]) for j in range(nk - 1)]) * np.vdot(u[-1], u_end)
    return float(-np.angle(prod))


# ---------------------------------------------------------------- real space


def open_hamiltonian(n_cells: int, v: float | np.ndarray, w: float | np.ndarray,
                     onsite: np.ndarray | None = None) -> np.ndarray:
    """2N x 2N open chain A_0 B_0 A_1 ... B_{N-1}. v: scalar or N intracell hoppings; w: scalar or N-1 intercell."""
    vv = np.broadcast_to(np.asarray(v, float), (n_cells,))
    ww = np.broadcast_to(np.asarray(w, float), (n_cells - 1,))
    hop = np.empty(2 * n_cells - 1)
    hop[0::2], hop[1::2] = vv, ww
    h = np.diag(hop, 1) + np.diag(hop, -1)
    if onsite is not None:
        h += np.diag(onsite)
    return h


def periodic_hamiltonian(n_cells: int, v: float, w: float) -> np.ndarray:
    h = open_hamiltonian(n_cells, v, w)
    h[0, -1] = h[-1, 0] = w
    return h


def chiral_operator(n_cells: int) -> np.ndarray:
    return np.diag(np.tile([1.0, -1.0], n_cells))


def edge_state_analytic(n_cells: int, v: float, w: float) -> np.ndarray:
    """Left zero mode of the semi-infinite chain truncated to N cells: amplitude (-v/w)^n on A_n, zero on B."""
    psi = np.zeros(2 * n_cells)
    psi[0::2] = (-v / w) ** np.arange(n_cells)
    return psi / np.linalg.norm(psi)


def splitting_prediction(n_cells: int, v: float, w: float) -> float:
    """|E| of the two hybridized edge modes: (w^2 - v^2)/w (v/w)^N (derivation.md, Section 5)."""
    return (w * w - v * v) / w * (v / w) ** n_cells


def real_space_winding(h: np.ndarray, n_cells: int, frac: float = 0.5) -> float:
    """Real-space winding number nu = (1/L') Tr'_B (Q_BA [X, Q_AB]) of an open chain with chiral symmetry
    (Mondragon-Shem et al. 2014), Q = flat-band projector difference, trace over the central fraction of cells.
    Sign chosen so that the clean chain gives +1 for w > v (matches winding_phase)."""
    e, u = np.linalg.eigh(h)
    q = (u * np.sign(e)) @ u.T
    x = np.arange(n_cells, dtype=float)
    q_ab, q_ba = q[0::2, 1::2], q[1::2, 0::2]
    comm = x[:, None] * q_ab - q_ab * x[None, :]
    m = q_ba @ comm
    lo = int(n_cells * (1 - frac) / 2)
    c = np.arange(lo, n_cells - lo)
    return float(np.trace(m[np.ix_(c, c)]) / len(c))


def sublattice_weight(psi: np.ndarray) -> float:
    """Weight on A sites, between 0 and 1."""
    p = np.abs(psi) ** 2
    return float(p[0::2].sum() / p.sum())


def left_edge_state(h: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Left edge state from the two eigenstates closest to E = 0: their A-sublattice projection (the chiral partner
    combination living on A). Works also when the pair is degenerate to machine precision and eigh returns
    arbitrary combinations. Returns (state, the two energies)."""
    e, u = np.linalg.eigh(h)
    i = np.argsort(np.abs(e))[:2]
    pa = u[:, i].copy()
    pa[1::2] = 0
    left = pa @ np.linalg.svd(pa, full_matrices=False)[2][0]
    if left[0] < 0:
        left = -left
    return left / np.linalg.norm(left), e[i]


def localization_length(psi: np.ndarray, skip: int = 2, cells: int | None = None) -> float:
    """xi from a fit of ln|psi_A(n)| = c - n/xi (left edge state, cells skip .. cells)."""
    a = np.abs(psi[0::2])
    n = np.arange(len(a))
    sel = (n >= skip) & (n < (cells or len(a) // 2)) & (a > 1e-250)
    slope = np.polyfit(n[sel], np.log(a[sel]), 1)[0]
    return float(-1 / slope)
