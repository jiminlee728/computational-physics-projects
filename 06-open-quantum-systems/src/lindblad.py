"""Density-matrix simulator for Markovian open quantum systems (hbar = 1).

Lindblad equation, convention used everywhere in the project:
    d rho/dt = -i [H, rho] + sum_k gamma_k ( L_k rho L_k^dag - 1/2 {L_k^dag L_k, rho} ).

Vectorization is column stacking, vec(A X B) = (B^T kron A) vec(X), so the generator is the d^2 x d^2 matrix
    Lsup = -i (I kron H - H^T kron I) + sum_k gamma_k ( conj(L_k) kron L_k - 1/2 I kron L_k^dag L_k - 1/2 (L_k^dag L_k)^T kron I ).
Basis: |0> = ground, |1> = excited (Fock convention, as qutip.destroy(2)). Z = diag(1, -1) is the usual Pauli
matrix, so <Z> = +1 in the ground state and a bare qubit of frequency w has H = -(w/2) Z.

Time-independent problems are propagated exactly with expm(Lsup t); an RK4 integrator on the matrix equation is
provided for comparison and for time-dependent rates. Nothing here clips eigenvalues or renormalizes states: if a map
is not completely positive, the diagnostics report it.
"""

from __future__ import annotations

import numpy as np
from scipy.linalg import expm

SX = np.array([[0, 1], [1, 0]], complex)
SY = np.array([[0, -1j], [1j, 0]], complex)
SZ = np.array([[1, 0], [0, -1]], complex)
SM = np.array([[0, 1], [0, 0]], complex)  # sigma_- = |0><1|: lowers the excited state |1> to the ground state |0>
I2 = np.eye(2, dtype=complex)
KET0, KET1 = np.array([1, 0], complex), np.array([0, 1], complex)


def dag(a: np.ndarray) -> np.ndarray:
    return a.conj().T


def ket2dm(psi: np.ndarray) -> np.ndarray:
    psi = np.asarray(psi, complex)
    return np.outer(psi, psi.conj())


def vec(rho: np.ndarray) -> np.ndarray:
    return rho.reshape(-1, order="F")


def unvec(v: np.ndarray, d: int) -> np.ndarray:
    return v.reshape(d, d, order="F")


def dissipator(L: np.ndarray, rho: np.ndarray) -> np.ndarray:
    LdL = dag(L) @ L
    return L @ rho @ dag(L) - 0.5 * (LdL @ rho + rho @ LdL)


def rhs(rho: np.ndarray, H: np.ndarray, Ls, rates) -> np.ndarray:
    """Right-hand side of the Lindblad equation as matrices (used by RK4 and as an independent check of Lsup)."""
    out = -1j * (H @ rho - rho @ H)
    for L, g in zip(Ls, rates):
        out = out + g * dissipator(L, rho)
    return out


def liouvillian(H: np.ndarray, Ls, rates) -> np.ndarray:
    d = H.shape[0]
    Id = np.eye(d, dtype=complex)
    S = -1j * (np.kron(Id, H) - np.kron(H.T, Id))
    for L, g in zip(Ls, rates):
        LdL = dag(L) @ L
        S = S + g * (np.kron(L.conj(), L) - 0.5 * np.kron(Id, LdL) - 0.5 * np.kron(LdL.T, Id))
    return S


def evolve(rho0: np.ndarray, H: np.ndarray, Ls, rates, times) -> np.ndarray:
    """Exact propagation for time-independent generators: rho(t) = unvec(expm(Lsup t) vec rho0).
    Uses one expm per time step (times must be equally spaced from times[0]) to avoid repeated large exponentials."""
    d = rho0.shape[0]
    times = np.asarray(times, float)
    S = liouvillian(H, Ls, rates)
    out = np.empty((len(times), d, d), complex)
    v = expm(S * times[0]) @ vec(rho0) if times[0] != 0 else vec(rho0).astype(complex)
    out[0] = unvec(v, d)
    if len(times) > 1:
        dts = np.diff(times)
        if np.allclose(dts, dts[0], rtol=1e-12, atol=0):
            P = expm(S * dts[0])
            for i in range(1, len(times)):
                v = P @ v
                out[i] = unvec(v, d)
        else:
            for i in range(1, len(times)):
                out[i] = unvec(expm(S * times[i]) @ vec(rho0), d)
    return out


def evolve_rk4(rho0: np.ndarray, H, Ls, rates, t_end: float, n_steps: int, rate_fn=None) -> np.ndarray:
    """Classical RK4 on the matrix equation. rate_fn(t) -> rates overrides constant rates (time-local generators)."""
    dt = t_end / n_steps
    rho = rho0.astype(complex)
    out = [rho]
    t = 0.0
    r = (lambda tt: rates) if rate_fn is None else rate_fn
    for _ in range(n_steps):
        k1 = rhs(rho, H, Ls, r(t))
        k2 = rhs(rho + 0.5 * dt * k1, H, Ls, r(t + 0.5 * dt))
        k3 = rhs(rho + 0.5 * dt * k2, H, Ls, r(t + 0.5 * dt))
        k4 = rhs(rho + dt * k3, H, Ls, r(t + dt))
        rho = rho + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        t += dt
        out.append(rho)
    return np.array(out)


def steady_state(H, Ls, rates) -> np.ndarray:
    """Null vector of Lsup (unique steady state assumed), normalized to unit trace."""
    d = H.shape[0]
    w, v = np.linalg.eig(liouvillian(H, Ls, rates))
    rho = unvec(v[:, np.argmin(np.abs(w))], d)
    rho = rho / np.trace(rho)
    return 0.5 * (rho + dag(rho))


# ------------------------------------------------------------------------- state diagnostics
def purity(rho: np.ndarray) -> float:
    return float(np.real(np.trace(rho @ rho)))


def eigvals(rho: np.ndarray) -> np.ndarray:
    return np.linalg.eigvalsh(0.5 * (rho + dag(rho)))


def entropy(rho: np.ndarray) -> float:
    """von Neumann entropy in nats. Eigenvalues below 1e-15 in magnitude contribute 0 (x ln x -> 0); a negative
    eigenvalue beyond round-off raises, because it signals a non-physical state rather than something to hide."""
    lam = eigvals(rho)
    if lam.min() < -1e-10:
        raise ValueError(f"negative eigenvalue {lam.min():.3e}: not a density matrix")
    lam = lam[lam > 1e-15]
    return float(-np.sum(lam * np.log(lam)))


def bloch(rho: np.ndarray) -> np.ndarray:
    return np.real([np.trace(rho @ SX), np.trace(rho @ SY), np.trace(rho @ SZ)])


def hermiticity_error(rho: np.ndarray) -> float:
    return float(np.max(np.abs(rho - dag(rho))))


def partial_trace(rho: np.ndarray, dims: tuple[int, int], keep: int) -> np.ndarray:
    """Partial trace of a bipartite operator on C^dA (x) C^dB; keep = 0 returns rho_A, keep = 1 returns rho_B."""
    dA, dB = dims
    r = rho.reshape(dA, dB, dA, dB)
    return np.einsum("ijkj->ik", r) if keep == 0 else np.einsum("ijil->jl", r)


def concurrence(rho: np.ndarray) -> float:
    """Wootters concurrence of a two-qubit state in the basis |00>, |01>, |10>, |11>."""
    yy = np.kron(SY, SY)
    R = rho @ yy @ rho.conj() @ yy
    lam = np.sqrt(np.clip(np.sort(np.real(np.linalg.eigvals(R)))[::-1], 0, None))
    return float(max(0.0, lam[0] - lam[1] - lam[2] - lam[3]))


def fidelity(rho: np.ndarray, sigma: np.ndarray) -> float:
    from scipy.linalg import sqrtm
    s = sqrtm(rho)
    return float(np.real(np.trace(sqrtm(s @ sigma @ s))) ** 2)


# ------------------------------------------------------------------------- channels
def channel_from_liouvillian(S: np.ndarray, t: float) -> np.ndarray:
    """Superoperator (d^2 x d^2, column stacking) of the map rho(0) -> rho(t)."""
    return expm(S * t)


def choi(E: np.ndarray, d: int) -> np.ndarray:
    """Choi matrix C = sum_ij |i><j| (x) E(|i><j|). The map is completely positive iff C >= 0 and trace preserving iff
    Tr_2 C = I."""
    C = np.zeros((d * d, d * d), complex)
    for i in range(d):
        for j in range(d):
            Eij = np.zeros((d, d), complex)
            Eij[i, j] = 1
            C += np.kron(Eij, unvec(E @ vec(Eij), d))
    return C


def channel_diagnostics(E: np.ndarray, d: int) -> dict:
    C = choi(E, d)
    lam = np.linalg.eigvalsh(0.5 * (C + dag(C)))
    tp = partial_trace(C, (d, d), keep=0)
    return {"choi_min_eig": float(lam.min()), "choi_eigs": lam.tolist(),
            "trace_preservation_error": float(np.max(np.abs(tp - np.eye(d)))),
            "hermiticity_preservation_error": float(np.max(np.abs(C - dag(C))))}


def kraus_from_choi(C: np.ndarray, d: int, tol: float = 1e-12) -> list[np.ndarray]:
    """Kraus operators from the eigen-decomposition of a positive Choi matrix (raises if it is not positive)."""
    lam, v = np.linalg.eigh(0.5 * (C + dag(C)))
    if lam.min() < -tol:
        raise ValueError(f"Choi matrix has eigenvalue {lam.min():.3e}: the map is not completely positive")
    return [np.sqrt(l_) * v[:, k].reshape(d, d).T for k, l_ in enumerate(lam) if l_ > tol]


def apply_kraus(Ks, rho: np.ndarray) -> np.ndarray:
    return sum(K @ rho @ dag(K) for K in Ks)


def amplitude_damping_kraus(p: float) -> list[np.ndarray]:
    """Decay |1> -> |0> with probability p (p = 1 - exp(-gamma t) reproduces the Lindblad evolution with L = sigma_-)."""
    return [np.array([[1, 0], [0, np.sqrt(1 - p)]], complex), np.array([[0, np.sqrt(p)], [0, 0]], complex)]


def phase_damping_kraus(lam: float) -> list[np.ndarray]:
    """Coherences multiplied by (1 - lam); populations unchanged."""
    return [np.sqrt(1 - lam) * I2, np.sqrt(lam) * np.array([[1, 0], [0, 0]], complex),
            np.sqrt(lam) * np.array([[0, 0], [0, 1]], complex)]


# ------------------------------------------------------------------------- operators on two qubits
def on(op: np.ndarray, site: int, n: int = 2) -> np.ndarray:
    mats = [I2] * n
    mats[site] = op
    out = mats[0]
    for m in mats[1:]:
        out = np.kron(out, m)
    return out
