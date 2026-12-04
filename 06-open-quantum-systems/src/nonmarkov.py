"""Non-Markovian extension, kept separate from the Lindblad core.

Model: a qubit (frequency w0) coupled resonantly to a bosonic reservoir with Lorentzian spectral density
    J(w) = (gamma0 / 2 pi) lambda^2 / ((w - w0)^2 + lambda^2)
(gamma0: Markovian decay rate, lambda: spectral width = inverse reservoir memory time). With at most one excitation the
reduced dynamics is exact: the excited amplitude obeys c'(t) = -int_0^t f(t - s) c(s) ds, f(tau) = (gamma0 lambda / 2)
e^{-lambda tau}, solved by
    G(t) = e^{-lambda t / 2} [cosh(d t / 2) + (lambda / d) sinh(d t / 2)],  d = sqrt(lambda^2 - 2 gamma0 lambda),
and rho_ee(t) = |G|^2 rho_ee(0), rho_ge(t) = G rho_ge(0) (interaction picture). The same map follows from a time-local
master equation with rate gamma(t) = -2 Re(G'/G), which becomes negative when gamma0 > lambda / 2.

Three independent routes are implemented and compared in the experiments:
  1. the closed form G(t);
  2. a Markovian embedding: qubit + one damped pseudomode (Garraway 1997), H = g (sigma_+ a + sigma_- a^dag),
     g^2 = gamma0 lambda / 2, Lindblad operator a at rate 2 lambda, solved with lindblad.evolve and traced over the mode;
  3. RK4 integration of the time-local master equation with gamma(t).
"""

from __future__ import annotations

import numpy as np

import lindblad as lb


def G(t: np.ndarray, gamma0: float, lam: float) -> np.ndarray:
    """Written with decaying exponentials only, G = (1 + lam/d)/2 e^{-(lam-d)t/2} + (1 - lam/d)/2 e^{-(lam+d)t/2}, which
    equals the cosh/sinh form but does not overflow for lam t >> 1 (the cosh form gives inf * 0 there)."""
    d = np.sqrt(complex(lam**2 - 2 * gamma0 * lam))
    t = np.asarray(t, float)
    if abs(d) < 1e-12:  # critical damping limit
        return np.exp(-lam * t / 2) * (1 + lam * t / 2)
    g = 0.5 * (1 + lam / d) * np.exp(-(lam - d) * t / 2) + 0.5 * (1 - lam / d) * np.exp(-(lam + d) * t / 2)
    return np.real_if_close(g)


def Gdot(t: np.ndarray, gamma0: float, lam: float) -> np.ndarray:
    """Analytic derivative: G' = -(gamma0 lam / d) e^{-lam t/2} sinh(d t/2), in the same overflow-free form."""
    d = np.sqrt(complex(lam**2 - 2 * gamma0 * lam))
    t = np.asarray(t, float)
    g = -gamma0 * lam / d * 0.5 * (np.exp(-(lam - d) * t / 2) - np.exp(-(lam + d) * t / 2))
    return np.real_if_close(g)


def rate(t, gamma0: float, lam: float):
    """gamma(t) = -2 Re(G'/G); diverges where G = 0."""
    return -2 * np.real(Gdot(t, gamma0, lam) / G(t, gamma0, lam))


def exact_map(rho0: np.ndarray, t: np.ndarray, gamma0: float, lam: float) -> np.ndarray:
    """rho(t) for the qubit (basis |0> ground, |1> excited) in the interaction picture."""
    g = G(t, gamma0, lam)
    out = np.empty((len(t), 2, 2), complex)
    pe = np.abs(g) ** 2 * rho0[1, 1]
    out[:, 1, 1] = pe
    out[:, 0, 0] = rho0[0, 0] + rho0[1, 1] - pe  # linear in rho0 (not 1 - pe): the map must act on traceless inputs too
    out[:, 1, 0] = g * rho0[1, 0]
    out[:, 0, 1] = np.conj(g) * rho0[0, 1]
    return out


def pseudomode(rho0: np.ndarray, t: np.ndarray, gamma0: float, lam: float, n_mode: int = 2) -> np.ndarray:
    """Qubit (x) mode with Fock cutoff n_mode, initial mode vacuum; returns the reduced qubit state."""
    g = np.sqrt(gamma0 * lam / 2)
    a = np.diag(np.sqrt(np.arange(1, n_mode)), 1).astype(complex)
    sm = lb.SM
    H = g * (np.kron(lb.dag(sm), a) + np.kron(sm, lb.dag(a)))
    vac = np.zeros((n_mode, n_mode), complex)
    vac[0, 0] = 1
    traj = lb.evolve(np.kron(rho0, vac), H, [np.kron(lb.I2, a)], [2 * lam], t)
    return np.array([lb.partial_trace(r, (2, n_mode), keep=0) for r in traj])


def tcl_rk4(rho0: np.ndarray, t_end: float, n_steps: int, gamma0: float, lam: float) -> np.ndarray:
    """Time-local master equation d rho/dt = gamma(t) D[sigma_-] rho integrated by RK4 (fails across zeros of G,
    where gamma(t) diverges; used only in the weak-coupling regime and before the first zero)."""
    return lb.evolve_rk4(rho0, np.zeros((2, 2), complex), [lb.SM], None, t_end, n_steps,
                         rate_fn=lambda tt: [float(rate(np.array(tt), gamma0, lam))])


def channel(t: float, gamma0: float, lam: float) -> np.ndarray:
    """Superoperator (column stacking) of the exact map Phi(t)."""
    E = np.zeros((4, 4), complex)
    for k in range(4):
        e = np.zeros(4, complex)
        e[k] = 1
        E[:, k] = lb.vec(exact_map(lb.unvec(e, 2), np.array([t]), gamma0, lam)[0])
    return E


def intermediate_map(t: float, s: float, gamma0: float, lam: float) -> np.ndarray:
    """Phi(t, s) = Phi(t) Phi(s)^{-1}. Completely positive for all s < t iff the dynamics is CP-divisible."""
    return channel(t, gamma0, lam) @ np.linalg.inv(channel(s, gamma0, lam))


def trace_distance(r1: np.ndarray, r2: np.ndarray) -> float:
    return float(0.5 * np.sum(np.abs(np.linalg.eigvalsh(r1 - r2))))


def blp_measure(t: np.ndarray, gamma0: float, lam: float) -> dict:
    """Breuer-Laine-Piilo backflow for the pair (|1><1|, |0><0|): D(t) = |G(t)|^2; N = total increase of D."""
    e = np.diag([0, 1]).astype(complex)
    g_ = np.diag([1, 0]).astype(complex)
    D = np.array([trace_distance(a, b) for a, b in zip(exact_map(e, t, gamma0, lam), exact_map(g_, t, gamma0, lam))])
    dD = np.diff(D)
    return {"D": D.tolist(), "N": float(dD[dD > 0].sum()), "increasing_steps": int((dD > 1e-14).sum())}
