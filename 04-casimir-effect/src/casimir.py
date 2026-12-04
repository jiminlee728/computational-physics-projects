"""Vacuum energy of a massless scalar field on an interval, and of the electromagnetic field between ideal plates.

Units: hbar = c = 1 throughout this module; lengths in arbitrary units L, energies in 1/L. SI values are formed in
experiments.py by multiplying with hbar*c.

Every configuration is written in terms of a continuous mode label x: the normal-mode frequencies are
w = c * x evaluated at x = n + theta (n = 0, 1, 2, ...), each with multiplicity m. With this form the continuum
reference, the zeta function and the Euler-Maclaurin formula all use the same function F(x).

    dirichlet  phi(0) = phi(a) = 0          w_n = n pi / a, n >= 1         c = pi/a,  theta = 1,   m = 1
    neumann    phi'(0) = phi'(a) = 0        w_n = n pi / a, n >= 0         c = pi/a,  theta = 0,   m = 1
    mixed      phi(0) = 0, phi'(a) = 0      w_n = (n + 1/2) pi / a         c = pi/a,  theta = 1/2, m = 1
    periodic   phi(0) = phi(a), phi'(0) = phi'(a)   w = 2 pi |n| / a      c = 2pi/a, theta = 1,   m = 2
               (plus one zero mode n = 0, which carries no zero-point energy)
"""

from __future__ import annotations

import math
from collections.abc import Callable

import mpmath as mp
import numpy as np

BCS = ("dirichlet", "neumann", "mixed", "periodic")
REGULATORS = ("exp", "gauss", "sharp")
CHUNK = 1 << 20


def spectrum_params(a: float, bc: str) -> tuple[float, float, int]:
    """(c, theta, multiplicity) such that w = c (n + theta), n = 0, 1, 2, ..."""
    if bc in ("dirichlet", "neumann"):  # the Neumann zero mode has w = 0 and no zero-point energy
        return math.pi / a, 1.0, 1
    if bc == "mixed":
        return math.pi / a, 0.5, 1
    if bc == "periodic":
        return 2 * math.pi / a, 1.0, 2
    raise ValueError(f"unknown boundary condition {bc!r}")


def mode_frequencies(a: float, n_modes: int, bc: str) -> np.ndarray:
    """The lowest n_modes distinct nonzero frequencies (periodic modes are doubly degenerate)."""
    c, theta, _ = spectrum_params(a, bc)
    return c * (np.arange(n_modes) + theta)


def mode_shape(x: np.ndarray, a: float, n: int, bc: str) -> np.ndarray:
    """Real normal mode u_n(x), normalized to int_0^a u_n^2 dx = 1 (n counts from 0 as in mode_frequencies)."""
    c, theta, _ = spectrum_params(a, bc)
    k = c * (n + theta)
    if bc == "dirichlet":
        return np.sqrt(2 / a) * np.sin(k * x)
    if bc == "neumann":  # n = 0 here is the first nonzero mode cos(pi x / a)
        return np.sqrt(2 / a) * np.cos(k * x)
    if bc == "mixed":
        return np.sqrt(2 / a) * np.sin(k * x)
    return np.sqrt(2 / a) * np.cos(k * x)  # periodic: one member of the (cos, sin) pair


def counting_function(omega: np.ndarray, a: float, bc: str) -> np.ndarray:
    """N(w): number of nonzero modes with frequency <= w (with multiplicity)."""
    c, theta, m = spectrum_params(a, bc)
    return m * np.maximum(0, np.floor(omega / c - theta + 1e-12) + 1)


# ------------------------------------------------------------------------------------------------ regulators
def regulator(name: str, lib: object = np) -> tuple[Callable, Callable | None]:
    """g(u) with g(0) = 1 and its derivative g'(u); u = eps * w."""
    if name == "exp":
        return (lambda u: lib.exp(-u)), (lambda u: -lib.exp(-u))
    if name == "gauss":
        return (lambda u: lib.exp(-u * u)), (lambda u: -2 * u * lib.exp(-u * u))
    if name == "sharp":
        return (lambda u: (u <= 1) * 1.0 if lib is np else (1 if u <= 1 else 0)), None
    raise ValueError(f"unknown regulator {name!r}")


def _n_terms(c: float, theta: float, eps: float, reg: str, digits: int) -> int:
    """Terms needed until g(eps w) is below 10^-(digits + 5) relative to the largest term."""
    if reg == "sharp":
        return max(0, math.floor(1 / (eps * c) - theta) + 1)
    u = (digits + 5) * math.log(10) + 12  # exp(-u) * u is negligible
    if reg == "gauss":
        u = math.sqrt(u)
    return int(math.ceil(u / (eps * c))) + 2


def _continuum_integral(reg: str, dps: int | None) -> float | mp.mpf:
    """J_g = int_0^inf (1/2) u g(u) du, evaluated by quadrature (not inserted by hand)."""
    if dps is None:
        from scipy.integrate import quad

        g, _ = regulator(reg)
        upper = 1.0 if reg == "sharp" else np.inf
        return quad(lambda u: 0.5 * u * float(g(u)), 0, upper, epsabs=0, epsrel=1e-13, limit=200)[0]
    with mp.workdps(dps):
        g, _ = regulator(reg, mp)
        upper = 1 if reg == "sharp" else mp.inf
        return mp.quad(lambda u: u * g(u) / 2, [0, upper])


# ------------------------------------------------------------------------------------------- 1+1 scalar field
def truncated_energy(a: float, n_modes: int, bc: str) -> float:
    """Unregularized E_N = (1/2) sum of the lowest n_modes frequencies. Grows like N^2: no limit exists."""
    _, _, m = spectrum_params(a, bc)
    return float(0.5 * m * np.sum(mode_frequencies(a, n_modes, bc)))


def mode_sum(a: float, eps: float, bc: str, reg: str = "exp", dps: int | None = None,
             n_max: int | None = None) -> float | mp.mpf:
    """Regulated zero-point energy E(a, eps) = (1/2) sum_n m w_n g(eps w_n), summed term by term.

    dps=None: float64 (NumPy pairwise summation in chunks). dps=int: mpmath with that many digits (mp.fsum).
    n_max truncates the sum (used to study how many modes must be included)."""
    c, theta, m = spectrum_params(a, bc)
    digits = 16 if dps is None else dps
    n = _n_terms(c, theta, eps, reg, digits) if n_max is None else n_max
    if dps is None:
        g, _ = regulator(reg)
        total = 0.0
        for start in range(0, n, CHUNK):
            w = c * (np.arange(start, min(start + CHUNK, n), dtype=float) + theta)
            total += float(np.sum(0.5 * w * g(eps * w)))
        return m * total
    with mp.workdps(dps):
        g, _ = regulator(reg, mp)
        cm, th, em = mp.pi / mp.mpf(a) * (2 if bc == "periodic" else 1), mp.mpf(theta), mp.mpf(eps)
        return m * mp.fsum(0.5 * cm * (k + th) * g(em * cm * (k + th)) for k in range(n))


def reference_energy(a: float, eps: float, bc: str, reg: str = "exp", dps: int | None = None) -> float | mp.mpf:
    """Continuum energy of the same length of free space with the SAME regulator:
    E_ref = (a/pi) int_0^inf dk (1/2) k g(eps k) = (a/pi) J_g / eps^2  (mode density a/pi for every bc here)."""
    c, _, m = spectrum_params(a, bc)
    j = _continuum_integral(reg, dps)
    if dps is None:
        return m / c * j / eps**2
    with mp.workdps(dps):
        cm = mp.pi / mp.mpf(a) * (2 if bc == "periodic" else 1)
        return m / cm * j / mp.mpf(eps) ** 2


def energy_difference(a: float, eps: float, bc: str = "dirichlet", reg: str = "exp", dps: int | None = None,
                      n_max: int | None = None) -> float:
    """Delta E(a, eps) = E(a, eps) - E_ref(a, eps). The reference must use the same regulator."""
    if dps is None:
        return mode_sum(a, eps, bc, reg, None, n_max) - reference_energy(a, eps, bc, reg, None)
    with mp.workdps(dps):
        return float(mode_sum(a, eps, bc, reg, dps, n_max) - reference_energy(a, eps, bc, reg, dps))


def force(a: float, eps: float, bc: str = "dirichlet", reg: str = "exp", dps: int | None = None) -> float:
    """F = -d(Delta E)/da at fixed eps, differentiated mode by mode (w_n = c_n / a, so dw/da = -w/a):
        F = (1/a) [ sum (1/2) m w (g(eps w) + eps w g'(eps w)) + E_ref ].
    The E_ref/a term is the pressure of the continuum outside the interval (piston picture); it cancels the
    divergent part of the inside sum, which is -E_ref + O(1)."""
    c, theta, m = spectrum_params(a, bc)
    if reg == "sharp":
        raise ValueError("the sharp cutoff has no derivative; use force_fd")
    n = _n_terms(c, theta, eps, reg, 16 if dps is None else dps)
    if dps is None:
        g, dg = regulator(reg)
        total = 0.0
        for start in range(0, n, CHUNK):
            w = c * (np.arange(start, min(start + CHUNK, n), dtype=float) + theta)
            total += float(np.sum(0.5 * w * (g(eps * w) + eps * w * dg(eps * w))))
        return (m * total + reference_energy(a, eps, bc, reg)) / a
    with mp.workdps(dps):
        g, dg = regulator(reg, mp)
        cm, th, em = mp.pi / mp.mpf(a) * (2 if bc == "periodic" else 1), mp.mpf(theta), mp.mpf(eps)
        s = mp.fsum(0.5 * w * (g(em * w) + em * w * dg(em * w)) for w in (cm * (k + th) for k in range(n)))
        return float((m * s + reference_energy(a, eps, bc, reg, dps)) / mp.mpf(a))


def force_fd(a: float, eps: float, bc: str = "dirichlet", reg: str = "exp", dps: int | None = 40,
             h: float = 1e-4) -> float:
    """Central finite difference of Delta E at fixed eps, fourth order in h (independent of `force`)."""
    e = [energy_difference(a + k * h * a, eps, bc, reg, dps) for k in (-2, -1, 1, 2)]
    return -(e[0] - 8 * e[1] + 8 * e[2] - e[3]) / (12 * h * a)


def richardson(eps: float, f: Callable[[float], float], levels: int = 3) -> tuple[float, list[float]]:
    """Extrapolate f(eps) = f0 + c2 eps^2 + c4 eps^4 + ... to eps -> 0 from eps, eps/2, eps/4, ...
    Valid only for regulators whose expansion is even in eps (exp, gauss); not for the sharp cutoff."""
    vals = [f(eps / 2**k) for k in range(levels)]
    table = [vals]
    for j in range(1, levels):
        prev = table[-1]
        r = 4**j
        table.append([(r * prev[i + 1] - prev[i]) / (r - 1) for i in range(len(prev) - 1)])
    return table[-1][0], vals


def zeta_energy(a: float, bc: str, dps: int = 30) -> float:
    """Analytic continuation: (1/2) m c sum_{n>=0} (n + theta) -> (1/2) m c zeta(-1, theta) (Hurwitz zeta).
    This assigns a value to a divergent series; it is not the sum of a convergent series."""
    c, theta, m = spectrum_params(a, bc)
    with mp.workdps(dps):
        return float(0.5 * m * c * mp.zeta(-1, theta))


def euler_maclaurin(a: float, eps: float, bc: str = "dirichlet", reg: str = "exp", order: int = 3,
                    dps: int = 40) -> dict:
    """sum_{n>=0} F(n + theta) - int_0^inf F(x) dx = -sum_{k>=1} B_k(theta)/k! F^(k-1)(0),
    F(x) = (1/2) m c x g(eps c x). Derivatives at 0 by mpmath numerical differentiation.
    Returns each term so that the regulator dependence of every order can be inspected."""
    c, theta, m = spectrum_params(a, bc)
    if bc in ("dirichlet", "neumann", "periodic"):
        theta = 0.0  # the n = 0 term of F(n) vanishes, so starting at n = 0 or n = 1 is the same sum
    with mp.workdps(dps):
        g, _ = regulator(reg, mp)
        cm, em = mp.mpf(c), mp.mpf(eps)
        fx = lambda x: m * cm * x * g(em * cm * x) / 2  # noqa: E731
        terms = []
        for k in range(1, 2 * order + 1):
            b = mp.bernpoly(k, theta)
            if b == 0:
                continue
            terms.append({"k": k, "value": float(-b / mp.factorial(k) * mp.diff(fx, 0, k - 1))})
    return {"terms": terms, "total": float(sum(t["value"] for t in terms))}


# ------------------------------------------------------------------------- electromagnetic field, ideal plates
def em_inner(kappa: float, eps: float) -> float:
    """I(kappa) = int_kappa^inf w^2 exp(-eps w) dw (elementary; equals 2 pi int d^2k/(2pi)^2 ... see derivation)."""
    return math.exp(-eps * kappa) * (kappa**2 / eps + 2 * kappa / eps**2 + 2 / eps**3)


def _em_terms(a: float, eps: float, dps: int | None) -> tuple:
    if dps is None:
        n = _n_terms(math.pi / a, 0, eps, "exp", 16)
        k = math.pi / a * np.arange(n, dtype=float)
        return np, k, np.exp(-eps * k)
    n = _n_terms(math.pi / a, 0, eps, "exp", dps)
    return mp, n, None


def em_energy_difference(a: float, eps: float, dps: int | None = 40) -> float:
    """Energy per unit plate area between ideal conducting plates, minus free space, exponential regulator:
        E/A = sum'_{n>=0} (1/2pi) I(n pi / a)       (TE + TM: two polarizations for n >= 1, TM only for n = 0)
        E_ref/A = (a/pi) int_0^inf dkappa (1/2pi) I(kappa)   (two polarizations, continuum in k_z)
    sum' weighs n = 0 by 1/2 relative to n >= 1, which is the single TM mode."""
    if dps is None:
        _, k, e = _em_terms(a, eps, None)
        f = e * (k**2 / eps + 2 * k / eps**2 + 2 / eps**3) / (2 * np.pi)
        from scipy.integrate import quad

        ref = a / np.pi * quad(lambda x: em_inner(x, eps) / (2 * np.pi), 0, np.inf, epsabs=0, epsrel=1e-13,
                               limit=400)[0]
        return float(np.sum(f) - 0.5 * f[0] - ref)
    with mp.workdps(dps):
        _, n, _ = _em_terms(a, eps, dps)
        am, em = mp.mpf(a), mp.mpf(eps)
        inner = lambda kap: mp.exp(-em * kap) * (kap**2 / em + 2 * kap / em**2 + 2 / em**3) / (2 * mp.pi)  # noqa: E731
        s = mp.fsum(inner(mp.pi * j / am) for j in range(n)) - inner(0) / 2
        ref = am / mp.pi * mp.quad(inner, [0, mp.inf])
        return float(s - ref)


def em_pressure(a: float, eps: float, dps: int | None = 40) -> float:
    """P = -d(E/A)/da at fixed eps, mode by mode: dI/dkappa = -kappa^2 exp(-eps kappa), dkappa_n/da = -kappa_n/a,
        P = -(1/a) [ (1/2pi) sum' kappa_n^3 exp(-eps kappa_n) - E_ref/A ]."""
    if dps is None:
        _, k, e = _em_terms(a, eps, None)
        s = float(np.sum(k**3 * e)) / (2 * np.pi)  # n = 0 term is zero
        from scipy.integrate import quad

        ref = a / np.pi * quad(lambda x: em_inner(x, eps) / (2 * np.pi), 0, np.inf, epsabs=0, epsrel=1e-13,
                               limit=400)[0]
        return -(s - ref) / a
    with mp.workdps(dps):
        _, n, _ = _em_terms(a, eps, dps)
        am, em = mp.mpf(a), mp.mpf(eps)
        s = mp.fsum((mp.pi * j / am) ** 3 * mp.exp(-em * mp.pi * j / am) for j in range(n)) / (2 * mp.pi)
        inner = lambda kap: mp.exp(-em * kap) * (kap**2 / em + 2 * kap / em**2 + 2 / em**3) / (2 * mp.pi)  # noqa: E731
        ref = am / mp.pi * mp.quad(inner, [0, mp.inf])
        return float(-(s - ref) / am)
