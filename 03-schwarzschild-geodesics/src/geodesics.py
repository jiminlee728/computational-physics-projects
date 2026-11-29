"""Schwarzschild geodesics in the equatorial plane, G = c = 1 (derivation.md).

State vector y = (t, r, phi, u^t, u^r, u^phi), u^mu = dx^mu/dlambda (proper time for timelike geodesics, an affine
parameter for null ones). Trajectories are integrated from the geodesic equation written with the Christoffel
symbols of the metric; angles (deflection, precession) are evaluated in closed form with elliptic integrals.
"""

from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import ellipk, ellipkinc

# ---------------------------------------------------------------- metric and Christoffel symbols


def f(r: np.ndarray | float, m: float) -> np.ndarray | float:
    return 1 - 2 * m / r


def christoffel(r: float, m: float) -> dict[tuple[str, str, str], float]:
    """Nonzero Gamma^a_bc in the equatorial plane (theta = pi/2) for ds^2 = -f dt^2 + dr^2/f + r^2 dOmega^2."""
    fr = 1 - 2 * m / r
    return {("t", "t", "r"): m / (r * r * fr),                 # = Gamma^t_rt
            ("r", "t", "t"): m * fr / (r * r),
            ("r", "r", "r"): -m / (r * r * fr),
            ("r", "phi", "phi"): -(r - 2 * m),
            ("phi", "r", "phi"): 1 / r}                       # = Gamma^phi_phir


def geodesic_rhs(_: float, y: np.ndarray, m: float) -> np.ndarray:
    """du^a/dlambda = -Gamma^a_bc u^b u^c (symmetric pairs counted twice)."""
    _t, r, _p, ut, ur, up = y
    g = christoffel(r, m)
    return np.array([ut, ur, up,
                     -2 * g[("t", "t", "r")] * ut * ur,
                     -(g[("r", "t", "t")] * ut * ut + g[("r", "r", "r")] * ur * ur + g[("r", "phi", "phi")] * up * up),
                     -2 * g[("phi", "r", "phi")] * ur * up])


def norm(y: np.ndarray, m: float) -> np.ndarray:
    """g_mu nu u^mu u^nu (-1 for timelike, 0 for null). y: (..., 6)."""
    r, ut, ur, up = y[..., 1], y[..., 3], y[..., 4], y[..., 5]
    fr = 1 - 2 * m / r
    return -fr * ut**2 + ur**2 / fr + r**2 * up**2


def energy(y: np.ndarray, m: float) -> np.ndarray:
    return (1 - 2 * m / y[..., 1]) * y[..., 3]


def ang_mom(y: np.ndarray) -> np.ndarray:
    return y[..., 1] ** 2 * y[..., 5]


def integrate(y0: np.ndarray, m: float, lam_max: float, n_out: int, rtol: float = 1e-12,
              events: list | None = None, method: str = "RK45") -> tuple[np.ndarray, np.ndarray, object]:
    """Adaptive integration (default Dormand-Prince 5(4), dense output); returns (lambda, states (n, 6), result).
    I cross-checked against a separate DOP853 integration, so I use a different scheme here to keep that comparison
    meaningful."""
    lam = np.linspace(0, lam_max, n_out)
    s = solve_ivp(geodesic_rhs, (0, lam_max), np.asarray(y0, float), method=method, rtol=rtol, atol=rtol,
                  t_eval=lam, args=(m,), events=events)
    return s.t, s.y.T, s


def rk4(y0: np.ndarray, m: float, h: float, n: int) -> np.ndarray:
    """Classical fixed-step RK4 (for the convergence study); returns the final state."""
    y = np.asarray(y0, float).copy()
    for _ in range(n):
        k1 = geodesic_rhs(0, y, m)
        k2 = geodesic_rhs(0, y + 0.5 * h * k1, m)
        k3 = geodesic_rhs(0, y + 0.5 * h * k2, m)
        k4 = geodesic_rhs(0, y + h * k3, m)
        y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return y


# ---------------------------------------------------------------- effective potentials and special orbits


def v_eff_timelike(r: np.ndarray, el: float, m: float) -> np.ndarray:
    """(dr/dtau)^2 + V = E^2 with V = (1 - 2M/r)(1 + L^2/r^2)."""
    return (1 - 2 * m / r) * (1 + el**2 / r**2)


def v_eff_null(r: np.ndarray, m: float) -> np.ndarray:
    """(dr/dlambda)^2 / L^2 + W = 1/b^2 with W = (1 - 2M/r)/r^2."""
    return (1 - 2 * m / r) / r**2


def circular_orbit(r: float, m: float) -> np.ndarray:
    """State of the circular timelike orbit of radius r > 3M at t = phi = 0."""
    ut = 1 / np.sqrt(1 - 3 * m / r)
    return np.array([0.0, r, 0.0, ut, 0.0, np.sqrt(m / r**3) * ut])


def circular_el(r: float, m: float) -> tuple[float, float]:
    """(E, L) of the circular orbit: E = (1 - 2M/r)/sqrt(1 - 3M/r), L = sqrt(M r)/sqrt(1 - 3M/r)."""
    return (1 - 2 * m / r) / np.sqrt(1 - 3 * m / r), np.sqrt(m * r) / np.sqrt(1 - 3 * m / r)


def epicyclic_frequency(r: float, m: float) -> float:
    """Radial oscillation frequency of a perturbed circular orbit, per unit proper time:
    omega_r^2 = M (r - 6M) / (r^3 (r - 3M))."""
    return float(np.sqrt(m * (r - 6 * m) / (r**3 * (r - 3 * m))))


def bound_orbit(r_p: float, r_a: float, m: float) -> tuple[float, float]:
    """(E, L) of the bound orbit with turning points r_p < r_a (both roots of E^2 = V(r))."""
    fp, fa = 1 - 2 * m / r_p, 1 - 2 * m / r_a
    l2 = (fa - fp) / (fp / r_p**2 - fa / r_a**2)
    return float(np.sqrt(fp * (1 + l2 / r_p**2))), float(np.sqrt(l2))


def start_at_apoapsis(r_p: float, r_a: float, m: float) -> np.ndarray:
    e, el = bound_orbit(r_p, r_a, m)
    return np.array([0.0, r_a, 0.0, e / (1 - 2 * m / r_a), 0.0, el / r_a**2])


# ---------------------------------------------------------------- closed-form angles (derivation.md, Sections 5-6)


def precession(r_p: float, r_a: float, m: float) -> float:
    """Periapsis advance per radial period: 4 K(k) / sqrt(2M (u3 - u_a)) - 2 pi with u = 1/r,
    u3 = 1/(2M) - u_p - u_a, k^2 = (u_p - u_a)/(u3 - u_a)."""
    up, ua = 1 / r_p, 1 / r_a
    u3 = 1 / (2 * m) - up - ua
    return float(4 * ellipk((up - ua) / (u3 - ua)) / np.sqrt(2 * m * (u3 - ua)) - 2 * np.pi)


def precession_weak_field(r_p: float, r_a: float, m: float) -> float:
    """Leading order 6 pi M / (a (1 - e^2)) = 6 pi M / p with semi-latus rectum p = 2 r_p r_a / (r_p + r_a)."""
    return float(6 * np.pi * m * (r_p + r_a) / (2 * r_p * r_a))


def photon_roots(b: float, m: float) -> tuple[float, float, float]:
    """Roots u1 < 0 < u0 < u2 of 2M u^3 - u^2 + 1/b^2 (u0: inverse distance of closest approach)."""
    c = np.array([2 * m, -1.0, 0.0, 1 / b**2])
    roots = np.sort(np.roots(c).real)
    for i in range(3):  # Newton polish
        x = roots[i]
        for _ in range(30):
            x -= np.polyval(c, x) / np.polyval(np.polyder(c), x)
        roots[i] = x
    return float(roots[0]), float(roots[1]), float(roots[2])


def closest_approach(b: float, m: float) -> float:
    return 1 / photon_roots(b, m)[1]


def phi_integral(b: float, m: float, u_from: float) -> float:
    """int_{u_from}^{u0} du / sqrt(1/b^2 - u^2 + 2M u^3), 0 <= u_from <= u0 (one leg of the ray)."""
    u1, u0, u2 = photon_roots(b, m)
    k2 = (u0 - u1) / (u2 - u1)
    s2 = (u2 - u1) * (u0 - u_from) / ((u0 - u1) * (u2 - u_from))
    return float(2 / np.sqrt(2 * m * (u2 - u1)) * ellipkinc(np.arcsin(np.sqrt(min(s2, 1.0))), k2))


def deflection(b: float, m: float) -> float:
    """Total bending angle of a ray from and to infinity: 2 phi_integral(b, m, 0) - pi."""
    if b <= 3 * np.sqrt(3) * m:
        raise ValueError("b <= b_c: the ray is captured")
    return 2 * phi_integral(b, m, 0.0) - np.pi


def deflection_weak_field(b: float, m: float, order: int = 2) -> float:
    """4M/b + (15 pi/4) M^2/b^2 + (128/3) M^3/b^3 (truncated at `order`)."""
    terms = [4 * m / b, 15 * np.pi / 4 * (m / b) ** 2, 128 / 3 * (m / b) ** 3]
    return float(sum(terms[:order]))


def null_state(r0: float, b: float, m: float, inward: bool = True) -> np.ndarray:
    """Null ray at radius r0 with impact parameter b = L/E, E = 1, moving inward or outward."""
    ut = 1 / (1 - 2 * m / r0)
    up = b / r0**2
    ur2 = 1 - (1 - 2 * m / r0) * b**2 / r0**2
    return np.array([0.0, r0, 0.0, ut, (-1 if inward else 1) * np.sqrt(max(ur2, 0.0)), up])


# ---------------------------------------------------------------- radial infall


def infall_cycloid(r0: float, m: float, eta: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Radial fall from rest at r0: r = r0 (1 + cos eta)/2, tau = sqrt(r0^3/(8M)) (eta + sin eta)."""
    return r0 * (1 + np.cos(eta)) / 2, np.sqrt(r0**3 / (8 * m)) * (eta + np.sin(eta))


def infall_ef_rhs(_: float, y: np.ndarray, m: float, e: float) -> list[float]:
    """Radial infall in ingoing Eddington-Finkelstein coordinates, y = (v, r, dr/dtau), v = t + r + 2M ln|r/2M - 1|.
    d^2r/dtau^2 = -M/r^2 and dv/dtau = (dt/dtau + (dr/dtau)/f) = (E + dr/dtau)/f = 1/(E - dr/dtau) using
    (dr/dtau)^2 = E^2 - f; the last form is regular at the horizon f = 0."""
    _v, r, rd = y
    return [1 / (e - rd), rd, -m / r**2]


def kretschmann(r: np.ndarray, m: float) -> np.ndarray:
    return 48 * m**2 / r**6
