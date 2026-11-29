"""Independent cross-checks. Imports nothing from src/ and uses different formulations:
the orbit (Binet) equation u'' + u = M/L^2 + 3 M u^2 integrated in phi, and Gauss-Chebyshev quadrature in r."""

import json

import numpy as np
from scipy.integrate import solve_ivp


def binet_sweep(u0, du0, m, el2_inv, stop_u, max_phi=60.0):
    """Integrate u'' = el2_inv * m - u + 3 m u^2 (el2_inv = 1/L^2 for timelike, 0 for null) from (u0, du0)
    until u returns to stop_u from above; returns the swept angle."""
    def ev(_, y):
        return y[0] - stop_u
    ev.terminal, ev.direction = True, -1
    s = solve_ivp(lambda _, y: [y[1], el2_inv * m - y[0] + 3 * m * y[0] ** 2], (0, max_phi), [u0, du0],
                  method="DOP853", rtol=1e-12, atol=1e-14, events=ev)
    return float(s.t_events[0][0])


def precession_chebyshev(rp, ra, m, n=400):
    """dphi = 2 int_{rp}^{ra} L dr / (r^2 sqrt(E^2 - V)) - 2 pi with E^2 - V = (2M/L^2)... written as
    (1/r^2 terms) polynomial in u: E^2 - V = 2M (u - ua)(up - u)(u3 - u) L^2 (derivation.md); Gauss-Chebyshev
    on u in [ua, up] removes the square-root endpoint singularities exactly."""
    up, ua = 1 / rp, 1 / ra
    u3 = 1 / (2 * m) - up - ua
    k = np.arange(1, n + 1)
    x = np.cos((2 * k - 1) * np.pi / (2 * n))                 # nodes on [-1, 1]
    u = 0.5 * (up + ua) + 0.5 * (up - ua) * x
    # int du / sqrt((u-ua)(up-u)) g(u) = pi/n sum g(u_k)
    return float(2 * np.pi / n * np.sum(1 / np.sqrt(2 * m * (u3 - u))) - 2 * np.pi)


def run():
    out = []
    pr = json.load(open("results/experiment_results/precession_study.json"))
    dev = max(abs(r["closed_form"] - precession_chebyshev(r["r_p"], r["r_a"], 1.0)) for r in pr["rows"])
    out.append({"name": "precession_gauss_chebyshev", "category": "analytic_comparison",
                "metric": "max |dphi(project) - dphi(Gauss-Chebyshev quadrature)| [rad]", "measured": dev,
                "threshold": 1e-9, "passed": bool(dev < 1e-9)})
    # Binet equation for a bound orbit: start at apoapsis (u = ua, u' = 0) with 1/L^2 from the turning points
    devs = []
    for r in pr["rows"][:5]:
        rp, ra, m = r["r_p"], r["r_a"], 1.0
        up, ua = 1 / rp, 1 / ra
        # turning points are roots of 2M u^3 - u^2 + 2M u / L^2 + (E^2 - 1)/L^2: sum of roots = 1/(2M)
        # and, from the u-coefficient, ua up + ua u3 + up u3 = 1/L^2
        u3 = 1 / (2 * m) - up - ua
        inv_l2 = ua * up + ua * u3 + up * u3
        def ev(_, y):
            return y[1]
        ev.direction = -1  # u' crosses zero from + to - at periapsis (u maximal)
        s = solve_ivp(lambda _, y: [y[1], inv_l2 * m - y[0] + 3 * m * y[0] ** 2], (0, 40), [ua, 0.0],
                      method="DOP853", rtol=1e-12, atol=1e-14, events=ev)
        phi_peri = s.t_events[0]
        devs.append(abs((phi_peri[1] - phi_peri[0]) - 2 * np.pi - r["closed_form"]))
    out.append({"name": "precession_binet_equation", "category": "analytic_comparison",
                "metric": "max |dphi(Binet integration in phi) - dphi(project)| [rad]", "measured": max(devs),
                "threshold": 1e-8, "passed": bool(max(devs) < 1e-8)})
    de = json.load(open("results/experiment_results/deflection_study.json"))
    devs = []
    for r in de["rows"]:
        b = r["b"]
        if b > 3000:   # the swept angle is pi + 4M/b: relative precision of the integrator limits tiny alpha
            continue
        phi = binet_sweep(0.0, 1 / b, 1.0, 0.0, stop_u=0.0)
        devs.append(abs((phi - np.pi) / r["alpha"] - 1))
    out.append({"name": "deflection_binet_equation", "category": "analytic_comparison",
                "metric": "max |alpha(Binet integration) / alpha(project) - 1|, b <= 3000 M", "measured": max(devs),
                "threshold": 1e-7, "passed": bool(max(devs) < 1e-7)})
    le = json.load(open("results/experiment_results/lensing.json"))
    ro, rs, b = le["r_o"], le["r_s"], le["b_E"]
    # from the observer's radius inward to periapsis and out to the source radius, along the Binet equation
    uo = 1 / ro
    du = np.sqrt(1 / b**2 - uo**2 * (1 - 2 * uo))
    s = solve_ivp(lambda _, y: [y[1], -y[0] + 3 * y[0] ** 2], (0, 10), [uo, du], method="DOP853", rtol=1e-12,
                  atol=1e-16, events=lambda _, y: y[0] - 1 / rs, dense_output=True)
    t_hit = [t for t in s.t_events[0] if t > 1e-6][0]
    out.append({"name": "einstein_ring_binet", "category": "analytic_comparison",
                "metric": "|swept angle from observer to source sphere along b_E - pi|", "measured": abs(t_hit - np.pi),
                "threshold": 1e-8, "passed": bool(abs(t_hit - np.pi) < 1e-8)})
    ho = json.load(open("results/experiment_results/horizon.json"))
    r0 = ho["r0"]
    tau_total = np.pi * np.sqrt(r0**3 / 8)
    out.append({"name": "infall_total_proper_time", "category": "analytic_comparison",
                "metric": "|tau(r0 -> 0) - pi sqrt(r0^3 / 8M)| / tau", "measured": abs(ho["tau_total"] / tau_total - 1),
                "threshold": 1e-12, "passed": bool(abs(ho["tau_total"] / tau_total - 1) < 1e-12)})
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
