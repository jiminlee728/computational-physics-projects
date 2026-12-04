"""Independent checks (validation role). Imports nothing from src/; reads the recorded results.

1. Optical Bloch equations: the driven, damped qubit written as three real ODEs for (<X>, <Y>, <Z>) and integrated with
   scipy's DOP853. A different formulation (no density matrix, no superoperator) of the same physics.
2. Quantum-jump (Monte Carlo wave-function) unravelling of amplitude damping with drive (Dalibard, Castin and Molmer
   1992): stochastic pure-state trajectories whose average must reproduce the recorded excited population within
   the statistical error. This tests the Lindblad convention itself (jump operator sqrt(gamma) sigma_-).
3. Non-Markovian amplitude G(t) by numerical inverse Laplace transform of G(s) = 1/(s + f(s)), f(s) = (gamma0 lambda/2)/(s + lambda),
   compared with the recorded excited population |G|^2 in both regimes.
"""

import json
import math

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp


def bloch_rhs(_t, r, Om, De, g1, gp):
    # basis |0> ground, |1> excited, Z = diag(1, -1), H = -(De/2) Z + (Om/2) X; L1 = sigma_- (rate g1), L2 = Z (rate gp)
    x, y, z = r
    g2 = g1 / 2 + 2 * gp
    return [-g2 * x + De * y,
            -De * x - g2 * y - Om * z,
            Om * y + g1 * (1 - z)]


def run():
    out = []
    rb = json.load(open("results/experiment_results/rabi.json"))
    t = np.array(rb["t"])
    worst = 0.0
    for c in rb["cases"]:
        sol = solve_ivp(bloch_rhs, (0, t[-1]), [0.0, 0.0, 1.0], t_eval=t, method="DOP853", rtol=1e-12, atol=1e-14,
                        args=(c["Omega"], c["Delta"], c["gamma1"], c["gamma_phi"]))
        pe = (1 - sol.y[2]) / 2
        worst = max(worst, float(np.max(np.abs(pe - np.array(c["p_excited"])))))
    out.append({"name": "optical_bloch_equations", "category": "analytic_comparison",
                "metric": "max |P_e(project) - P_e(optical Bloch ODE, DOP853)| over 6 driven cases",
                "measured": worst, "threshold": 1e-8, "passed": worst < 1e-8})

    # quantum jumps for case with Omega = 2, Delta = 0, gamma1 = 0.2, gamma_phi = 0
    c = next(c for c in rb["cases"] if c["gamma1"] == 0.2 and c["gamma_phi"] == 0.0 and c["Delta"] == 0.0)
    Om, g1 = c["Omega"], c["gamma1"]
    rng = np.random.default_rng(20261204)
    n_traj, dt, T = 4000, 0.002, 10.0
    steps = int(round(T / dt))
    Heff = np.array([[0, Om / 2], [Om / 2, -0.5j * g1]], complex)  # H - (i/2) g1 sigma_+ sigma_-
    from scipy.linalg import expm
    U = expm(-1j * Heff * dt)
    psi = np.tile(np.array([1, 0], complex), (n_traj, 1))
    pops = np.empty((steps + 1, n_traj))
    pops[0] = 0
    for k in range(1, steps + 1):
        p_jump = g1 * dt * np.abs(psi[:, 1]) ** 2
        jump = rng.random(n_traj) < p_jump
        psi = psi @ U.T
        psi[jump] = np.array([1, 0], complex)
        psi /= np.linalg.norm(psi, axis=1)[:, None]
        pops[k] = np.abs(psi[:, 1]) ** 2
    tt = np.arange(steps + 1) * dt
    mean, sem = pops.mean(axis=1), pops.std(axis=1, ddof=1) / math.sqrt(n_traj)
    ref = np.interp(tt, t, c["p_excited"])
    sel = tt > 0.1
    z = np.abs(mean[sel] - ref[sel]) / np.maximum(sem[sel], 1e-4)
    # first-order jump probability per step: O(dt) bias ~ g1 dt, far below the statistical error here
    out.append({"name": "quantum_jump_unravelling", "category": "analytic_comparison",
                "metric": f"max |<P_e>_traj - P_e(project)| / SEM over t in (0.1, 10], {n_traj} trajectories, dt = {dt}",
                "measured": float(z.max()), "threshold": 4.5, "passed": float(z.max()) < 4.5})

    nmk = json.load(open("results/experiment_results/non_markovian.json"))
    mp.mp.dps = 30
    worst = 0.0
    for r in nmk["rows"]:
        g0, lam = r["gamma0"], r["lambda"]
        Gs = lambda s: 1 / (s + (g0 * lam / 2) / (s + lam))  # noqa: E731
        tt = np.array(r["t"])
        for k in range(5, len(tt), 60):
            g = mp.invertlaplace(Gs, tt[k], method="talbot")
            worst = max(worst, abs(float(abs(g) ** 2) - r["p_excited"][k]))
    out.append({"name": "laplace_inversion_non_markovian", "category": "analytic_comparison",
                "metric": "max |P_e(project) - |G(t)|^2 from Talbot inversion of 1/(s + f(s))|, weak and strong coupling",
                "measured": worst, "threshold": 1e-10, "passed": worst < 1e-10})
    return out


if __name__ == "__main__":
    for c in run():
        print(c)
