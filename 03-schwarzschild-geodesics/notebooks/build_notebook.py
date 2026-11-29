"""Builds notebooks/main.ipynb. Run it from the project root, then execute the notebook."""

from pathlib import Path

import nbformat
from nbformat.v4 import new_code_cell as code
from nbformat.v4 import new_markdown_cell as md

cells = [
md("""# Geodesics and lensing in Schwarzschild spacetime

Notebook for Project 03. Theory and derivations: `theory.md`, `derivation.md`. Cells marked **live**
recompute from scratch (seconds); cells marked **stored** load results of the full run (src/run_all.py).
Units $G = c = M = 1$."""),
code("""import json, sys
import numpy as np
import matplotlib.pyplot as plt
sys.path.insert(0, "src")
from geodesics import (integrate, circular_orbit, circular_el, epicyclic_frequency, start_at_apoapsis, bound_orbit,
                       precession, precession_weak_field, deflection, deflection_weak_field, null_state, norm, energy,
                       ang_mom, v_eff_timelike, v_eff_null, closest_approach, infall_cycloid)
plt.rcParams.update({"figure.dpi": 110, "font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
metrics = json.load(open("results/metrics.json"))
print("stored run:", metrics["total_runtime_s"], "s")"""),

md("""## 1. Effective potentials (live)

$\\dot r^2 + V(r) = E^2$ with $V = (1 - 2M/r)(1 + L^2/r^2)$. Circular orbits sit at extrema of $V$."""),
code("""r = np.linspace(2.05, 30, 1000)
fig, ax = plt.subplots(figsize=(6, 3.2))
for L in (3.0, 2 * np.sqrt(3), 4.0, 4.5):
    ax.plot(r, v_eff_timelike(r, L, 1.0), label=f"L = {L:.3f}")
ax.axvline(6, ls=":", color="0.5"); ax.axhline(1, color="0.85")
ax.set(xlim=(2, 30), ylim=(0.8, 1.15), xlabel="r / M", ylabel="V(r)"); ax.legend(frameon=False); plt.show()
print("stored special radii:", {k: round(v, 10) for k, v in metrics["special_radii"].items()})
print("ISCO energy sqrt(8/9) =", np.sqrt(8 / 9), " binding energy 1 - E =", 1 - np.sqrt(8 / 9))"""),
md("""For $L < 2\\sqrt3M$ the potential has no minimum: no circular orbit is stable. At $L = 2\\sqrt3M$ the minimum and maximum
merge at $r = 6M$, the ISCO. The stored values were found by numerical searches and agree with $6M$, $3M$, $3\\sqrt3M$ and $4M$
within the thresholds explained in derivation.md, Section 3."""),

md("""## 2. Stable and unstable circular orbits (live)"""),
code("""for r0 in (10.0, 5.0):
    y0 = circular_orbit(r0, 1.0)
    if r0 > 6:
        y0[4] = 1e-4 * y0[3]
        y0[3] = np.sqrt((1 + y0[4]**2 / (1 - 2 / r0) + r0**2 * y0[5]**2) / (1 - 2 / r0))
        lam, ys, _ = integrate(y0, 1.0, 4 * 2 * np.pi / epicyclic_frequency(r0, 1.0), 4001)
    else:
        y0[1] *= 1 + 1e-8
        y0[3] = np.sqrt((1 + r0**2 * y0[5]**2 * (1 + 1e-8)**2) / (1 - 2 / y0[1]))  # approximately normalized
        lam, ys, _ = integrate(y0, 1.0, 300, 3001)
    print(f"r0 = {r0}: max |r - r0| / r0 = {np.abs(ys[:, 1] - r0).max() / r0:.2e} after lambda = {lam[-1]:.0f}")
for x in metrics["epicyclic"]:
    print(f"stored: r = {x['r']}: omega_r measured {x['omega_measured']:.8f}, theory {x['omega_theory']:.8f}")
for x in metrics["instability"]:
    print(f"stored: r = {x['r']}: growth rate measured {x['rate_measured']:.6f}, theory {x['rate_theory']:.6f}")"""),
md("""Outside $6M$ the kicked orbit oscillates with a relative amplitude of a few $10^{-4}$; inside, a displacement of $10^{-8}$ grows
exponentially until the particle leaves the circle. The measured rates agree with $\\omega_r^2 = M(r - 6M)/(r^3(r - 3M))$."""),

md("""## 3. Periapsis precession (live)"""),
code("""rp, ra = 10.0, 30.0
lam, ys, _ = integrate(start_at_apoapsis(rp, ra, 1.0), 1.0, 3 * 2 * np.pi * np.sqrt(20.0**3), 6001)
a, e = 20.0, 0.5
th = np.linspace(0, 2 * np.pi, 400); rn = a * (1 - e * e) / (1 - e * np.cos(th))
fig, ax = plt.subplots(figsize=(4.5, 4.5))
ax.plot(ys[:, 1] * np.cos(ys[:, 2]), ys[:, 1] * np.sin(ys[:, 2]), lw=0.8, label="Schwarzschild")
ax.plot(rn * np.cos(th), rn * np.sin(th), "--", lw=0.8, label="Newtonian ellipse")
ax.add_patch(plt.Circle((0, 0), 2, color="k")); ax.set(aspect="equal"); ax.legend(frameon=False); plt.show()
print("precession per orbit: exact %.6f rad, weak field %.6f rad" % (precession(rp, ra, 1.0), precession_weak_field(rp, ra, 1.0)))
print("invariants along the path: max|g(u,u)+1| %.1e, E drift %.1e, L drift %.1e" % (
    np.abs(norm(ys, 1.0) + 1).max(), np.ptp(energy(ys, 1.0)), np.ptp(ang_mom(ys))))"""),
md("""The orbit with $r_p = 10M$, $r_a = 30M$ advances by about 1.85 rad per radial period, 47% more than the weak-field value
$6\\pi M/p = 1.26$ rad,
because $M/p = 1/15$ is not small. **Stored** results for eight orbits and for Mercury:"""),
code("""for r in metrics["precession"]:
    print(f"r_p = {r['r_p']:7.1f}  r_a = {r['r_a']:7.1f}  exact {r['closed_form']:.6e}  integrated - exact {r['measured'] - r['closed_form']:+.1e}"
          f"  exact / (6 pi M/p) - 1 = {r['closed_form'] / r['weak_field'] - 1:.4f}")
print("Mercury:", metrics["mercury"])"""),

md("""## 4. Light deflection (live)"""),
code("""bc = 3 * np.sqrt(3)
for b in (5.3, 6.0, 10.0, 100.0, 1e4):
    al = deflection(b, 1.0)
    print(f"b = {b:8.1f} M: r0 = {closest_approach(b, 1.0):8.3f} M, alpha = {al:.6e} rad, 4M/b = {4 / b:.6e}, ratio {al * b / 4:.6f}")
fig, ax = plt.subplots(figsize=(4.8, 4.8))
for fac in (0.98, 1.001, 1.05, 1.5, 3.0):
    def stop(_, y, *a):
        return (y[1] - 2.0001) * (y[1] - 31.0)
    stop.terminal = True
    _, ys, _ = integrate(null_state(30.0, fac * bc, 1.0), 1.0, 400, 3001, rtol=1e-10, events=[stop])
    ax.plot(ys[:, 1] * np.cos(ys[:, 2]), ys[:, 1] * np.sin(ys[:, 2]), lw=0.9, label=f"b = {fac} b_c")
ax.add_patch(plt.Circle((0, 0), 2, color="k")); ax.add_patch(plt.Circle((0, 0), 3, fill=False, ls=":"))
ax.set(aspect="equal", xlim=(-12, 32), ylim=(-22, 22)); ax.legend(frameon=False, fontsize=7); plt.show()
print("stored strong-field fit:", metrics["strong_deflection"], " Bozza: slope -1, intercept", np.log(216 * (7 - 4 * np.sqrt(3))) - np.pi)
print("solar limb deflection:", metrics["sun_limb_arcsec"], "arcsec")"""),
md("""Far from the hole the bending approaches $4M/b$, twice the Newtonian corpuscular value. Close to $b_c$ the ray circles
the photon sphere, and the deflection diverges logarithmically; at $b = 0.98b_c$ the ray is captured."""),

md("""## 5. Lensing and the horizon (stored)"""),
code("""le = metrics["lensing"]
print("Einstein ring: exact %.6e rad, weak field %.6e rad, ratio %.5f" % (le["rings"][0]["theta"], le["theta_E_weak"], le["ring_ratio"]))
print("relativistic rings (b):", [round(r["b"], 7) for r in le["rings"][1:]], " b_c =", bc)
print("images of a source at 0.3 theta_E: exact", le["images_exact"], " weak field", le["images_weak_field"])
inf = metrics["infall"]
print("infall from 10M: total proper time %.6f (pi sqrt(1000/8) = %.6f)" % (inf["tau_total"], np.pi * np.sqrt(1000 / 8)))
print("Schwarzschild t when r = 2M(1 + 1e-6):", inf["schw"]["t_at_stop"], " EF v at the horizon:", inf["ef"]["v_at_horizon"])"""),
md("""The exact Einstein ring is 1.04% wider than the weak-field value, consistent with the $\\frac{15\\pi}{32}M/b_E$ correction at
$b_E \\approx 143M$. The relativistic rings sit just outside $b_c$, converging to it exponentially. In the infall, the
Schwarzschild coordinate time keeps growing as $-2M\\ln(r - 2M)$, so the integration has to stop near the horizon, while
the Eddington-Finkelstein time $v$ crosses $r = 2M$ at a finite value.

## 6. Limitations

* Test particles only: no radiation reaction, no spin, no self-force.
* The Mercury calculation includes only the relativistic advance of the Sun's field, not planetary perturbations.
* Lensing uses a point mass and static observer and source; no time delays or magnifications are computed.

Exercises: `study_guide.md`."""),
]

nb = nbformat.v4.new_notebook(cells=cells, metadata={"kernelspec": {"name": "python3", "display_name": "Python 3",
                                                                   "language": "python"}})
nbformat.write(nb, Path(__file__).with_name("main.ipynb"))
print("wrote main.ipynb with", len(cells), "cells")
