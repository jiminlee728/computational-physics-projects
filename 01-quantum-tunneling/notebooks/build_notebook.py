"""Builds notebooks/main.ipynb. Run it from the project root, then execute the notebook."""

from pathlib import Path

import nbformat
from nbformat.v4 import new_code_cell as code
from nbformat.v4 import new_markdown_cell as md

cells = [
md("""# Wavepacket tunneling and resonant transmission

Notebook for Project 01. Theory and derivations are in `theory.md` and `derivation.md`; this
notebook reproduces the central calculations and connects them to the code in `src/`.

Two kinds of cells appear below. Cells marked **live** recompute results from scratch (on smaller grids where
needed, so the notebook runs in a few minutes). Cells marked **stored** load the full-resolution results written
by the full run of `src/run_all.py`; their run time is printed in the first cell.

Units: $\\hbar = m = 1$, lengths in $l_0$, energies in $\\hbar^2/(ml_0^2)$, times in $ml_0^2/\\hbar$."""),
code("""import json, sys, time
import numpy as np
import matplotlib.pyplot as plt
sys.path.insert(0, "src")
from wavepacket import (make_grid, gaussian, free_gaussian, rect_barrier, double_barrier, double_barrier_edges,
                        absorber, norm, energy, current, momentum_density)
from split_operator import SplitOperator
from crank_nicolson import CrankNicolson
from stationary import transmission_rect, transmission_tmm, packet_average, resonances
plt.rcParams.update({"figure.dpi": 110, "font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
metrics = json.load(open("results/metrics.json"))
print("stored results: run time", metrics["total_runtime_s"], "s; experiments:", list(metrics["timing_s"]))"""),

md("""## 1. Free propagation against the exact solution

The free Gaussian has a closed-form evolution (derivation.md, Section 1), so it fixes the accuracy of each solver
before any barrier is introduced. The split-operator method applies the kinetic propagator exactly in Fourier
space, so for $V = 0$ its only error is round-off. Crank-Nicolson uses a finite-difference Laplacian whose
dispersion error makes waves travel slightly too slowly; its error grows with time. **live**"""),
code("""x, k, dx = make_grid(4096, 409.6)
psi0 = gaussian(x, -40.0, 4.0, 1.5)
zero = np.zeros_like(x)
so, cn = SplitOperator(x, zero, 0.02), CrankNicolson(x, zero, 0.02)
ps, pc, rows = psi0.copy(), psi0.copy(), []
for i in range(9):
    t = 5.0 * i
    ex = free_gaussian(x, -40.0, 4.0, 1.5, t)
    rows.append((t, np.sqrt(np.sum(abs(ps - ex)**2) * dx), np.sqrt(np.sum(abs(pc - ex)**2) * dx)))
    ps, pc = so.evolve(ps, 250), cn.evolve(pc, 250)
rows = np.array(rows)
fig, ax = plt.subplots(1, 2, figsize=(9, 3))
w = (x > -60) & (x < 40)
ax[0].plot(x[w], abs(free_gaussian(x, -40, 4, 1.5, 40.0)[w])**2, lw=3, alpha=.3, label="exact, t = 40")
ax[0].plot(x[w], abs(ps[w])**2, label="split-operator"); ax[0].plot(x[w], abs(pc[w])**2, ":", label="Crank-Nicolson")
ax[0].set(xlabel="x", ylabel="|psi|^2"); ax[0].legend(frameon=False)
ax[1].semilogy(rows[1:, 0], rows[1:, 1], "o-", label="split"); ax[1].semilogy(rows[1:, 0], rows[1:, 2], "s-", label="CN")
ax[1].set(xlabel="t", ylabel="L2 error"); ax[1].legend(frameon=False); plt.tight_layout(); plt.show()
print("max L2 error  split: %.2e   CN: %.2e" % (rows[:, 1].max(), rows[:, 2].max()))
print("predicted CN group-velocity error (k dx)^2/6 =", (1.5 * 0.1)**2 / 6)"""),
md("""**Reading the figure.** Left: the three densities at $t = 40$; the Crank-Nicolson packet lags slightly. Right: the
split-operator error stays at round-off level, while the Crank-Nicolson error grows roughly linearly in time, as
expected from a constant group-velocity error. Refining $\\Delta x$ (Section 5) reduces it by a factor of four per halving."""),

md("""## 2. One scattering event

A packet with $k_0 = 1.3$ ($E_0 = 0.845$) hits a barrier of height $V_0 = 1$ and width $a = 1$. Transmission is
measured three ways: probability to the right of the barrier after the packets separate, weight at $k > 0$ in
momentum space, and the time integral of the current at a detector (with absorbing boundaries). **live**"""),
code("""b = dict(height=1.0, width=1.0)
x, k, dx = make_grid(8192, 819.2)
v = rect_barrier(x, **b)
psi = gaussian(x, -60.0, 10.0, 1.3)
so = SplitOperator(x, v, 0.01)
snaps, carpet = {}, []
for i in range(25):
    carpet.append(abs(psi[::8])**2)
    if i in (0, 8, 12, 24): snaps[5 * i] = psi.copy()
    if i < 24: psi = so.evolve(psi, 500)
kk, pk = momentum_density(psi, x, dx)
T_pos = np.sum(abs(psi[x > 0.5])**2) * dx
T_mom = np.sum(pk[kk > 0]) * (kk[1] - kk[0])
print("T from position space: %.5f   from momentum space: %.5f" % (T_pos, T_mom))
print("monochromatic T(E0) = %.5f   bandwidth average = %.5f" % (transmission_rect(0.845, 1, 1)[0],
      packet_average(1.3, 10, lambda e: transmission_rect(e, 1, 1))))"""),
code("""fig, ax = plt.subplots(1, 2, figsize=(10, 3.3))
im = ax[0].pcolormesh(x[::8], np.arange(25) * 5, np.log10(np.array(carpet) + 1e-8), shading="auto", vmin=-6, cmap="cividis")
ax[0].set(xlim=(-150, 150), xlabel="x", ylabel="t", title="log10 |psi|^2"); fig.colorbar(im, ax=ax[0])
for t, s in snaps.items():
    kq, pq = momentum_density(s, x, dx); m = abs(kq) < 2.2
    ax[1].plot(kq[m], pq[m], label=f"t = {t}")
ax[1].set(xlabel="k", ylabel="|phi(k)|^2", title="momentum density"); ax[1].legend(frameon=False)
plt.tight_layout(); plt.show()"""),
md("""**Reading the figure.** In the $x$-$t$ map the packet splits at $t \\approx 45$ into a transmitted part continuing
with the incident velocity and a reflected part with the opposite velocity; a faint interference pattern appears
on the left while incident and reflected waves overlap. In momentum space the initial peak at $k_0$ splits into
peaks at $+k$ and $-k$ with weights $T$ and $R$. The transmitted peak is shifted slightly to larger $k$ because
higher-energy components tunnel more easily: the barrier acts as a high-pass filter. This shift is also why the
bandwidth average exceeds or falls below $T(E_0)$, depending on the curvature of $T(E)$."""),
code("""t = 60
s = snaps[t]; w = (x > -25) & (x < 25)
fig, ax = plt.subplots(2, 1, figsize=(9, 4), sharex=True)
ax[0].plot(x[w], s.real[w], label="Re psi"); ax[0].plot(x[w], s.imag[w], lw=.8, label="Im psi"); ax[0].plot(x[w], abs(s[w]), "k", label="|psi|")
ax[0].axvspan(-0.5, 0.5, color="0.9"); ax[0].legend(frameon=False, ncol=3)
ax[1].plot(x[w], np.angle(s[w]), ".", ms=1.5); ax[1].set(xlabel="x", ylabel="arg psi")
plt.tight_layout(); plt.show()"""),
md("""**Reading the figure.** Inside the barrier ($|x| < 0.5$) the modulus decays without oscillating: the evanescent
solution $e^{-\\kappa x}$ with $\\kappa = \\sqrt{2(V_0 - E)} \\approx 0.56$. Left of the barrier the modulus is
modulated because incident and reflected waves interfere (standing-wave contrast set by $|r|$). On the right
the phase winds linearly with slope close to $k_0$, the signature of a travelling wave."""),

md("""## 3. Packet transmission versus T(E) for a single barrier

**stored**: 36 runs (three widths, twelve momenta, $\\sigma = 10$) from the full run (src/run_all.py). The live cell
below recomputes one of them to show that the stored numbers are reproducible."""),
code("""sw = np.load("results/experiment_results/single_barrier_sweep.npz")["rows"]
cols = json.load(open("results/experiment_results/single_barrier_sweep.json"))["columns"]
fig, ax = plt.subplots(figsize=(7, 3.6)); e = np.linspace(0.05, 2.3, 500)
for i, a in enumerate((0.6, 1.0, 2.0)):
    r = sw[sw[:, 0] == a]
    ax.plot(e, transmission_rect(e, 1.0, a), color=f"C{i}", lw=.8)
    ax.plot(r[:, 2], r[:, 3], "o", color=f"C{i}", ms=3.5, label=f"a = {a}")
    ax.plot(r[:, 2], r[:, 7], "--", color=f"C{i}", lw=.8)
ax.set(xlabel="E0", ylabel="transmission"); ax.legend(frameon=False); plt.show()
print("max |packet - bandwidth average|:", np.abs(sw[:, 3] - sw[:, 8]).max())
print("max |packet - T(E0)|:            ", np.abs(sw[:, 3] - sw[:, 6]).max())"""),
md("""**Reading the figure.** Lines: monochromatic $T(E)$; markers: measured packets; dashed: bandwidth averages.
The packets follow the dashed curves, not the solid ones. The deviation from $T(E_0)$ is largest where $T(E)$ is
most curved, for the thick barrier below $V_0$ and near the above-barrier oscillations, in agreement with
$\\bar T \\approx T(E_0) + \\tfrac12T''(E_0)\\sigma_E^2$."""),
code("""# live check of one stored point (a = 1, k0 = 1.3)
x, k, dx = make_grid(8192, 819.2); v = rect_barrier(x, 1.0, 1.0); w = absorber(x, 300, 1e-3)
so = SplitOperator(x, v, 0.01, w); psi = gaussian(x, -100.0, 10.0, 1.3)
i_det = np.argmin(abs(x - 30)); flux = 0.0; t0 = time.time()
n_steps = int(round(((100 + 30 + 60) / (1.3 - 0.2)) / 0.01))
for n in range(n_steps):
    if n % 5 == 0: flux += current(psi, k)[i_det] * 0.05
    psi = so.step(psi)
stored = sw[(sw[:, 0] == 1.0) & (abs(sw[:, 1] - 1.3) < 1e-9)][0, 3]
print("live flux transmission %.5f, stored %.5f  (%.0f s)" % (flux, stored, time.time() - t0))"""),

md("""## 4. Resonant tunneling through a double barrier

Barriers of height 2 and width 0.8 separated by 6. The transfer matrix gives $T(E)$ exactly; resonances are
located and their widths measured as full widths at half maximum. **live**"""),
code("""ed, hs = double_barrier_edges(2.0, 0.8, 6.0)
E = np.linspace(0.005, 2.0, 60000); T = transmission_tmm(E, ed, hs)
res = resonances(E, T, 0.3)
for r in res: print("E = %.4f  Gamma = %.3e  lifetime hbar/Gamma = %.1f" % (r["energy"], r["fwhm"], 1 / r["fwhm"]))
plt.figure(figsize=(7, 3)); plt.semilogy(E, T); plt.xlabel("E"); plt.ylabel("T(E)"); plt.ylim(1e-8, 2); plt.show()"""),
md("""**Reading the figure.** Between the peaks $T$ falls to $10^{-4}$ or lower, roughly the product of the two single-barrier
transmissions. At each resonance $T$ reaches one. The widths grow quickly with energy because the barriers become
more transparent; the lowest resonance lives for hundreds of time units, the fourth for only a few.

**stored**: packets centred on the second resonance with increasing width $\\sigma$."""),
code("""d = metrics["double"]; g = d["gamma_tmm"]
for r in d["bandwidth_runs"]:
    print("sigma = %3d  sigma_E/Gamma = %6.2f  packet T = %.4f  bandwidth average = %.4f" % (r["sigma"], r["sigma_E"] / g, r["T_flux"], r["T_avg_continuum"]))
r5 = d["bandwidth_runs"][0]
print("Lorentzian estimate pi*Gamma/(2 sqrt(2 pi) sigma_E) for sigma = 5:", np.pi * g / (2 * np.sqrt(2 * np.pi) * r5["sigma_E"]))"""),
md("""A packet centred exactly on a resonance with $T = 1$ transmits only a fraction of its probability unless its energy
spread is smaller than $\\Gamma$. The last line compares the narrowest packet with the asymptotic estimate of
theory.md, Section 8; the estimate is rough because $\\sigma_E/\\Gamma$ is not very large there.

**Decay of the quasi-bound state** (stored, $\\sigma = 20$): the probability between the barriers is fitted after the
incident packet has passed."""),
code("""pw = np.load("results/experiment_results/double_barrier.npz")["pwell_sigma20"]
t0, t1 = d["lifetime_fit_window"]
plt.figure(figsize=(6.5, 3)); plt.semilogy(pw[:, 0], pw[:, 1]); plt.axvspan(t0, t1, color="0.92")
plt.xlabel("t"); plt.ylabel("P(between barriers)"); plt.ylim(1e-7, 1); plt.show()
print("fitted decay rate %.4e   Gamma from T(E) %.4e   ratio %.4f" % (d["gamma_fit"], g, d["gamma_fit"] / g))"""),
md("""The slope of $\\ln P$ in the shaded window equals $\\Gamma/\\hbar$ from the stationary line shape to within the ratio
printed above. The same pole of the scattering amplitude controls both the width in energy and the lifetime in time."""),

md("""## 5. Convergence of both solvers (stored)"""),
code("""cv = metrics["convergence"]
print("temporal order: split (smooth barrier) %.3f, split (sharp barrier, pre-asymptotic) %.3f, CN %.3f"
      % (cv["split_dt_order"], cv["split_dt_sharp_order"], cv["cn_dt_order"]))
print("spatial order CN (free packet): %.3f" % cv["cn_dx_order"])
print("split, same dt on all grids, dx = 0.4, 0.2, 0.1, 0.05:")
print("  smooth barrier:", ["%.1e" % e for e in cv["split_dx_smooth_err"]])
print("  sharp barrier: ", ["%.1e" % e for e in cv["split_dx_sharp_err"]])"""),
md("""Both time integrators are second order; for the sharp barrier the split-operator fit (above 3) is
pre-asymptotic, because the high-$k$ artifact of Part 6 dominates at the largest steps. In space, the spectral method
converges exponentially for a smooth barrier, down to the floor of the reference solution. For the sharp barrier
the error drops by two orders of magnitude between $\\Delta x = 0.2$ and 0.1, where the barrier edges at $\\pm0.5$
first fall on cell boundaries: on the coarser grids the sampled barrier has the wrong width. A discontinuous
potential has no clean convergence order; the production grid is chosen so that the sampled barrier equals the
continuum one (writeup.md)."""),

md("""## 6. A splitting artifact with sharp barriers

During development the flux and region measures of transmission disagreed for the double barrier at
$\\Delta t = 0.02$. The cause was spurious high-energy probability. The cell below reproduces it. **live**"""),
code("""x, k, dx = make_grid(8192, 819.2); v = double_barrier(x, 2.0, 0.8, 6.0)
for dt in (0.02, 0.01):
    psi = SplitOperator(x, v, dt).evolve(gaussian(x, -73.8, 10.0, 0.885), int(round(120 / dt)))
    pk = abs(np.fft.fft(psi))**2; pk /= pk.sum()
    print("dt = %.2f: probability at |k| > 15 is %.2e" % (dt, pk[abs(k) > 15].sum()))"""),
md("""A component at $|k| = 15$ has energy 112, a hundred times larger than any energy in the incident packet. Physically
such components cannot be produced. In the Strang splitting each potential half-step multiplies $\\psi$ by a phase
factor with jumps at the barrier edges, spreading amplitude over all $k$. In the exact evolution these contributions
cancel, but for modes with $E\\Delta t \\gtrsim 1$ the splitting does not reproduce the cancellation. Halving
$\\Delta t$ reduces the effect by four orders of magnitude. Since the region measure counts these fast components
as transmitted while the pointwise current does not follow them correctly, the disagreement of the two measures was
a useful alarm."""),

md("""## 7. Limitations and next steps

* One dimension and static potentials; no inelastic processes, no dissipation other than the absorber.
* Sharp barriers are idealizations; real heterostructures have graded interfaces (see `convergence.png` for the
  numerical side of that difference).
* The resonance study uses the second resonance; the first ($\\hbar/\\Gamma \\approx 450$) would need packets several
  hundred units wide.
* The Crank-Nicolson solver is used as an independent check; its dispersion error makes it less accurate than the
  spectral method at equal resolution.

Exercises and extensions: `study_guide.md`; solutions: `documentation/solutions.md`."""),
]

nb = nbformat.v4.new_notebook(cells=cells, metadata={"kernelspec": {"name": "python3", "display_name": "Python 3",
                                                                   "language": "python"}})
nbformat.write(nb, Path(__file__).with_name("main.ipynb"))
print("wrote main.ipynb with", len(cells), "cells")
