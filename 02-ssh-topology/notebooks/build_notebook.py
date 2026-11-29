"""Builds notebooks/main.ipynb. Run it from the project root, then execute the notebook."""

from pathlib import Path

import nbformat
from nbformat.v4 import new_code_cell as code
from nbformat.v4 import new_markdown_cell as md

cells = [
md("""# Topology of the Su-Schrieffer-Heeger chain

Notebook for Project 02. Theory and derivations: `theory.md`, `derivation.md`. Cells marked
**live** recompute from scratch (in seconds); cells marked **stored** load results of the full run (src/run_all.py).
Energies in units of the intercell hopping $w = 1$ unless both hoppings vary."""),
code("""import json, sys
import numpy as np
import matplotlib.pyplot as plt
sys.path.insert(0, "src")
from ssh import (bands, bloch_h, h_offdiag, open_hamiltonian, periodic_hamiltonian, chiral_operator, winding_phase,
                 winding_integral, zak_phase, left_edge_state, edge_state_analytic, splitting_prediction,
                 real_space_winding, localization_length, sublattice_weight)
plt.rcParams.update({"figure.dpi": 110, "font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
metrics = json.load(open("results/metrics.json"))
print("stored run:", metrics["total_runtime_s"], "s")"""),

md("""## 1. Bands, gap and the two phases (live)

Two chains with $(v, w) = (0.5, 1)$ and $(1, 0.5)$ have identical bands. The difference is in the loop traced by
$d(k) = (v + w\\cos k, w\\sin k)$: it encloses the origin only in the first case."""),
code("""k = np.linspace(-np.pi, np.pi, 400)
fig, ax = plt.subplots(1, 3, figsize=(10, 3))
for v, w, c in ((0.5, 1.0, "C0"), (1.0, 0.5, "C1")):
    e = bands(k, v, w)
    ax[0].plot(k, e[:, 0], c, label=f"v={v}, w={w}"); ax[0].plot(k, e[:, 1], c)
    hs = np.conj(h_offdiag(k, v, w))
    ax[1].plot(hs.real, hs.imag, c)
ax[0].set(xlabel="k", ylabel="E", title="identical bands"); ax[0].legend(frameon=False)
ax[1].plot(0, 0, "ko"); ax[1].set(aspect="equal", xlabel="$d_x$", ylabel="$d_y$", title="different loops")
vs = np.linspace(0, 2, 201)
ax[2].plot(vs, [2 * np.abs(h_offdiag(k, v, 1.0)).min() for v in vs]); ax[2].set(xlabel="v / w", ylabel="gap", title="gap closes at v = w")
plt.tight_layout(); plt.show()
for v, w in ((0.5, 1.0), (1.0, 0.5)):
    print(f"v={v}, w={w}: winding (phase) {winding_phase(v, w):+.12f}, (integral) {winding_integral(v, w):+.12f}")"""),
md("""The winding number is an integer to round-off in both formulas. It can only change where the loop crosses the
origin, i.e. where the gap closes. Chiral symmetry keeps the loop in the $d_x$-$d_y$ plane; without it the loop could be
lifted off the origin and contracted."""),

md("""## 2. Zak phase and its conventions (live)

The Wilson loop is computed with eigenvectors of arbitrary phase. The result does not depend on those phases, but
it does depend on the unit cell and on where the $B$ site is placed inside it."""),
code("""for v, w in ((0.5, 1.0), (1.5, 1.0)):
    print(f"v={v}, w={w}:  basis gauge {zak_phase(v, w)/np.pi:+.6f} pi   random gauge {zak_phase(v, w, gauge_seed=3)/np.pi:+.6f} pi"
          f"   B at d=1/2 {zak_phase(v, w, embed=0.5)/np.pi:+.6f} pi   other cell {zak_phase(w, v)/np.pi:+.6f} pi")
print("quantization with only 4 k points:", zak_phase(0.5, 1.0, nk=4) / np.pi)"""),
md("""In every convention the two phases differ by $\\pi$. The absolute value is a convention: 0 or $\\pi$ in the periodic gauge
depending on the unit cell, $\\pm\\pi/2$ with equally spaced sites (derivation.md, Section 3). The quantization even at
four $k$ points is a consequence of $|u_A| = |u_B|$ (derivation.md, Section 3.2).

**Stored** Zak phases from the full run:"""),
code("""for r in metrics["zak"]:
    print({k: (round(v / np.pi, 6) if isinstance(v, float) and k not in ("v", "w") else v) for k, v in r.items()})"""),

md("""## 3. Edge states (live)

Open chain, $N = 30$ cells. The two eigenvalues closest to zero and the left edge state obtained by projecting
their eigenvectors onto the $A$ sublattice."""),
code("""fig, ax = plt.subplots(1, 2, figsize=(10, 3))
for v, c in ((0.3, "C0"), (0.6, "C1"), (0.9, "C2")):
    h = open_hamiltonian(30, v, 1.0)
    psi, en = left_edge_state(h)
    ax[0].plot(np.sort(np.linalg.eigvalsh(h)), ".", color=c, label=f"v={v}: |E|min={abs(en).min():.1e}")
    ax[1].semilogy(np.abs(psi[0::2]) ** 2 + 1e-34, "o-", ms=3, color=c, label=f"v={v}, A weight {sublattice_weight(psi):.12f}")
    ax[1].semilogy((v ** 2) ** np.arange(30) * psi[0] ** 2, "k:", lw=0.6)
ax[0].set(xlabel="index", ylabel="E", xlim=(20, 40)); ax[0].legend(frameon=False, fontsize=7)
ax[1].set(xlabel="cell n", ylabel="$|\\\\psi_{A,n}|^2$", ylim=(1e-32, 2)); ax[1].legend(frameon=False, fontsize=7)
plt.tight_layout(); plt.show()
print("overlap with (-v/w)^n, v=0.3:", abs(left_edge_state(open_hamiltonian(30, 0.3, 1.0))[0] @ edge_state_analytic(30, 0.3, 1.0)))"""),
md("""The edge state lives on $A$ only and decays as $(v/w)^n$ (dotted lines). At $v = 0.9$ the decay length (9.5 cells)
is a third of the chain, so the two edge states overlap and split visibly away from zero.

**Splitting versus chain length (live)**, compared with derivation.md, Section 5:"""),
code("""for v in (0.5, 0.8):
    for n in (10, 20, 40):
        e = np.sort(np.abs(np.linalg.eigvalsh(open_hamiltonian(n, v, 1.0))))[0]
        print(f"v={v}  N={n:3d}  |E|={e:.4e}  formula={splitting_prediction(n, v, 1.0):.4e}  ratio={e/splitting_prediction(n, v, 1.0):.5f}")"""),
md("""The ratio tends to one as $N$ grows; for $v = 0.5$, $N = 40$ the splitting ($7\\times10^{-13}$) is still well above
the round-off floor of dense diagonalization ($\\sim10^{-16}$), which is reached for longer chains (`edge_splitting.png`)."""),

md("""## 4. Open versus periodic chains (stored)"""),
code("""print("zero-mode count mismatches vs 2*nu (|v - w| > 0.35):", metrics["zero_mode_mismatch"])
for v, row in metrics["edge"].items():
    print(f"v={v}: edge energies {row['energies']}, A weight {row['left_A_weight']:.12f}, overlap {row['overlap_analytic']:.10f}")
xi = np.array(metrics["xi"])
print("localization length fit / (1/ln(w/v)) - 1, max:", np.abs(xi[:, 1] / xi[:, 2] - 1).max())"""),

md("""## 5. Disorder (stored, with one live realization)

Random hoppings preserve chiral symmetry; random on-site energies break it."""),
code("""rng = np.random.default_rng(4)
n, W = 60, 0.8
for kind in ("hopping", "on-site"):
    if kind == "hopping":
        h = open_hamiltonian(n, 0.5 + W * (rng.random(n) - 0.5), 1.0 + W * (rng.random(n - 1) - 0.5))
    else:
        h = open_hamiltonian(n, 0.5, 1.0, onsite=W * (rng.random(2 * n) - 0.5))
    e = np.sort(np.linalg.eigvalsh(h))
    print(f"{kind:8s}: two smallest |E| {np.sort(np.abs(e))[:2]},  max |E_i + E_(2N-1-i)| {np.abs(e + e[::-1]).max():.1e}")
print()
for a, b in zip(metrics["disorder_hopping"], metrics["disorder_onsite"]):
    print(f"W={a['W']:.1f}  hopping: median min|E| {a['E_min_median']:.1e}, <nu> {a['nu_mean']:.3f}   on-site: median min|E| {b['E_min_median']:.1e}")"""),
md("""With random hoppings the zero modes stay at zero to round-off and the spectrum stays symmetric. Random on-site
energies of the same width move the edge modes by an amount comparable to the edge-site energy. The real-space winding
of 60-cell chains drops below one for $W \\gtrsim 2$. The finite-size study shows this is a crossover, not a transition:"""),
code("""for r in metrics["disorder_finite_size"]:
    print(f"W={r['W']}  N={r['N']:4d}  N/N*={r['N']/r['n_star']:6.1f}  <nu>={r['nu_mean']:.3f}  fraction topological={r['frac_topological']:.3f}")"""),
md("""At fixed $N/N^*$ the two disorder strengths give similar values, and $\\langle\\nu\\rangle$ approaches one once
$N \\gtrsim 10N^*$. The infinite chain stays topological because $\\langle\\ln|w|\\rangle - \\langle\\ln|v|\\rangle > 0$ for every $W$
(derivation.md, Section 7).

## 6. Limitations

* Nearest-neighbour hopping, a single orbital per site, no interactions.
* Dense diagonalization limits chains to about 2000 sites and gives eigenvalues with absolute (not relative)
  precision near $10^{-16}$.
* The real-space winding uses the central half of the chain; its finite-size error is exponential in $N/\\xi$ for clean
  chains and controlled by $N/N^*$ with disorder.

Exercises: `study_guide.md`."""),
]

nb = nbformat.v4.new_notebook(cells=cells, metadata={"kernelspec": {"name": "python3", "display_name": "Python 3",
                                                                   "language": "python"}})
nbformat.write(nb, Path(__file__).with_name("main.ipynb"))
print("wrote main.ipynb with", len(cells), "cells")
