"""Builds notebooks/main.ipynb. Run it from the project root, then execute the notebook."""

from pathlib import Path

import nbformat
from nbformat.v4 import new_code_cell as code
from nbformat.v4 import new_markdown_cell as md

cells = [
md("""# Vacuum fluctuations, boundary conditions and regularization in the Casimir effect

Executable study notebook for Project 04. Theory and derivations are in `theory.md` and `derivation.md`; the full
results are in `writeup.md`. Cells marked **live** recompute from scratch (seconds). Cells marked **stored** read
the results of the full run (`src/run_all.py`). Units $\\hbar = c = 1$.

**Learning objectives.**
1. Quantize a 1+1D scalar field on an interval and identify its vacuum energy.
2. See the divergence, regulate it, and subtract a same-regulated continuum.
3. Test regulator independence, and its failure for a sharp cutoff.
4. Measure cancellation errors in float32, float64 and extended precision.
5. Compute the ideal-plate electromagnetic pressure from the mode sum.

**Prerequisites.** Quantum harmonic oscillator, Fourier series, waveguide modes. No prior quantum field theory."""),
code("""import json, sys, math
import numpy as np
import matplotlib.pyplot as plt
sys.path.insert(0, "src")
import casimir as cs
plt.rcParams.update({"figure.dpi": 110, "font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
metrics = json.load(open("results/metrics.json"))
print("stored run:", metrics["total_runtime_s"], "s")"""),

md("""## 1. Modes (live)

The spectra $\\omega = c_0(n + \\theta)$ for the four boundary conditions (derivation.md, Section 2). The
finite-difference Laplacian is an independent check of the closed-form frequencies."""),
code("""import experiments as ex
for bc in cs.BCS:
    k_fd = ex.fd_laplacian_modes(1.0, 1600, bc, 4)
    print(f"{bc:9s} exact {np.round(cs.mode_frequencies(1.0, 4, bc), 5)}  FD(N=1600) {np.round(k_fd, 5)}")
x = np.linspace(0, 1, 300)
fig, axs = plt.subplots(1, 4, figsize=(9, 2), sharey=True)
for ax, bc in zip(axs, cs.BCS):
    for n in range(3):
        ax.plot(x, cs.mode_shape(x, 1.0, n, bc))
    ax.set_title(bc, fontsize=8)
plt.show()"""),

md("""## 2. The bare sum diverges (live)

$E_N = \\frac{\\pi}{2a}\\sum_{n=1}^N n = \\pi N(N+1)/(4a)$. No regularization: every partial sum is positive and
growing."""),
code("""for N in (10, 100, 1000, 10000):
    print(N, cs.truncated_energy(1.0, N, "dirichlet"), math.pi * N * (N + 1) / 4)
print("stored slope over N <= 1e5:", metrics["truncated_slope"])"""),

md("""## 3. Regulate, then subtract (live)

$\\Delta E = \\sum\\tfrac12\\omega_n e^{-\\epsilon\\omega_n} - \\frac{a}{\\pi}\\int_0^\\infty \\tfrac12 k e^{-\\epsilon k}dk$. Both terms
grow like $1/\\epsilon^2$; their difference converges to $-\\pi/24a$ with an $\\epsilon^2$ correction."""),
code("""for e in (0.3, 0.1, 0.03, 0.01, 0.003):
    s = float(cs.mode_sum(1.0, e, "dirichlet", "exp", 30))
    r = float(cs.reference_energy(1.0, e, "dirichlet", "exp", 30))
    print(f"eps={e:6.3f}  E={s:14.6f}  E_ref={r:14.6f}  dE={s - r:+.10f}  dE + pi/24 = {s - r + math.pi/24:.2e}")"""),
md("""**Try:** replace `"exp"` by `"gauss"` in the cell above. The deviation changes, but the limit does not. Then try
`"sharp"` with float64 (`dps=None`) and several nearby values of `e`."""),

md("""## 4. Extrapolation and the four boundary conditions (live)"""),
code("""for bc in ("dirichlet", "neumann", "mixed", "periodic"):
    val, raw = cs.richardson(0.05, lambda e: cs.energy_difference(1.0, e, bc, "exp", 30))
    print(f"{bc:9s} Richardson {val:+.12f}  zeta {cs.zeta_energy(1.0, bc):+.12f}  at eps=0.05: {raw[0]:+.8f}")"""),
md("""The extrapolated sums agree with the zeta-function values to about $10^{-11}$ (relative), and to $10^{-9}$ for
periodic walls, whose effective expansion parameter is twice as large. They are independent
calculations: one sums and extrapolates, the other continues $\\zeta(s, \\theta)$ analytically to $s = -1$. The
mixed case is positive, so its force is repulsive."""),

md("""## 5. Force (live)

Mode-by-mode derivative (derivation.md, (6.1)) against a finite difference of $\\Delta E$."""),
code("""for a in (0.5, 1.0, 2.0):
    f1 = cs.force(a, 0.05 * a, "dirichlet", "exp", 30)
    f2 = cs.force_fd(a, 0.05 * a, "dirichlet", "exp", 30)
    print(f"a={a}: F_mode={f1:+.12f}  F_fd={f2:+.12f}  -pi/24a^2={-math.pi / 24 / a**2:+.12f}")"""),

md("""## 6. Euler-Maclaurin: which terms survive (live)"""),
code("""for e in (0.3, 0.03, 0.003):
    em = cs.euler_maclaurin(1.0, e, "dirichlet", "exp", order=4)
    print(f"eps={e}:", "  ".join(f"B{t['k']}: {t['value']:+.3e}" for t in em["terms"]))"""),
md("""The $B_2$ term is $-\\pi/24 = -0.1309$ at every $\\epsilon$; the others vanish as powers of $\\epsilon^2$."""),

md("""## 7. Cancellation (stored and live)"""),
code("""pr = json.load(open("results/experiment_results/precision.json"))
for r in pr["rows"][::3]:
    print(f"eps={r['eps']:.1e}  E_ref={r['E_ref']:.2e}  err32={r['err32']:.1e}  err64={r['err64']:.1e}  "
          f"err40digits={r.get('err_mp', float('nan')):.1e}")
print("float64 at eps = 1e-5 (live):", cs.energy_difference(1.0, 1e-5, "dirichlet", "exp", None) + math.pi / 24)"""),
md("""The float64 error is about $2^{-53}E_{\\rm ref}$; it comes from subtracting two numbers of size $1/\\epsilon^2$,
not from adding many terms."""),

md("""## 8. Electromagnetic plates (live)"""),
code("""for e in (0.1, 0.05, 0.025):
    print(f"eps={e}: P={cs.em_pressure(1.0, e, 30):+.10f}  E/A={cs.em_energy_difference(1.0, e, 30):+.10f}")
p, _ = cs.richardson(0.05, lambda e: cs.em_pressure(1.0, e, 30))
print(f"Richardson P = {p:+.12f}   -pi^2/240 = {-math.pi**2 / 240:+.12f}")
from scipy.constants import hbar, c
print("P at a = 1 um:", p * hbar * c / 1e-24, "Pa")"""),

md("""## 9. Validation (stored)"""),
code("""checks = json.load(open("results/checks.json"))
print(sum(c["passed"] for c in checks), "of", len(checks), "project checks passed")
for c in checks:
    print(f"{'ok ' if c['passed'] else 'FAIL'} {c['name']:30s} {c['measured']:.3g} (threshold {c['threshold']:.3g})")"""),

md("""## 10. Limitations

Ideal conductors at all frequencies, zero temperature, infinite plates, free fields. Real metals, temperature,
roughness and finite geometry change the force (theory.md, Section 7). The calculation constrains energy
differences only, not the absolute vacuum energy (theory.md, Section 8).

## 11. Exercises

1. Add the regulator $g(u) = (1 + u^2)^{-2}$ to `casimir.regulator` and repeat Section 3.
2. Subtract a Gaussian-regulated reference from an exponentially regulated sum. What happens and why?
3. Compute the massive 1+1D Casimir energy and show that it decays like $e^{-2ma}$.
4. Find the smallest $\\epsilon/a$ at which float32 still gives the Dirichlet energy to 1%.

Solutions: `solutions.md` (computational exercises 1, 2, 4, 5).

## References

Casimir (1948); Brown and Maclay (1969); Plunien, Müller and Greiner (1986); Bordag, Mohideen and Mostepanenko (2001);
Bordag et al. (2009); Milton (2001); Elizalde (2012); Jaffe (2005); Lamoreaux (1997); Mohideen and Roy (1998);
Bressi et al. (2002); Peskin and Schroeder. Full entries in `references.bib`."""),
]

nb = nbformat.v4.new_notebook(cells=cells, metadata={"kernelspec": {"name": "python3", "display_name": "Python 3",
                                                                     "language": "python"}})
nbformat.write(nb, Path(__file__).resolve().parent / "main.ipynb")
