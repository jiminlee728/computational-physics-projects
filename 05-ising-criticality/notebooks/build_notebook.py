"""Builds notebooks/main.ipynb. Run it from the project root, then execute the notebook."""

from pathlib import Path

import nbformat
from nbformat.v4 import new_code_cell as code
from nbformat.v4 import new_markdown_cell as md

cells = [
md("""# Critical phenomena, universality and real-space renormalization in the Ising model

Executable study notebook for Project 05. Theory and derivations are in `theory.md` and `derivation.md`; the full
analysis is in `writeup.md`. Cells marked **live** run new simulations (seconds). Cells marked **stored** read the
full run (`results/`), which took tens of minutes on two cores. Units $J = k_B = 1$.

**Learning objectives.**
1. Write Metropolis and Wolff updates and prove that they sample the Boltzmann distribution.
2. Measure autocorrelation times and obtain honest error bars (blocking, jackknife).
3. Locate $T_c$ from Binder cumulant crossings and estimate critical exponents by finite-size scaling.
4. Coarse-grain configurations with block spins and measure an RG map.
5. Separate what the data show from what the exact solution says.

**Prerequisites.** Canonical ensemble, Markov chains, basic error analysis."""),
code("""import json, sys, math
import numpy as np
import matplotlib.pyplot as plt
sys.path.insert(0, "src")
import ising, exact, stats, rg
plt.rcParams.update({"figure.dpi": 110, "font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
R = lambda name: json.load(open(f"results/experiment_results/{name}.json"))
metrics = json.load(open("results/metrics.json"))
print("stored run:", metrics["total_runtime_s"], "s;  exact T_c =", exact.TC)"""),

md("""## 1. Exact enumeration (live)

The $4\\times4$ lattice has 65536 states, few enough to sum exactly. This is the first test of any sampler."""),
code("""e, m = exact.enumerate_states(4)
T = 2.5
ex = exact.thermodynamics(e, m, 16, T)
for algo in ("metropolis", "wolff"):
    r = ising.simulate(4, T, algo, 1000, 100000, 1)
    b = stats.blocks(r["e"], 50)
    print(f"{algo:10s} <e> = {r['e'].mean():.4f} +- {b.std(ddof=1)/math.sqrt(50):.4f}   exact {ex['e']:.4f}")"""),
md("""**Try:** in `ising.py`, make `wolff_sweep` flip clusters until $N$ spins have been flipped (the first version of this
project), and rerun. The answer moves far outside the error bar. derivation.md, Section 3, explains why."""),

md("""## 2. Onsager and Yang (stored)"""),
code("""on = R("onsager")
for r in on["rows"]:
    mz = f"{r['m_z']:+.2f}" if r["m_z"] is not None else "  -  "
    print(f"T={r['T']:.2f}  e={r['e']:.5f}+-{r['e_err']:.5f}  Onsager {r['e_onsager']:.5f}  z={r['e_z']:+.2f}   "
          f"|m|={r['abs_m']:.4f}  Yang {r['m_yang']:.4f}  z={mz}")"""),

md("""## 3. Autocorrelation and critical slowing down (stored, then live)"""),
code("""ac = R("autocorrelation")
for r in ac["rows"]:
    print(f"{r['algo']:10s} L={r['L']:4d}  tau(|m|) = {r['tau_abs_m']:8.2f} +- {r['tau_abs_m_err']:.2f}   "
          f"n/tau = {r['n_over_tau_abs_m']:9.0f}   {r['us_per_sweep']:.0f} us/sweep")
for k, f in ac["fits"].items():
    print(f"{k:18s} z = {f['z']:.3f} +- {f['z_err']:.3f}   chi2/dof = {f['chi2_dof']:.2f}")"""),
code("""# live: the error of <|m|> with and without the autocorrelation correction
r = ising.simulate(32, exact.TC, "metropolis", 2000, 40000, 3)
x = np.abs(r["m"])
tau, W = stats.tau_int(x)
naive = x.std() / math.sqrt(len(x))
print(f"tau_int = {tau:.1f} sweeps (window {W});  naive error {naive:.5f};  corrected {naive*math.sqrt(2*tau):.5f}")
for b, err in stats.blocking_curve(x):
    print(f"block {b:6d}: {err:.5f}")"""),

md("""## 4. Finite-size scaling (stored)"""),
code("""fss = R("finite_size_scaling")
for c in fss["crossings"]:
    print(f"U_L = U_2L for L={c['L']:3d}: T = {c['T_cross']:.5f} +- {c['T_cross_err']:.5f}   "
          f"(T - T_c = {c['dev_from_Tc']:+.5f}, z = {c['z']:+.2f}), U* = {c['U_cross']:.4f}")
for lmin, e in fss["exponents"].items():
    print(f"L >= {lmin:>3s}: gamma/nu = {e['gamma_over_nu']:.4f}({e['gamma_over_nu_err']:.4f})  "
          f"beta/nu = {e['beta_over_nu']:.4f}({e['beta_over_nu_err']:.4f})  1/nu = {e['one_over_nu']:.3f}({e['one_over_nu_err']:.3f})  "
          f"eta = {e['eta']:.4f}  dC/dlnL = {e['c_log_slope']:.3f}({e['c_log_slope_err']:.3f})")
print("exact: gamma/nu = 1.75, beta/nu = 0.125, 1/nu = 1, eta = 0.25, (8/pi)K_c^2 =", round(8/math.pi*exact.KC**2, 4))"""),
code("""fig, ax = plt.subplots(figsize=(5, 3))
scan = np.array(fss["scan"])
for L, U in sorted(fss["binder_scan"].items(), key=lambda x: int(x[0])):
    ax.plot(scan, U, label=f"L={L}")
ax.axvline(exact.TC, ls="--", color="0.5"); ax.set_xlim(2.24, 2.30); ax.set_ylim(0.5, 0.67)
ax.set_xlabel("T"); ax.set_ylabel("U (reweighted)"); ax.legend(fontsize=7); plt.show()"""),

md("""## 5. Block spins and the RG map (live and stored)"""),
code("""rng = np.random.default_rng(0)
fig, axs = plt.subplots(3, 4, figsize=(8, 6))
for row, T in zip(axs, (2.0, exact.TC, 2.6)):
    r = ising.simulate(64, T, "wolff", 500, 1, 5)
    s = r["state"]
    for n, ax in enumerate(row):
        ax.imshow(s, cmap="gray", vmin=-1, vmax=1); ax.set_xticks([]); ax.set_yticks([])
        ax.set_title(f"T={T:.3f}, level {n}", fontsize=7)
        s = rg.block(s, rng)
plt.tight_layout(); plt.show()"""),
code("""rgf = R("rg_flow")
for f in rgf["flows"]:
    if f["fit"]:
        nu = f["fit"]["nu"]
        print(f"L={f['L_big']:3d} level {f['level_big']} vs L={f['L_small']:3d} level {f['level_small']} [{f['observable']:3s}]: "
              f"T* = {f['fit']['T_star']:.4f}, lambda = {f['fit']['lambda']:.3f}, nu_RG = {nu if nu is None else round(nu, 3)}")"""),

md("""## 6. Field and metastability (live)"""),
code("""s, _, _ = ising.prepare(32, 1.6, "metropolis", 0, 4, 0.0, "cold")
path = np.concatenate([np.linspace(0, 0.8, 9), np.linspace(0.8, -0.8, 17), np.linspace(-0.8, 0.8, 17)])
mm = []
for h in path:
    _, M, _ = ising.run(s, 1 / 1.6, float(h), 0, 100, 1)
    mm.append(M[-50:].mean() / s.size)
plt.figure(figsize=(4, 3)); plt.plot(path, mm, "-o", ms=2); plt.xlabel("h (swept)"); plt.ylabel("m"); plt.show()"""),

md("""## 7. Validation (stored)"""),
code("""checks = json.load(open("results/checks.json"))
print(sum(c["passed"] for c in checks), "of", len(checks), "project checks passed")
for c in checks:
    print(f"{'ok ' if c['passed'] else 'FAIL'} {c['name']:28s} {c['measured']:.4g} (threshold {c['threshold']:.4g})")"""),

md("""## 8. Limitations

Finite periodic lattices up to $128^2$; exponents from fits at the exact $T_c$ over stated ranges of $L$; RG matching with
majority rule and one observable at a time, so $\\nu_{\\rm RG}$ carries a systematic error; Wolff only at $h = 0$.

## 9. Exercises

1. Show that a sweep of single-spin moves in a fixed order leaves the Boltzmann distribution invariant, and find a configuration of the $3\\times3$ torus that such a sweep maps to itself after two sweeps with probability 1.
2. Using the stored $\\tau_{\\rm int}$ values, how many Metropolis sweeps at $L = 256$ would give the same error on $\\langle|m|\\rangle$ as $10^4$ Wolff sweeps?
3. Repeat the Binder crossing analysis with $L \\ge 32$ only. Does $T_c$ move?
4. Replace majority rule by decimation (keep one spin of each block) and compare the flow.
5. Verify the scaling relations $\\alpha + 2\\beta + \\gamma = 2$ and $\\gamma = \\nu(2 - \\eta)$ with the measured exponents and their errors.

Solutions: `solutions.md`.

## References

Onsager (1944); Kramers and Wannier (1941); Yang (1952); Kaufman (1949); Ferdinand and Fisher (1969); Metropolis et al. (1953);
Swendsen and Wang (1987); Wolff (1989); Fortuin and Kasteleyn (1972); Binder (1981); Fisher and Barber (1972); Ferrenberg and
Swendsen (1988); Kadanoff (1966); Wilson (1971); Swendsen (1979); Flyvbjerg and Petersen (1989); Sokal (1997); Nightingale and
Blöte (1996); Salas and Sokal (2000); Newman and Barkema (1999); Landau and Binder (2014). Full entries in `references.bib`."""),
]

nb = nbformat.v4.new_notebook(cells=cells, metadata={"kernelspec": {"name": "python3", "display_name": "Python 3",
                                                                     "language": "python"}})
nbformat.write(nb, Path(__file__).resolve().parent / "main.ipynb")
