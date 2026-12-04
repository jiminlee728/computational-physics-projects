# Critical phenomena, universality and real-space renormalization in the Ising model

Central question: why do microscopically different systems behave alike near
a continuous phase transition, and how does coarse-graining reveal scale invariance and universality?

## Physical motivation

The two-dimensional Ising model is the simplest system with a continuous phase transition and an exact solution. That
combination makes it the natural place to learn how critical behaviour is measured: every number obtained from a
simulation can be compared with Onsager, Yang, Kaufman or Ferdinand and Fisher, and the methods (finite-size scaling,
autocorrelation analysis, block spins) carry over unchanged to models that have no exact solution.

## Mathematical model

$H = -J\sum_{\langle ij\rangle}s_is_j - h\sum_is_i$ on $L\times L$ periodic square lattices, $J = k_B = 1$, canonical ensemble. Exact results used only
for comparison: $T_c = 2/\ln(1+\sqrt2)$, Onsager's energy, Yang's magnetization, Kaufman's finite-lattice partition
function, exponents $\beta = 1/8$, $\gamma = 7/4$, $\nu = 1$, $\eta = 1/4$, $\alpha = 0$ (log). Details: `theory.md`, `derivation.md`.

## Numerical approach

Metropolis (random site order) and Wolff cluster updates in Numba; exact enumeration up to $4\times4$; integrated
autocorrelation times with Sokal's window, blocking and jackknife errors; single-histogram reweighting; Binder
cumulant crossings and finite-size scaling at $T_c$ with weighted fits and bootstrap; majority-rule block spins and
Monte Carlo RG matching. `writeup.md` describes every experiment and the analysis choices, which were fixed
before the production run, and records the two production runs that preceded the reported one.

## Installation and reproduction

```
pip install -r requirements.txt          # numpy, scipy, numba, matplotlib, pytest
python src/run_all.py                    # all experiments, figures, 19 checks -> results/  (about 35 min on 2 cores)
pytest -q tests                          # unit tests
python validation/check_independent.py   # Kaufman finite-lattice comparison (needs results/)
python validation/sweep_ergodicity_analysis.py 3   # reducibility of the fixed-order sweep
node validation/js_core_check.js         # browser engine vs Python reference values
python notebooks/build_notebook.py       # writes notebooks/main.ipynb
```

`interactive/interactive_lab.html` runs in a browser without a server: lattice up to $256\times256$, temperature, field,
algorithm, sweeps per frame, block-spin level and initial state.

## Selected results

From `results/` of the third full run, all 19 checks passed:

- Exact enumeration and Boltzmann histograms reproduced (largest deviation $2.85\sigma$; histogram $p \ge 0.03$).
- Critical slowing down: Metropolis $\tau(|m|) \propto L^{z}$ with $z = 2.04 \pm 0.10$; Wolff $\tau \approx 1$-2 sweeps up to $L = 128$.
- $T_c$ from Binder crossings: $2.2668 \pm 0.0009$ for $L = 64, 128$ (exact 2.26919).
- $\gamma/\nu = 1.7519 \pm 0.0019$, $\beta/\nu = 0.1243 \pm 0.0012$; specific heat slope against $\ln L$ $0.499 \pm 0.011$ (exact 0.4945).
- Block-spin RG: unstable fixed point at $T^* = 2.2690$, eigenvalue $\lambda = 1.99$-$2.00$, so $\nu = 1.00$-$1.01$.

Weak points, discussed in `writeup.md`: $1/\nu$ from Binder slopes is $0.82 \pm 0.08$; Metropolis runs at $L = 128$ are marginal
relative to their autocorrelation time.

## Validation

19 project checks (`results/checks.json`), an independent comparison with Kaufman's exact finite-lattice
solution, and a comparison of the browser engine with Python. Two earlier full runs failed one check each; their
diagnosis and the changes made are in `writeup.md`.

## Limitations

Lattices up to $128\times128$; statistical errors of the scaling fits do not include corrections to scaling; RG matching with
two observables, no renormalized couplings; one model (universality is discussed, not tested). See `writeup.md`.

## Files

`theory.md`, `derivation.md`, `writeup.md` (methods, results, development record), `solutions.md` (notebook exercises),
`references.bib`, `report/technical_report.pdf`, `src/`, `tests/`, `configs/`, `validation/`, `notebooks/`, `interactive/`,
`figures/`, `results/`.

## References

Onsager (1944); Yang (1952); Kaufman (1949); Ferdinand and Fisher (1969); Metropolis et al. (1953); Wolff (1989);
Binder (1981); Fisher and Barber (1972); Kadanoff (1966); Wilson (1971); Swendsen (1979); Sokal (1997); Salas and Sokal
(2000); Newman and Barkema (1999); Landau and Binder (2014). Full list in `references.bib`.
