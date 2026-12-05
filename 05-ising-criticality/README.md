# Critical phenomena, universality and real-space renormalization in the Ising model

In stat mech class we were told that near a continuous phase transition, microscopically totally different systems
behave the same way, and that the renormalization group explains why. I wanted to actually see that happen instead of
just reading about it: measure critical exponents myself, see critical slowing down, and do block-spin coarse-graining
by hand to find the fixed point.

The 2D Ising model is the obvious place to do it. It's the simplest model with a continuous transition and it has an
exact solution, so every number I get from the simulation can be checked against Onsager, Yang, Kaufman or Ferdinand
and Fisher. And the methods (finite-size scaling, autocorrelation analysis, block spins) work the same way for models
that don't have exact solutions.

## Model

$H = -J\sum_{\langle ij\rangle}s_is_j - h\sum_is_i$ on $L\times L$ periodic square lattices, $J = k_B = 1$, canonical
ensemble. I only use exact results for comparison: $T_c = 2/\ln(1+\sqrt2)$, Onsager's energy, Yang's magnetization,
Kaufman's finite-lattice partition function, and the exponents $\beta = 1/8$, $\gamma = 7/4$, $\nu = 1$,
$\eta = 1/4$, $\alpha = 0$ (log). Details are in `theory.md` and `derivation.md`.

## What I did

Metropolis (random site order) and Wolff cluster updates in Numba, exact enumeration up to $4\times4$, integrated
autocorrelation times with Sokal's window, blocking and jackknife errors, single-histogram reweighting, Binder
cumulant crossings, finite-size scaling at $T_c$ with weighted fits and bootstrap, and majority-rule block spins with
Monte Carlo RG matching. `writeup.md` goes through every experiment and the analysis choices (which I fixed before the
big run), and also the two earlier full runs that each failed a check and what I changed.

## Running it

```
pip install -r requirements.txt          # numpy, scipy, numba, matplotlib, pytest
python src/run_all.py                    # all experiments, figures, 19 checks -> results/  (about 35 min on 2 cores)
pytest -q tests                          # unit tests
python validation/check_independent.py   # Kaufman finite-lattice comparison (needs results/)
python validation/sweep_ergodicity_analysis.py 3   # reducibility of the fixed-order sweep
node validation/js_core_check.js         # browser engine vs Python reference values
```

`interactive/interactive_lab.html` runs in a browser without a server: lattice up to $256\times256$, temperature,
field, algorithm, sweeps per frame, block-spin level and initial state.

## Results

From `results/` of the final run (all 19 checks passed):

- Exact enumeration and Boltzmann histograms reproduced (largest deviation $2.85\sigma$; histogram $p \ge 0.03$).
- Critical slowing down: Metropolis $\tau(|m|) \propto L^{z}$ with $z = 2.04 \pm 0.10$; Wolff $\tau \approx 1$-2 sweeps up to $L = 128$.
- $T_c$ from Binder crossings: $2.2668 \pm 0.0009$ for $L = 64, 128$ (exact 2.26919).
- $\gamma/\nu = 1.7519 \pm 0.0019$, $\beta/\nu = 0.1243 \pm 0.0012$; specific heat slope against $\ln L$ $0.499 \pm 0.011$ (exact 0.4945).
- Block-spin RG: unstable fixed point at $T^* = 2.2690$, eigenvalue $\lambda = 1.99$-$2.00$, so $\nu = 1.00$-$1.01$.

The weak spots (more in `writeup.md`): $1/\nu$ from Binder slopes is only $0.82 \pm 0.08$, and the Metropolis runs at
$L = 128$ are barely long enough compared with their autocorrelation time.

The thing that surprised me most was that a fixed-order Metropolis sweep is not ergodic at zero field. I only found
it because an exact check on small lattices failed, and it's why the sampler picks sites at random.

## Checks

19 checks in `results/checks.json`, a separate comparison with Kaufman's exact finite-lattice solution, and a
comparison of the browser engine with Python. The two earlier full runs each failed one check; what went wrong and
what I changed is in `writeup.md`.

## Limitations

Lattices only up to $128\times128$; the errors on the scaling fits don't include corrections to scaling; RG matching
with two observables and no renormalized couplings; and only one model, so universality is discussed but not
actually tested. See `writeup.md`.

## Files

`theory.md`, `derivation.md`, `writeup.md` (what I did, results, what went wrong), `solutions.md` (answers to the
notebook exercises), `references.bib`, `report/technical_report.pdf`, `src/`, `tests/`, `configs/`, `validation/`, `notebooks/`, `interactive/`,
`figures/`, `results/`.

## References

Onsager (1944); Yang (1952); Kaufman (1949); Ferdinand and Fisher (1969); Metropolis et al. (1953); Wolff (1989);
Binder (1981); Fisher and Barber (1972); Kadanoff (1966); Wilson (1971); Swendsen (1979); Sokal (1997); Salas and Sokal
(2000); Newman and Barkema (1999); Landau and Binder (2014). Full list in `references.bib`.
