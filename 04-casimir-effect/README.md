# Vacuum fluctuations, boundary conditions and regularization in the Casimir effect

How does a divergent zero-point energy produce a finite force? The project quantizes a massless scalar field on an
interval with Dirichlet, Neumann, mixed and periodic boundary conditions and shows numerically that the bare mode sum
diverges. It then computes the finite difference between the confined field and a same-regulated continuum. That
difference is compared under exponential, Gaussian and sharp cutoffs, Euler-Maclaurin, zeta-function continuation and
the regulator-free Abel-Plana formula. The calculation is repeated for the electromagnetic field between ideal
parallel plates, where the term-by-term mode sum, extrapolated in the cutoff, gives $-\pi^2\hbar c/(240a^4)$ to
$3\times10^{-10}$. Cancellation errors are measured in float32, float64 and 40-digit arithmetic.

## Selected results

| quantity | computed | analytic |
|---|---|---|
| Dirichlet $\Delta E\,a$ (Richardson from $\epsilon = 0.05a$) | $-0.1308996939$ | $-\pi/24 = -0.1308996939$ |
| mixed $\Delta E\,a$ | $+0.0654498469$ | $+\pi/48$ |
| cutoff convergence order (exp and Gauss, 3 bcs) | 1.9998 to 2.0012 | 2 |
| sharp cutoff, spread of $\Delta E\,a$ for $\epsilon/a \in [0.002, 0.01]$ | 185 (no limit) | none |
| float64 error at $\epsilon = 10^{-6}a$ | $2.1\times10^{-5}$ | $\approx 2^{-53}E_{\rm ref}$ |
| EM pressure $P a^4$ | $-0.0411233517$ | $-\pi^2/240$ |
| EM pressure at 1 µm | $-1.3001\times10^{-3}$ Pa | same |

## Files

| Path | Content |
|---|---|
| `theory.md` | Field as oscillators, divergence, subtraction, regularization vs continuation vs renormalization, EM plates, assumptions |
| `derivation.md` | Action to field equation, modes, canonical quantization, regulated sums, force, Euler-Maclaurin, zeta, sharp cutoff, EM plates, Abel-Plana |
| `writeup.md` | Methods, experiments E1-E8, results with numbers from `results/`, and what went wrong along the way |
| `solutions.md` | Solutions to the notebook exercises |
| `report/technical_report.pdf` | Theory, derivations and write-up in one document |
| `src/` | `casimir.py` (physics and numerics), `experiments.py`, `figures.py`, `run_all.py`, `interface.py` |
| `tests/` | 27 unit tests |
| `validation/` | Abel-Plana cross-check and JavaScript core check |
| `configs/default.json` | Parameters of the full run |
| `figures/`, `results/` | Output of the full run |
| `notebooks/main.ipynb` | Executed notebook |
| `interactive/interactive_lab.html` | Browser page; every value marked "computed" is a live mode sum |

## Reproducing

```
pip install -r requirements.txt
python src/run_all.py           # about 50 seconds
pytest -q tests
python validation/check_independent.py
node validation/js_core_check.js
```

Units: $\hbar = c = 1$ in the code. SI values use $\hbar c = 3.1615\times10^{-26}$ J m.

## Limitations

Free fields, ideal boundaries at all frequencies, zero temperature, infinite flat plates. Real metals (finite
plasma frequency), temperature, roughness and finite geometry are discussed in theory.md, Section 7 but not
computed. The Casimir force constrains energy differences only, not the absolute vacuum energy.

## References

Casimir (1948); Brown and Maclay (1969); Plunien, Müller and Greiner (1986); Bordag, Mohideen and Mostepanenko (2001);
Bordag et al. (2009); Milton (2001); Elizalde (2012); Jaffe (2005); Lamoreaux (1997); Mohideen and Roy (1998); Bressi
et al. (2002); Peskin and Schroeder (CRC reissue 2018 of the 1995 text). Full entries in `references.bib`.
