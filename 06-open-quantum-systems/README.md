# Decoherence, dissipation and entanglement dynamics in open quantum systems

Central question: how does interaction with an environment modify quantum
dynamics, destroy coherence, and change the entanglement of a quantum system?

## Physical motivation

A qubit coupled to its surroundings loses energy and phase information. Seen from the qubit alone, this is an
irreversible evolution of its density matrix. The project builds that description, the Lindblad master equation, from
its structural requirements (trace preservation and complete positivity), tests it on the standard single-qubit
processes and on two-qubit entanglement, and then examines an exactly solvable environment with memory for which the
Lindblad form does not apply.

## Mathematical model

$\dot\rho = -i[H,\rho] + \sum_k\gamma_k(L_k\rho L_k^\dagger - \frac12\{L_k^\dagger L_k,\rho\})$ with $\hbar = 1$, $|0\rangle$ = ground, $\sigma_- = |0\rangle\langle1|$, amplitude damping
($L = \sigma_-$, rate $\gamma_1$) and dephasing ($L = Z$, rate $\gamma_\phi$), so that $1/T_2 = \gamma_1/2 + 2\gamma_\phi$. Drive in the rotating frame:
$H = -\frac\Delta2Z + \frac\Omega2X$. The non-Markovian extension is the resonant Lorentzian reservoir with one excitation.
Details: `theory.md`, `derivation.md`.

## Numerical approach

The generator is built as a $d^2\times d^2$ matrix by column-stacking vectorization and propagated exactly with the
matrix exponential; RK4 is used for time-dependent rates and as a cross-check. Complete positivity is tested on the map
through the spectrum of its Choi matrix; states are never clipped or renormalized. Entanglement is measured by the
Wootters concurrence. The non-Markovian model is solved exactly, by a pseudomode embedding and by a time-local master
equation. QuTiP's `mesolve` serves as an external comparison. `writeup.md` lists the code and every experiment.

## Installation and reproduction

```
pip install -r requirements.txt          # numpy, scipy, matplotlib, qutip (comparison only), pytest
python src/run_all.py                    # experiments, figures and 24 checks -> results/  (about 20 s)
pytest -q tests                          # unit tests
python validation/check_independent.py   # independent checks (needs results/)
python validation/js_core_check.py       # browser engine vs Python (needs node)
python notebooks/build_notebook.py       # writes notebooks/main.ipynb
```

`interactive/interactive_lab.html` is self-contained and runs in a browser without a server.

## Selected results

All 24 checks passed in the full run. Values below are from `results/`.

- Amplitude damping, dephasing and the $T_2$ relation agree with closed forms to $10^{-15}$; QuTiP agrees to $2\times10^{-10}$.
- Driven qubit: steady excited population equals the optical Bloch value (0.4975 for $\Omega = 2$, $\gamma_1 = 0.2$) and stays
  below 1/2 for any drive.
- Two qubits: for $\sqrt{0.2}|00\rangle + \sqrt{0.8}|11\rangle$ under local damping the concurrence vanishes at $t = 0.695$ (grid
  step 0.005), against $t_{\rm ESD} = \ln 2/\gamma_1 = 0.693$, while the mutual information decays smoothly.
- A generator with a negative rate gives Choi eigenvalues down to $-1.21$; the violation is reported, not repaired.
- Lorentzian reservoir at strong coupling: population revival to 0.123, BLP measure 0.123, intermediate maps not
  completely positive (Choi eigenvalue $-2.04$) while every full map is.

Discussion of all results: `writeup.md`.

## Validation

24 project checks (`results/checks.json`), three independent routes in `validation/` (optical Bloch ODE,
quantum-jump trajectories, Laplace inversion), and a comparison of the browser engine with the Python code.

## Limitations

Given (not derived) Lindblad generators; zero-temperature baths except one thermal example; one exactly solvable
non-Markovian model; concurrence reliable to about $10^{-8}$ for rank-deficient states. See `writeup.md`.

## Files

`theory.md`, `derivation.md`, `writeup.md` (methods, results, development record), `solutions.md` (notebook exercises),
`references.bib`, `report/technical_report.pdf`, `src/`, `tests/`, `configs/`, `validation/`, `notebooks/`, `interactive/`,
`figures/`, `results/`.

## References

Gorini, Kossakowski and Sudarshan (1976); Lindblad (1976); Choi (1975); Wootters (1998); Yu and Eberly (2004, 2009);
Breuer and Petruccione (2002); Garraway (1997); Breuer, Laine and Piilo (2009); Rivas, Huelga and Plenio (2010);
Johansson, Nation and Nori (2012, 2013). Full list in `references.bib`.
