# Decoherence, dissipation and entanglement dynamics in open quantum systems

In my QM classes everything was a closed system with unitary evolution. But every real qubit leaks: it loses energy
and phase to whatever it's touching, and from the qubit's point of view that's an irreversible evolution of its
density matrix. I wanted to understand how that works, and especially what happens to entanglement between two qubits
when each one decoheres on its own.

So I built the Lindblad master equation from what it has to satisfy (trace preservation and complete positivity),
tested it on the standard single-qubit processes and on two-qubit entanglement, and then looked at an exactly
solvable environment with memory, where the Lindblad form doesn't work anymore.

## Model

$\dot\rho = -i[H,\rho] + \sum_k\gamma_k(L_k\rho L_k^\dagger - \frac12\{L_k^\dagger L_k,\rho\})$ with $\hbar = 1$, $|0\rangle$ = ground,
$\sigma_- = |0\rangle\langle1|$, amplitude damping ($L = \sigma_-$, rate $\gamma_1$) and dephasing ($L = Z$, rate $\gamma_\phi$), so that
$1/T_2 = \gamma_1/2 + 2\gamma_\phi$. Drive in the rotating frame: $H = -\frac\Delta2Z + \frac\Omega2X$. For the non-Markovian
part I use the resonant Lorentzian reservoir with one excitation. Details are in `theory.md` and `derivation.md`.

## What I did

I build the generator as a $d^2\times d^2$ matrix (column-stacking vectorization) and propagate exactly with the matrix
exponential; RK4 handles time-dependent rates and doubles as a cross-check. I test complete positivity on the map
itself, through the spectrum of its Choi matrix, and I never clip or renormalize states. Entanglement is the Wootters
concurrence. The non-Markovian model I solve three ways: exactly, with a pseudomode embedding, and with a time-local
master equation. QuTiP's `mesolve` is there as an outside comparison. `writeup.md` lists the code and every
experiment.

## Running it

```
pip install -r requirements.txt          # numpy, scipy, matplotlib, qutip (comparison only), pytest
python src/run_all.py                    # experiments, figures and 24 checks -> results/  (about 20 s)
pytest -q tests                          # unit tests
python validation/check_independent.py   # independent checks (needs results/)
python validation/js_core_check.py       # browser engine vs Python (needs node)
```

`interactive/interactive_lab.html` is self-contained and runs in a browser without a server.

## Results

All 24 checks passed in the full run. Values are from `results/`.

- Amplitude damping, dephasing and the $T_2$ relation agree with closed forms to $10^{-15}$; QuTiP agrees to $2\times10^{-10}$.
- Driven qubit: the steady excited population matches the optical Bloch value (0.4975 for $\Omega = 2$, $\gamma_1 = 0.2$)
  and stays below 1/2 no matter how hard you drive.
- Two qubits: for $\sqrt{0.2}|00\rangle + \sqrt{0.8}|11\rangle$ under local damping the concurrence hits zero at $t = 0.695$
  (grid step 0.005), against $t_{\rm ESD} = \ln 2/\gamma_1 = 0.693$, while the mutual information decays smoothly. So the
  entanglement dies in finite time but the correlations don't.
- A generator with a negative rate gives Choi eigenvalues down to $-1.21$. I report that as a violation instead of
  patching it.
- Lorentzian reservoir at strong coupling: the population revives to 0.123, BLP measure 0.123, and the intermediate
  maps are not completely positive (Choi eigenvalue $-2.04$) even though every full map is.

All the discussion is in `writeup.md`.

## Checks

24 checks in `results/checks.json`, three independent routes in `validation/` (optical Bloch ODE, quantum-jump
trajectories, Laplace inversion), and a comparison of the browser engine with the Python code.

## Limitations

The Lindblad generators are given, not derived; baths are at zero temperature except for one thermal example; only
one exactly solvable non-Markovian model; and the concurrence is only reliable to about $10^{-8}$ for rank-deficient
states. See `writeup.md`.

## Files

`theory.md`, `derivation.md`, `writeup.md` (what I did, results, what went wrong), `solutions.md` (answers to the
notebook exercises), `references.bib`, `report/technical_report.pdf`, `src/`, `tests/`, `configs/`, `validation/`, `notebooks/`, `interactive/`,
`figures/`, `results/`.

## References

Gorini, Kossakowski and Sudarshan (1976); Lindblad (1976); Choi (1975); Wootters (1998); Yu and Eberly (2004, 2009);
Breuer and Petruccione (2002); Garraway (1997); Breuer, Laine and Piilo (2009); Rivas, Huelga and Plenio (2010);
Johansson, Nation and Nori (2012, 2013). Full list in `references.bib`.
