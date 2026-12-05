# Open quantum systems project: what I did and what I found

These are my notes for the project, written after the final run. The physics is in `theory.md` and the derivations
in `derivation.md`.

## Setup

### Code

| file | content |
|---|---|
| `src/lindblad.py` | operators and conventions, vectorization, Lindblad right-hand side and Liouvillian, exact propagation (`expm`), RK4 with an optional time-dependent rate, steady state, purity, entropy, Bloch vector, partial trace, concurrence, fidelity, Choi matrix, channel diagnostics, Kraus reconstruction, standard Kraus channels |
| `src/nonmarkov.py` | Lorentzian reservoir: exact amplitude $G(t)$ and its derivative, time-local rate, exact map, pseudomode embedding, TCL integration, channel and intermediate-map superoperators, trace distance and BLP measure |
| `src/experiments.py` | experiments E1 to E7 (below) and the QuTiP comparison |
| `src/run_all.py` | runs the experiments, writes `results/`, evaluates 24 checks (thresholds are in the code) |
| `src/figures.py` | seven figures |
| `src/interface.py` | two functions (`evolve`, `concurrence`) that the tests call |
| `validation/check_independent.py` | three checks that import nothing from `src/` |
| `validation/js_core_check.py` | the browser engine against the Python code |
| `interactive/` | browser engine (`lab_core.js`) and the page |

The simulator itself is plain NumPy and SciPy. I only use QuTiP (version in `results/experiment_results/numerics.json`)
as an outside comparison, imported inside a try block. If it's missing, the comparison check records NaN and fails
instead of being quietly skipped.

**Propagation.** For a time-independent generator, `evolve` computes $P = e^{\mathcal L\,\Delta t}$ once for a uniform time grid and
applies it repeatedly; for a non-uniform grid it computes $e^{\mathcal Lt}$ directly at each time. The error is round-off accumulated over the
grid, about $10^{-15}$ per step. I use RK4 for the time-dependent rate of the non-Markovian model and as a cross-check of
`expm`, and I measure its order instead of assuming it.

**No fixing up states.** I made a rule that no function clips eigenvalues, renormalizes traces or symmetrizes a state after evolution.
`entropy` raises an error for a matrix with an eigenvalue below $-10^{-10}$; `kraus_from_choi` raises for a Choi matrix
that is not positive. The only symmetrization, $\frac12(C + C^\dagger)$ before `eigvalsh`, removes round-off antisymmetry from an
exactly Hermitian matrix and is applied to the Choi matrix of the map, not to states.

### Experiments

| | content | main parameters |
|---|---|---|
| E1 | amplitude damping of a mixed state with coherence: populations, coherence, Kraus map, RK4, QuTiP, $T_1$ fit, purity and entropy | $\gamma_1 = 1$, $\omega = 5$, $t \le 6$ |
| E2 | dephasing with damping: Ramsey signal, $T_2$ fitted from the coherence envelope | $\gamma_1 \in \{0.2, 0.5, 1\}$, $\gamma_\phi \in \{0, 0.1, 0.3, 1\}$ |
| E3 | driven qubit: six $(\Omega, \Delta, \gamma_1, \gamma_\phi)$ cases, closed-system Rabi formula, steady state, Liouvillian spectrum, QuTiP | $t \le 30$, 1501 points |
| E4 | two qubits: $\Phi^+$ under local dephasing; $\alpha\|00\rangle + \beta\|11\rangle$ under local damping for $\|\alpha\|^2 = 0.2, 0.5, 0.8$; concurrence, mutual information, reduced purity and entropy | $\gamma_1 = 1$, $\gamma_\phi = 0.25$, 801 points |
| E5 | channels: Choi spectrum, trace preservation and Kraus reconstruction for four valid generators at four times, and a generator with $\gamma = -0.3$ | $t \in \{0.1, 0.5, 1, 3\}$ |
| E6 | Lorentzian reservoir, weak ($\gamma_0 = 1$, $\lambda = 10$) and strong ($\gamma_0 = 1$, $\lambda = 0.2$) coupling: exact, pseudomode (two and three mode levels), TCL by RK4, rate, Choi of $\Phi(t)$ and $\Phi(t, t-0.05)$, BLP | $t \le 15$ |
| E7 | numerics: RK4 order against `expm`, superoperator against matrix form, QuTiP on a random three-level generator | 50 to 800 steps |

All parameters are in `configs/default.json`. Randomness only comes in through the seeded random states and generators of
E7 and the unit tests.

### Checks

`src/run_all.py` evaluates 24 checks. I set the thresholds from the expected size of round-off, discretization or
formula limitations before the final run, and didn't change any of them afterwards.

* **Closed forms, at round-off level ($10^{-12}$ to $10^{-10}$):** amplitude damping, Kraus equivalence, $T_1$ and $T_2$ fits,
  closed-system Rabi formula and purity, steady state, Liouvillian spectrum, trace preservation, Kraus from Choi,
  partial trace, pseudomode.
* **Looser where the method limits accuracy:** concurrence $10^{-8}$ (dephasing) and $10^{-7}$ (damping, rank-deficient states,
  derivation.md, Section 6); QuTiP $10^{-8}$ (its adaptive integrator at rtol $10^{-11}$); TCL by RK4 $10^{-8}$; sudden-death
  time within one grid step.
* **Structural:** all valid maps have Choi eigenvalues $\ge -10^{-12}$; the negative-rate map has a Choi eigenvalue below
  $-10^{-6}$; RK4 order $\ge 3.9$; $T_2 \le 2T_1$ in every case; the strong-coupling run shows negative rates, BLP $> 0$, a
  non-CP intermediate map and a CP full map, and the weak-coupling run shows none of these.

I only integrate the TCL equation in the weak-coupling regime. At strong coupling $\gamma(t)$ diverges where $G(t) = 0$,
and integrating through the poles would test the integrator's handling of singularities rather than the physics. For
strong coupling I use the exact solution and the pseudomode instead, which agree to $10^{-15}$.

### Independent cross-checks

`validation/check_independent.py` has three checks that share no code with `src/`:

1. the optical Bloch equations, three real ODEs for $(x, y, z)$ integrated by DOP853, for all six driven cases;
2. quantum-jump trajectories (4000, $dt = 0.002$), whose average must match the recorded excited population within
   4.5 standard errors at every time (about 5000 comparisons, so the expected maximum of $|z|$ is near 4);
3. Talbot inversion of $\hat G(s)$ at 30 digits for the non-Markovian amplitude.

I also tested `src/interface.py` with random generators and states, against a real-valued ODE form of the Lindblad
equation and a 40-digit concurrence. To make sure that test actually catches things, I broke the engine on purpose six
different ways and checked it fails every time (wrong anticommutator sign, missing factor 1/2, $L\otimes L$ for $\bar L\otimes L$, wrong commutator
sign, Euler instead of exact propagation, concurrence without spin flip). Fun fact: the $L\otimes L$ error is only caught because the
random generators use complex jump operators. With real ones it would have slipped through.

### Things that went wrong

I hit these while writing the code, before the final run. Most of them are mistakes I'd expect anyone writing a
simulator like this to make at least once.

1. **Basis convention.** An early version of mine used $\sigma_-$ written as $|1\rangle\langle0|$ while describing $|0\rangle$ as the excited state in
   a comment; so the operator was actually raising the energy in the code's own labeling. I fixed $|0\rangle$ = ground
   everywhere and rederived the sign of the coherence rotation ($e^{+i\omega t}$ for $H = -\frac\omega2Z$). My analytic
   reference in the tests had the opposite sign at first too, and I fixed it the same way.
2. **Non-linear "exact" map.** My first exact solution of the non-Markovian model set $\rho_{00}(t) = 1 - |G|^2\rho_{11}(0)$, which
   is correct for normalized inputs but not linear. Its Choi matrix, built from non-normalized basis operators, then had
   a negative eigenvalue. Written as $\rho_{00} + (1 - |G|^2)\rho_{11}$, the map is linear and its Choi matrix is positive.
3. **Concurrence precision.** A double-precision reference used for testing and the project's implementation differed by
   up to $6\times10^{-9}$ for rank-deficient states. Both were right to their precision: the square roots of zero eigenvalues
   amplify round-off. I moved the reference to 40 digits and set the tolerance to $10^{-7}$ before comparing any project result
   with it.
4. **QuTiP 5 interface.** My comparison first called `mesolve` with positional collapse operators and `qutip.Options`,
   the QuTiP 4 interface; QuTiP 5 rejects this. It now passes `c_ops` and `options` as keywords.
5. **Overflow in $G(t)$.** The $\cosh/\sinh$ form of $G$ overflows to $\infty\cdot 0$ for $\lambda t \gg 1$ (the Markov-limit unit test, $\lambda = 1000$, $t = 5$).
   $G$ is now written as a sum of decaying exponentials, which is the same function without overflow.
6. **Slow interactive page.** The first version integrated with RK4 steps of 0.005 and took about 3 s per slider movement. A
   step of at most 0.025 changes the state by less than $10^{-8}$ in the most demanding slider setting and takes about
   20 ms.

## Results

All numbers below are from the final run (`experiment_results/*.json`, `experiment_results/checks.json`,
`experiment_results/metrics.json`) and from `validation/`. The run took 20 s on two cores; 24 of 24 checks passed. Theory: theory.md; derivations: derivation.md.

### What I'm actually testing

Most results here have closed forms, so the point isn't to discover the decay laws. It's to show that a
general-purpose simulator, which knows nothing about those forms, reproduces them to
round-off, and then to use the same simulator where closed forms are less transparent: driven dynamics, two-qubit
entanglement, the structure of maps, and the non-Markovian model. Agreement at the $10^{-15}$ level is what a correct
implementation should give; anything worse needs an explanation, and I try to give one wherever it happens.

### Amplitude damping and dephasing

For a mixed initial state with coherence ($\rho_{11} = 0.8$, $\rho_{01} = 0.3 - 0.25i$), $\gamma_1 = 1$ and $\omega = 5$, the excited population
and the coherence agree with $e^{-\gamma_1t}$ and $e^{(i\omega - \gamma_1/2)t}$ to $2.2\times10^{-16}$ and $2.0\times10^{-16}$ over $t \le 6$. The two-operator
Kraus map reproduces the Lindblad evolution to $8.9\times10^{-16}$, RK4 with 6000 steps to $7.7\times10^{-12}$, and QuTiP's `mesolve` to
$2.1\times10^{-10}$. The QuTiP difference is the largest of these and is set by its adaptive integrator at the requested
relative tolerance $10^{-11}$ accumulated over 121 output times, not by a disagreement in the equation. The trace stays 1
to $6.7\times10^{-16}$. A straight-line fit of $\ln\rho_{11}$ gives $T_1 = 1/\gamma_1$ to machine precision.

Something I didn't expect at first: purity is not monotonic. It falls from 0.985 to a minimum of 0.673 at $t = 0.70$ as the populations mix, and rises again
to 0.997 at $t = 6$ as the state approaches the pure ground state; the entropy rises from 0.044 to 0.509 and falls again
(`amplitude_damping.png`). Amplitude damping is a
non-unital channel, and for such channels purity is not a measure of how much noise has acted.

For twelve combinations of $\gamma_1 \in \{0.2, 0.5, 1\}$ and $\gamma_\phi \in \{0, 0.1, 0.3, 1\}$, $T_2$ fitted from the decay of $|\rho_{01}(t)|$ agrees
with $1/(\gamma_1/2 + 2\gamma_\phi)$ to a relative $9.5\times10^{-15}$, and $T_2 \le 2T_1$ in all cases, with equality for $\gamma_\phi = 0$
(`dephasing_T2.png`). The Ramsey signal $\langle X\rangle(t)$, detuned by 3, shows the same envelope. I implemented and checked the two processes
separately first, and the relation then holds without any adjustment, which is a direct check of the
convention $\mathcal D[Z]$ with rate $\gamma_\phi$ and $T_\phi = 1/(2\gamma_\phi)$.

### The driven, damped qubit

I ran six cases to $t = 30$ (`rabi.png`). Without dissipation, the excited population follows
$(\Omega/W)^2\sin^2(Wt/2)$ to $3.5\times10^{-14}$ and the purity stays 1 to $1.1\times10^{-13}$; at $\Delta = 1.5$ the oscillation is incomplete, as
expected. With damping, the steady excited population from the null vector of $\mathcal L$ agrees with the optical Bloch formula
to $2.2\times10^{-16}$ in all four dissipative cases:

| $\Omega$ | $\Delta$ | $\gamma_1$ | $\gamma_\phi$ | $\rho_{ee}^{\rm ss}$ |
|---|---|---|---|---|
| 2 | 0 | 0.2 | 0 | 0.49751 |
| 2 | 0 | 0.2 | 0.15 | 0.49020 |
| 2 | 1.5 | 0.2 | 0.05 | 0.31797 |
| 0.3 | 0 | 1 | 0 | 0.07627 |

Strong driving pushes $\rho_{ee}^{\rm ss}$ towards 1/2 but not past it. The transient can exceed 1/2: for $\gamma_1 = 0.2$ the
population at $t = 30$ is still 0.503, because the Rabi oscillation decays at $(\gamma_1 + \Gamma_2)/2 = 0.15$ and has not died out. The
four eigenvalues of $\mathcal L$ match $0$, $-\Gamma_2$ and $\mu_\pm$ (derivation.md, Section 5) to round-off; the oscillating pair gives the
damped Rabi frequency 1.99937 for the first damped case. For $\Omega = 0.3$, $\gamma_1 = 1$ the drive is just above the threshold
$\Omega = \gamma_1/4$ between underdamped and overdamped motion: the pair is still complex, but its frequency 0.166 is small
compared with the decay rate 0.75, and no oscillation is visible in the population.

The independent optical-Bloch ODE (three real equations, DOP853) agrees with the recorded populations of all six cases
to $2.7\times10^{-12}$, and the quantum-jump unravelling with 4000 trajectories agrees within $2.7$ standard errors at
every one of about 5000 time points (`validation/check_independent.py`).

### Entanglement

For $|\Phi^+\rangle$ under local dephasing ($\gamma_\phi = 0.25$) the concurrence equals $e^{-4\gamma_\phi t} = e^{-t}$ to $2.6\times10^{-15}$. For
$\alpha|00\rangle + \beta|11\rangle$ under local amplitude damping ($\gamma_1 = 1$) the Wootters concurrence computed from the full density
matrix matches $2(1-p)|\beta|\max(0, |\alpha| - |\beta|p)$ for $|\alpha|^2 = 0.2, 0.5, 0.8$; the largest difference, $1.6\times10^{-11}$, is
for $|\alpha|^2 = 0.8$ (`entanglement.png`).

For $|\alpha|^2 = 0.2$ the concurrence vanishes at a finite time. The first grid point with $C = 0$ is $t = 0.695$; the formula
gives $t_{\rm ESD} = \ln 2 = 0.6931$, and the grid step is 0.005, so the two agree to within one step. Over the same interval
each coherence decays as a plain exponential, and the mutual information falls smoothly through $t_{\rm ESD}$ without any
feature there. What dies at $t_{\rm ESD}$ is the entanglement, not the correlations: after that time the state is
separable but still classically correlated. For $|\alpha|^2 \ge 0.5$ the concurrence remains positive at all finite times,
as the formula requires.

The reduced state of $|\Phi^+\rangle$ is $I/2$ to round-off, with entropy $\ln 2 = 0.693147$, and the partial trace of a product
state returns its factors to $10^{-16}$. The reduced entropy of qubit A for $|\alpha|^2 = 0.2$ rises before it falls: as the
excited component decays, the reduced state first becomes more mixed, and only later approaches the pure ground state.

The accuracy limit of the concurrence is visible in these numbers. For states of rank less than four, $\rho\tilde\rho$ has
zero eigenvalues whose square roots amplify round-off from $10^{-16}$ to about $10^{-8}$. The observed errors ($10^{-11}$) are well
inside that bound for these states, but the bound, not the observed error, is what a user should rely on.

### Complete positivity

The Choi matrices of the maps $e^{\mathcal Lt}$ for four valid generators (amplitude damping, dephasing, depolarizing, thermal, each
with a drive), at $t = 0.1, 0.5, 1, 3$, all have non-negative spectra; the smallest eigenvalue is $+7.9\times10^{-10}$ (amplitude
damping at $t = 0.1$, where the map is close to the identity and the Choi matrix is close to rank one). Kraus operators reconstructed from the Choi matrix reproduce
each map to $10^{-15}$ and satisfy completeness to $1.3\times10^{-15}$. All four maps preserve the trace to $2.2\times10^{-16}$
(`complete_positivity.png`).

A generator with $\gamma = -0.3$ is not of Lindblad form. Its maps preserve the trace exactly, as the algebra says they
must, but their Choi matrices have negative eigenvalues: $-0.030$ at $t = 0.1$, $-0.34$ at $t = 1$ and $-1.21$ at $t = 3$. The
first number agrees with the first-order estimate $|\gamma|t = 0.03$ (derivation.md, Section 2). Applied to a state, the
same map produces a matrix with eigenvalue $-0.33$ at $t = 1$. I report this as a violation instead of clipping the
eigenvalue, and `entropy` refuses such a matrix.

### The non-Markovian extension

I kept this part separate from the Markovian core and checked it independently of the Lindblad code. In the weak-coupling regime ($\gamma_0 = 1$, $\lambda = 10$) the exact solution, the pseudomode embedding (two and three mode
levels) and RK4 integration of the time-local master equation agree to $3\times10^{-15}$, $1\times10^{-15}$ and $8\times10^{-15}$. The rate
$\gamma(t)$ starts at 0, rises within about $1/\lambda$, and stays positive (its smallest grid value, 0.22, is at the first time step).
The population is indistinguishable from $e^{-\gamma_0t}$ on the scale of `non_markovian.png`, and the BLP measure is zero.

In the strong-coupling regime ($\lambda = 0.2$) the excited population falls to zero at $t \approx 6.3$ and revives to 0.123
at $t = 10.48$. Exact solution and pseudomode agree to $2.4\times10^{-15}$. The time-local rate is negative on 28 % of the
grid and diverges at the zeros of $G(t)$; the grid minimum of $-121$ only reflects how close a grid point happens to fall
to a pole, which is why I only integrated the TCL equation for weak coupling. The trace distance between the evolved
$|1\rangle$ and $|0\rangle$ increases during the revival, giving a BLP measure of 0.123. The full map $\Phi(t)$ remains completely
positive (smallest Choi eigenvalue $-2.8\times10^{-16}$, round-off), while the intermediate map $\Phi(t, t - 0.05)$ has a Choi
eigenvalue as low as $-2.04$ during the revival: the dynamics is physical but not CP-divisible. This was my favourite result of the project. A Talbot inversion of
$\hat G(s)$ at 30 digits reproduces the recorded population in both regimes to $2\times10^{-16}$.

### Numerical method

RK4 against the exact propagator over $t = 3$ for a random generator: errors from $1.1\times10^{-7}$ ($n = 50$) to $1.6\times10^{-12}$
($n = 800$), observed orders 4.08, 4.04, 4.02, 4.01 (`rk4_convergence.png`). The superoperator and the matrix form of
the generator agree to $1.6\times10^{-15}$ for a random operator, and QuTiP 5.3.1 agrees on a random three-level generator to
$1.4\times10^{-12}$.

### Limitations

* I take the Markovian generators as given instead of deriving them from a system-bath model, so the regime of
  validity of each (weak coupling, broad bath, secular approximation) is assumed, not tested.
* Only zero-temperature baths except for the thermal channel example; constant rates.
* The non-Markovian model is a single exactly solvable case with one excitation. Its conclusions about
  CP-divisibility and information backflow are specific to it, although the diagnostics are general.
* Concurrence is reliable to about $10^{-8}$ for rank-deficient states, whatever the observed agreement.
* The interactive page integrates with RK4 at steps up to 0.025; its numbers differ from the Python results by up to
  about $10^{-8}$ in its most demanding settings (`validation/js_core_check.json`).
