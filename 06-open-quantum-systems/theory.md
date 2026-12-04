# Theory: decoherence, dissipation and entanglement dynamics in open quantum systems

## 1. The question

An isolated quantum system evolves unitarily: purity is conserved, superpositions keep their phases, and entanglement
between subsystems persists. Real qubits are not isolated. They exchange energy with their surroundings and become
correlated with them, and observed from the system alone this looks like irreversible decay of populations,
loss of phase coherence and loss of entanglement. The project asks how these processes are described, what structure
any physically valid description must have, and what the standard model of them, the Lindblad master equation, can
and cannot capture.

## 2. Density matrices

A state of a system that may be correlated with something else is described by a density matrix $\rho$: Hermitian,
positive semidefinite, with $\mathrm{Tr}\rho = 1$. Expectation values are $\langle A\rangle = \mathrm{Tr}(A\rho)$. A pure state has
$\rho = |\psi\rangle\langle\psi|$ and purity $\mathrm{Tr}\rho^2 = 1$; otherwise $\mathrm{Tr}\rho^2 < 1$, down to $1/d$ for the maximally mixed state.
The von Neumann entropy $S = -\mathrm{Tr}\rho\ln\rho$ is zero for pure states and at most $\ln d$.

For a qubit, $\rho = \frac12(I + \vec r\cdot\vec\sigma)$ with Bloch vector $|\vec r| \le 1$. Pure states lie on the sphere, mixed
states inside. This project uses the Fock basis, $|0\rangle$ = ground and $|1\rangle$ = excited, the lowering operator
$\sigma_- = |0\rangle\langle1|$ and the usual Pauli $Z = \mathrm{diag}(1, -1)$, so $\langle Z\rangle = +1$ in the ground state and a bare qubit
of frequency $\omega$ has $H = -\frac{\omega}{2}Z$.

For two subsystems, the reduced state of $A$ is the partial trace $\rho_A = \mathrm{Tr}_B\,\rho_{AB}$. It is the only
state that gives correct predictions for all measurements on $A$ alone. If $\rho_{AB}$ is pure and entangled, $\rho_A$ is mixed.
Decoherence is this mechanism with the environment playing the part of $B$.

## 3. Quantum channels

A physical evolution of the system over a time interval, given that it starts uncorrelated with its environment,
is a linear map $\mathcal E$ on density matrices that is

* **trace preserving**: $\mathrm{Tr}\,\mathcal E(\rho) = \mathrm{Tr}\rho$;
* **completely positive (CP)**: $\mathcal E\otimes\mathrm{id}_n$ maps positive operators to positive operators for every $n$.

Positivity alone is not enough. The system may be entangled with a spectator that does not evolve, and the joint state
must remain a state. Transposition is the standard example of a positive but not CP map. Choi's theorem gives a
finite test: $\mathcal E$ is CP if and only if its Choi matrix $C = \sum_{ij}|i\rangle\langle j|\otimes\mathcal E(|i\rangle\langle j|)$ is positive
semidefinite. Equivalently, $\mathcal E(\rho) = \sum_k K_k\rho K_k^\dagger$ with Kraus operators satisfying $\sum_k K_k^\dagger K_k = I$
(Kraus 1983). The project checks CP at the level of the map, through the Choi spectrum, and never by clipping
eigenvalues of evolved states.

## 4. The Lindblad master equation

If the channels $\mathcal E_t$ form a continuous semigroup, $\mathcal E_{t+s} = \mathcal E_t\mathcal E_s$, each of them CP and trace preserving, then
the generator must have the form (Gorini, Kossakowski and Sudarshan 1976; Lindblad 1976)
$$\frac{d\rho}{dt} = -\frac{i}{\hbar}[H, \rho] + \sum_k \gamma_k\left(L_k\rho L_k^\dagger - \tfrac12\{L_k^\dagger L_k, \rho\}\right),\qquad \gamma_k \ge 0.$$
$H$ is Hermitian (it may include environment-induced shifts), $L_k$ are jump operators and $\gamma_k$ their rates. The
condition $\gamma_k \ge 0$ is exactly what makes every $\mathcal E_t$ completely positive. The project uses $\hbar = 1$ and this sign
and normalization convention throughout; QuTiP's convention is the same with collapse operators $C_k = \sqrt{\gamma_k}L_k$.

The semigroup property is the Markov approximation. It holds when the environment forgets the system faster than
anything the system does: weak coupling, a reservoir with a broad spectrum, and the rotating-wave approximation (Breuer
and Petruccione 2002, Ch. 3).

### 4.1 Amplitude damping: $T_1$

With $L = \sigma_-$ at rate $\gamma_1$, energy leaks to a zero-temperature bath. The excited population decays as
$e^{-\gamma_1 t}$, and the coherence $\rho_{01}$ decays as $e^{-\gamma_1 t/2}$ while rotating at $\omega$ (derivation.md, Section 3). The
energy relaxation time is $T_1 = 1/\gamma_1$. The same map has two Kraus operators,
$K_0 = |0\rangle\langle0| + \sqrt{1-p}\,|1\rangle\langle1|$ and $K_1 = \sqrt p\,|0\rangle\langle1|$, with $p = 1 - e^{-\gamma_1 t}$.

### 4.2 Pure dephasing and $T_2$

With $L = Z$ at rate $\gamma_\phi$, populations are untouched and coherences decay as $e^{-2\gamma_\phi t}$. Physically this is random
fluctuation of the qubit frequency. Define $T_\phi = 1/(2\gamma_\phi)$. With both processes,
$$\frac{1}{T_2} = \frac{1}{2T_1} + \frac{1}{T_\phi},$$
so $T_2 \le 2T_1$, with equality without pure dephasing. Experiments measure $T_2$ by Ramsey or echo sequences; this
project uses the Ramsey signal, $\langle X\rangle(t)$ after preparing $|+\rangle$.

### 4.3 Driven, damped qubit

A resonant or detuned drive in the rotating frame gives $H = -\frac{\Delta}{2}Z + \frac{\Omega}{2}X$. Without dissipation the excited
population oscillates as $(\Omega/W)^2\sin^2(Wt/2)$ with $W = \sqrt{\Omega^2 + \Delta^2}$ (Rabi). With $T_1$ and $T_2$ the oscillation is damped,
and the qubit approaches a mixed steady state, the optical Bloch equations' saturation result
$$\rho_{ee}^{\rm ss} = \frac12\frac{s}{1+s},\qquad s = \frac{\Omega^2\,\Gamma_2}{\Gamma_1(\Delta^2 + \Gamma_2^2)},\qquad \Gamma_1 = \gamma_1,\ \Gamma_2 = \frac{\gamma_1}{2} + 2\gamma_\phi.$$
Even a strong drive cannot invert the population: $\rho_{ee}^{\rm ss} < 1/2$ (derivation.md, Section 5).

## 5. Entanglement and its decay

A two-qubit state is separable if it is a mixture of product states, and entangled otherwise. For two qubits
the concurrence (Wootters 1998) is an entanglement monotone that is zero exactly for separable states:
$C = \max(0, \lambda_1 - \lambda_2 - \lambda_3 - \lambda_4)$, where $\lambda_i$ are the square roots, in decreasing order, of the eigenvalues of
$\rho\,(Y\otimes Y)\rho^*(Y\otimes Y)$. Bell states have $C = 1$.

Local noise acting independently on each qubit destroys entanglement in two qualitatively different ways (Yu and Eberly
2004, 2009):

* $|\Phi^+\rangle$ under local dephasing: $C(t) = e^{-4\gamma_\phi t}$, an asymptotic decay, like the coherences.
* $\alpha|00\rangle + \beta|11\rangle$ under local amplitude damping: $C(t) = 2(1-p)|\beta|\max(0, |\alpha| - |\beta|p)$ with $p = 1 - e^{-\gamma_1 t}$.
  If $|\beta| > |\alpha|$ the concurrence reaches zero at the finite time $t_{\rm ESD} = -\gamma_1^{-1}\ln(1 - |\alpha|/|\beta|)$: entanglement sudden
  death, although every coherence still decays only exponentially.

Mutual information $I(A:B) = S_A + S_B - S_{AB}$ measures all correlations, classical and quantum. It decays smoothly
even when the concurrence dies, which shows that what disappears suddenly is only the part that cannot be
explained classically.

## 6. Beyond the Markov approximation

The Lindblad form follows from the semigroup property, not from quantum mechanics in general. When the environment
has memory, the reduced dynamics is still a family of CP maps $\Phi(t)$, but they need not compose as a semigroup. A
standard exactly solvable case is a qubit coupled resonantly to a reservoir with Lorentzian spectral density of width
$\lambda$ and strength $\gamma_0$ (Garraway 1997; Breuer and Petruccione 2002, Sec. 10.1). The excited amplitude is multiplied by
$$G(t) = e^{-\lambda t/2}\left[\cosh\frac{dt}{2} + \frac{\lambda}{d}\sinh\frac{dt}{2}\right],\qquad d = \sqrt{\lambda^2 - 2\gamma_0\lambda}.$$
The same dynamics follows from a time-local master equation with the amplitude-damping form but a time-dependent rate
$\gamma(t) = -2\,\mathrm{Re}(\dot G/G)$. For weak coupling, $\gamma_0 < \lambda/2$, $\gamma(t)$ rises quickly to about $\gamma_0$ and stays positive. For strong coupling,
$\gamma_0 > \lambda/2$, $G$ oscillates through zeros, $\gamma(t)$ becomes negative on intervals, and the population revives.

A negative rate does not make $\Phi(t)$ unphysical: the full map from $t = 0$ remains CP. What fails is CP-divisibility,
because the intermediate map $\Phi(t, s) = \Phi(t)\Phi(s)^{-1}$ is not CP. This is one standard definition of non-Markovianity (Rivas,
Huelga and Plenio 2010). Another is the Breuer-Laine-Piilo measure: the trace distance between two evolving states,
which never increases under CP maps, increases during some intervals, a flow of information back from the
environment (Breuer, Laine and Piilo 2009).

The project keeps this extension in a separate module and validates it by three independent routes (derivation.md,
Section 9). It is not used anywhere in the Markovian part.

## 7. Limitations

* All Markovian dynamics uses fixed Lindblad generators, given as input: the derivation from a microscopic model
  (Born-Markov and secular approximations) is discussed but not carried out numerically.
* Baths are at zero temperature except in the "thermal" channel example. Rates are constant.
* Only one non-Markovian model, the Lorentzian reservoir with at most one excitation, is treated.
* Concurrence in double precision is limited to about $10^{-8}$ for rank-deficient states (square roots of zero
  eigenvalues). This is a property of the formula, reported in the analysis.
* The simulator uses dense matrices, adequate for the one- and two-qubit problems here; it is not built for many qubits.
