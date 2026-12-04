---
title: "Decoherence, dissipation and entanglement dynamics in open quantum systems"
subtitle: "Project write-up"
---


# Theory: decoherence, dissipation and entanglement dynamics in open quantum systems

## The question

An isolated quantum system evolves unitarily: purity is conserved, superpositions keep their phases, and entanglement
between subsystems persists. Real qubits are not isolated. They exchange energy with their surroundings and become
correlated with them, and observed from the system alone this looks like irreversible decay of populations,
loss of phase coherence and loss of entanglement. The project asks how these processes are described, what structure
any physically valid description must have, and what the standard model of them, the Lindblad master equation, can
and cannot capture.

## Density matrices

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

## Quantum channels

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

## The Lindblad master equation

If the channels $\mathcal E_t$ form a continuous semigroup, $\mathcal E_{t+s} = \mathcal E_t\mathcal E_s$, each of them CP and trace preserving, then
the generator must have the form (Gorini, Kossakowski and Sudarshan 1976; Lindblad 1976)
$$\frac{d\rho}{dt} = -\frac{i}{\hbar}[H, \rho] + \sum_k \gamma_k\left(L_k\rho L_k^\dagger - \tfrac12\{L_k^\dagger L_k, \rho\}\right),\qquad \gamma_k \ge 0.$$
$H$ is Hermitian (it may include environment-induced shifts), $L_k$ are jump operators and $\gamma_k$ their rates. The
condition $\gamma_k \ge 0$ is exactly what makes every $\mathcal E_t$ completely positive. The project uses $\hbar = 1$ and this sign
and normalization convention throughout; QuTiP's convention is the same with collapse operators $C_k = \sqrt{\gamma_k}L_k$.

The semigroup property is the Markov approximation. It holds when the environment forgets the system faster than
anything the system does: weak coupling, a reservoir with a broad spectrum, and the rotating-wave approximation (Breuer
and Petruccione 2002, Ch. 3).

### Amplitude damping: $T_1$

With $L = \sigma_-$ at rate $\gamma_1$, energy leaks to a zero-temperature bath. The excited population decays as
$e^{-\gamma_1 t}$, and the coherence $\rho_{01}$ decays as $e^{-\gamma_1 t/2}$ while rotating at $\omega$ (derivation.md, Section 3). The
energy relaxation time is $T_1 = 1/\gamma_1$. The same map has two Kraus operators,
$K_0 = |0\rangle\langle0| + \sqrt{1-p}\,|1\rangle\langle1|$ and $K_1 = \sqrt p\,|0\rangle\langle1|$, with $p = 1 - e^{-\gamma_1 t}$.

### Pure dephasing and $T_2$

With $L = Z$ at rate $\gamma_\phi$, populations are untouched and coherences decay as $e^{-2\gamma_\phi t}$. Physically this is random
fluctuation of the qubit frequency. Define $T_\phi = 1/(2\gamma_\phi)$. With both processes,
$$\frac{1}{T_2} = \frac{1}{2T_1} + \frac{1}{T_\phi},$$
so $T_2 \le 2T_1$, with equality without pure dephasing. Experiments measure $T_2$ by Ramsey or echo sequences; this
project uses the Ramsey signal, $\langle X\rangle(t)$ after preparing $|+\rangle$.

### Driven, damped qubit

A resonant or detuned drive in the rotating frame gives $H = -\frac{\Delta}{2}Z + \frac{\Omega}{2}X$. Without dissipation the excited
population oscillates as $(\Omega/W)^2\sin^2(Wt/2)$ with $W = \sqrt{\Omega^2 + \Delta^2}$ (Rabi). With $T_1$ and $T_2$ the oscillation is damped,
and the qubit approaches a mixed steady state, the optical Bloch equations' saturation result
$$\rho_{ee}^{\rm ss} = \frac12\frac{s}{1+s},\qquad s = \frac{\Omega^2\,\Gamma_2}{\Gamma_1(\Delta^2 + \Gamma_2^2)},\qquad \Gamma_1 = \gamma_1,\ \Gamma_2 = \frac{\gamma_1}{2} + 2\gamma_\phi.$$
Even a strong drive cannot invert the population: $\rho_{ee}^{\rm ss} < 1/2$ (derivation.md, Section 5).

## Entanglement and its decay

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

## Beyond the Markov approximation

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

## Limitations

* All Markovian dynamics uses fixed Lindblad generators, given as input: the derivation from a microscopic model
  (Born-Markov and secular approximations) is discussed but not carried out numerically.
* Baths are at zero temperature except in the "thermal" channel example. Rates are constant.
* Only one non-Markovian model, the Lorentzian reservoir with at most one excitation, is treated.
* Concurrence in double precision is limited to about $10^{-8}$ for rank-deficient states (square roots of zero
  eigenvalues). This is a property of the formula, reported in the analysis.
* The simulator uses dense matrices, adequate for the one- and two-qubit problems here; it is not built for many qubits.


# Derivations

$\hbar = 1$. Basis $|0\rangle$ = ground, $|1\rangle$ = excited; $\sigma_- = |0\rangle\langle1|$, $\sigma_+ = \sigma_-^\dagger$, $Z = \mathrm{diag}(1,-1)$.
$\mathcal D[L]\rho = L\rho L^\dagger - \frac12\{L^\dagger L, \rho\}$.

## Vectorization and the Liouvillian

Stack the columns of $\rho$ into $\mathrm{vec}(\rho)\in\mathbb C^{d^2}$. For any matrices, $\mathrm{vec}(AXB) = (B^T\otimes A)\,\mathrm{vec}(X)$. Applying this term by term:
$$[H,\rho] \to (I\otimes H - H^T\otimes I)\,\mathrm{vec}\rho,\qquad L\rho L^\dagger \to (\bar L\otimes L)\,\mathrm{vec}\rho,$$
$$L^\dagger L\rho \to (I\otimes L^\dagger L)\,\mathrm{vec}\rho,\qquad \rho L^\dagger L \to ((L^\dagger L)^T\otimes I)\,\mathrm{vec}\rho,$$
using $(L^\dagger)^T = \bar L$. So $\frac{d}{dt}\mathrm{vec}\rho = \mathcal L\,\mathrm{vec}\rho$ with
$$\mathcal L = -i(I\otimes H - H^T\otimes I) + \sum_k\gamma_k\left(\bar L_k\otimes L_k - \tfrac12 I\otimes L_k^\dagger L_k - \tfrac12(L_k^\dagger L_k)^T\otimes I\right),$$
and for a time-independent generator $\mathrm{vec}\rho(t) = e^{\mathcal Lt}\mathrm{vec}\rho(0)$. Using $L\otimes L$ instead of $\bar L\otimes L$ is a common slip; it is
correct only for real $L$.

*Checks:* unit test of the vec identity; `generator_consistency` compares $\mathcal L\,\mathrm{vec}X$ with the matrix form for a random $X$.

## Trace preservation and complete positivity of the Lindblad form

**Trace.** $\mathrm{Tr}[H,\rho] = 0$ and $\mathrm{Tr}(L\rho L^\dagger) = \mathrm{Tr}(L^\dagger L\rho) = \frac12\mathrm{Tr}\{L^\dagger L, \rho\}$, so $\frac{d}{dt}\mathrm{Tr}\rho = 0$. The factor $\frac12$
is required for this cancellation.

**Complete positivity for short times.** To first order in $dt$,
$$\rho(t + dt) = K_0\rho K_0^\dagger + \sum_k K_k\rho K_k^\dagger + O(dt^2),\quad K_0 = I - iH\,dt - \tfrac12\sum_k\gamma_kL_k^\dagger L_k\,dt,\quad K_k = \sqrt{\gamma_k dt}\,L_k.$$
This is a Kraus form if and only if every $\gamma_k \ge 0$ (a negative $\gamma_k$ would need an imaginary $\sqrt{\gamma_k dt}$). The
composition of CP maps is CP, so $e^{\mathcal Lt}$ is CP for all $t$. A negative rate makes the Choi matrix of
$e^{\mathcal L\,dt}$ acquire a negative eigenvalue of order $|\gamma|dt$. Experiment E5 shows this for $\gamma = -0.3$.

**Choi matrix.** For $\mathcal E$ with superoperator $E$, $C = \sum_{ij}|i\rangle\langle j|\otimes\mathcal E(|i\rangle\langle j|)$. Choi's theorem: $\mathcal E$ is CP iff
$C \ge 0$, and then $C = \sum_k |v_k\rangle\langle v_k|$ with $v_k = \sqrt{\mu_k}\times$(eigenvector), reshaped, gives Kraus operators. Trace
preservation is $\mathrm{Tr}_2 C = I$. The code builds $C$, reports its smallest eigenvalue, and reconstructs Kraus operators
only if it is non-negative (`kraus_from_choi` raises otherwise).

## Amplitude damping

$L = \sigma_-$, $L^\dagger L = |1\rangle\langle1|$, $H = -\frac\omega2Z$. Component by component:
$$\dot\rho_{11} = -\gamma_1\rho_{11},\qquad \dot\rho_{00} = +\gamma_1\rho_{11},\qquad \dot\rho_{01} = \big(i\omega - \tfrac{\gamma_1}{2}\big)\rho_{01}.$$
For the last: $(-i[H,\rho])_{01} = -i(H_{00} - H_{11})\rho_{01} = -i(-\omega)\rho_{01}$; $\sigma_-\rho\sigma_+$ has only a $00$ entry; and
$\{|1\rangle\langle1|, \rho\}_{01} = \rho_{01}$. Hence $\rho_{11}(t) = \rho_{11}(0)e^{-\gamma_1t}$ and $\rho_{01}(t) = \rho_{01}(0)e^{(i\omega - \gamma_1/2)t}$. The
coherence decays at half the population rate because only the excited component of the superposition decays,
and the coherence amplitude is proportional to $\sqrt{\rho_{00}\rho_{11}}$ at most.

**Kraus form.** With $p = 1 - e^{-\gamma_1t}$, the operators $K_0 = \mathrm{diag}(1, \sqrt{1-p})$ and $K_1 = \sqrt p\,|0\rangle\langle1|$ give
$\rho_{11} \to (1-p)\rho_{11}$, $\rho_{01} \to \sqrt{1-p}\,\rho_{01}$, $\rho_{00} \to \rho_{00} + p\rho_{11}$, the same as above in the frame rotating with $H$.
$K_0^\dagger K_0 + K_1^\dagger K_1 = I$.

**Purity and entropy are not monotonic.** Starting in a superposition with $\rho_{11} > \frac12$, the state first becomes more
mixed and then purifies again towards $|0\rangle$, which is pure. A non-unital channel ($\mathcal E(I) \neq I$) can increase purity.

## Dephasing and the $T_2$ relation

$L = Z$, $L^\dagger L = I$: $\mathcal D[Z]\rho = Z\rho Z - \rho$, whose diagonal is zero and whose off-diagonal is $-2\rho_{01}$. So
$\dot\rho_{01} \supset -2\gamma_\phi\rho_{01}$. The two dissipators add: $\rho_{01}(t) \propto e^{-(\gamma_1/2 + 2\gamma_\phi)t}$, so
$$\frac1{T_2} = \frac{\gamma_1}{2} + 2\gamma_\phi = \frac1{2T_1} + \frac1{T_\phi},\qquad T_\phi \equiv \frac{1}{2\gamma_\phi}.$$
Since $\gamma_\phi \ge 0$, $T_2 \le 2T_1$. Conventions differ between texts: some write the dephasing operator as $\sqrt{\gamma_\phi/2}\,Z$
or use $|1\rangle\langle1|$, which changes the numerical meaning of $\gamma_\phi$ but not the relation in terms of $T_\phi$.

## Optical Bloch equations and the steady state

Write $\rho = \frac12(I + xX + yY + zZ)$. With $H = -\frac\Delta2Z + \frac\Omega2X$, $L_1 = \sigma_-$ (rate $\gamma_1$), $L_2 = Z$ (rate $\gamma_\phi$),
and $\Gamma_2 = \gamma_1/2 + 2\gamma_\phi$:
$$\dot x = -\Gamma_2x + \Delta y,\qquad \dot y = -\Delta x - \Gamma_2y - \Omega z,\qquad \dot z = \Omega y + \gamma_1(1 - z).$$
(The $+\gamma_1(1-z)$ term relaxes $z$ to $+1$, the ground state in this convention.) Setting the derivatives to zero:
the first equation gives $x = \Delta y/\Gamma_2$; the second then gives $y = -\Omega\Gamma_2 z/(\Delta^2 + \Gamma_2^2)$; the third requires
$\Omega y = -\gamma_1(1 - z)$, i.e. $s\,z = 1 - z$. Solving,
$$z_{\rm ss} = \frac{1}{1+s},\qquad s = \frac{\Omega^2\Gamma_2}{\gamma_1(\Delta^2 + \Gamma_2^2)},\qquad \rho_{ee}^{\rm ss} = \frac{1 - z_{\rm ss}}{2} = \frac12\frac{s}{1+s}.$$
Check: $\gamma_\phi = 0$, $\Delta = 0$ gives $s = 2\Omega^2/\gamma_1^2$ and $\rho_{ee} = \Omega^2/(\gamma_1^2 + 2\Omega^2)$, the textbook resonance-fluorescence result.

**Spectrum at resonance.** For $\Delta = 0$, $x$ decouples ($\dot x = -\Gamma_2x$), and $(y, z - z_{\rm ss})$ obey a $2\times2$ linear system with
matrix $\begin{pmatrix}-\Gamma_2 & -\Omega\\ \Omega & -\gamma_1\end{pmatrix}$, whose eigenvalues are
$$\mu_\pm = -\frac{\gamma_1 + \Gamma_2}{2} \pm\sqrt{\frac{(\gamma_1 - \Gamma_2)^2}{4} - \Omega^2}.$$
Together with $-\Gamma_2$ and $0$ (the steady state) these are the four eigenvalues of $\mathcal L$. For strong drive the Rabi
oscillation decays at $(\gamma_1 + \Gamma_2)/2$, which is $3\gamma_1/4$ without pure dephasing (Torrey 1949), at frequency
$\sqrt{\Omega^2 - (\gamma_1 - \Gamma_2)^2/4}$.

*Checks:* `steady_state`, `liouvillian_spectrum`, and the independent optical-Bloch ODE in `validation/`.

## Partial trace and concurrence

$(\rho_A)_{ik} = \sum_j\rho_{(ij),(kj)}$ with the composite index $(ij) = i\,d_B + j$; in code, reshape to $(d_A, d_B, d_A, d_B)$ and contract
the second and fourth indices. For $|\Phi^+\rangle$, $\rho_A = I/2$ and $S_A = \ln 2$.

**Concurrence.** For a pure state $C = |\langle\psi|Y\otimes Y|\psi^*\rangle|$; Wootters' extension to mixed states uses the eigenvalues of
$\rho\tilde\rho$, $\tilde\rho = (Y\otimes Y)\rho^*(Y\otimes Y)$. For the Werner state $p|\Phi^+\rangle\langle\Phi^+| + (1-p)I/4$, $C = \max(0, (3p-1)/2)$.

**Numerical floor.** For a rank-$r$ state, $\rho\tilde\rho$ has $4 - r$ zero eigenvalues. Round-off makes them $O(10^{-16})$, and the
square root turns this into $O(10^{-8})$. Double precision cannot do better with this formula, so concurrences below about $10^{-7}$ are
not resolved.

## Two-qubit dynamics under local channels

**Local dephasing on $|\Phi^+\rangle$.** Only $\rho_{00,11}$ is nonzero off the diagonal. $Z\otimes I$ and $I\otimes Z$ each give it the factor
$e^{-2\gamma_\phi t}$, so $\rho_{00,11} = \frac12e^{-4\gamma_\phi t}$. For an X-shaped state (nonzero only on the diagonal and anti-diagonal),
$C = 2\max(0, |\rho_{00,11}| - \sqrt{\rho_{01,01}\rho_{10,10}}, |\rho_{01,10}| - \sqrt{\rho_{00,00}\rho_{11,11}})$, which here gives $C = e^{-4\gamma_\phi t}$.

**Local amplitude damping on $\alpha|00\rangle + \beta|11\rangle$** ($|11\rangle$: both excited). Apply the single-qubit Kraus map to each
qubit, with $p = 1 - e^{-\gamma_1t}$:
$$\rho_{11,11} = |\beta|^2(1-p)^2,\quad \rho_{01,01} = \rho_{10,10} = |\beta|^2p(1-p),\quad \rho_{00,00} = |\alpha|^2 + |\beta|^2p^2,\quad \rho_{00,11} = \alpha\bar\beta(1-p).$$
The state stays X-shaped with $\rho_{01,10} = 0$, so
$$C = 2\max\big(0, |\alpha\beta|(1-p) - |\beta|^2p(1-p)\big) = 2(1-p)|\beta|\max(0, |\alpha| - |\beta|p).$$
$C = 0$ at $p = |\alpha|/|\beta|$, which is reachable ($p < 1$) only if $|\beta| > |\alpha|$: $t_{\rm ESD} = -\gamma_1^{-1}\ln(1 - |\alpha|/|\beta|)$. For
$|\alpha|^2 = 0.2$, $|\beta|^2 = 0.8$, $t_{\rm ESD} = \gamma_1^{-1}\ln 2$.

## Fitting $T_1$ and $T_2$

$T_1$ is obtained by a least-squares fit of $\ln\rho_{11}(t)$ to a line, and $T_2$ from the envelope $|\rho_{01}(t)|$, which is
what a Ramsey experiment measures after removing the oscillation at the detuning. For exact exponentials the fit is
exact to round-off; this tests that the simulated decay is a pure exponential with the predicted rate, not only
that one time point matches.

## The non-Markovian model: three routes

**Exact amplitude.** With one excitation, the state is $c(t)|1, \mathrm{vac}\rangle + \sum_k b_k(t)|0, 1_k\rangle$. Eliminating the $b_k$ gives
$\dot c = -\int_0^t f(t-s)c(s)\,ds$, where the memory kernel is the bath correlation function. For the Lorentzian,
$f(\tau) = \frac{\gamma_0\lambda}{2}e^{-\lambda\tau}$ (in the interaction picture at resonance). By Laplace transform,
$\hat c(s) = c(0)/(s + \hat f(s))$ with $\hat f(s) = \frac{\gamma_0\lambda/2}{s + \lambda}$, so
$$\hat G(s) = \frac{s + \lambda}{s^2 + \lambda s + \gamma_0\lambda/2},$$
whose poles $s_\pm = \frac{-\lambda\pm d}{2}$ with $d = \sqrt{\lambda^2 - 2\gamma_0\lambda}$ give the closed form of theory.md, Section 6. In code, $G$ is
written as $\frac12(1 + \lambda/d)e^{-(\lambda-d)t/2} + \frac12(1 - \lambda/d)e^{-(\lambda+d)t/2}$. This is the same function without the overflow of
$\cosh(dt/2)e^{-\lambda t/2}$ when $\lambda t \gg 1$. The reduced state is $\rho_{11} \to |G|^2\rho_{11}$, $\rho_{10} \to G\rho_{10}$, with trace fixed by
linearity: $\rho_{00} \to \rho_{00} + (1 - |G|^2)\rho_{11}$.

**Route 2, pseudomode.** The kernel $f(\tau) = g^2e^{-\kappa\tau/2}$ is reproduced exactly by one bosonic mode $a$ coupled as
$g(\sigma_+a + \sigma_-a^\dagger)$ and damped by a Lindblad term $\kappa\mathcal D[a]$: the mode amplitude decays at $\kappa/2$. Matching gives
$g^2 = \gamma_0\lambda/2$ and $\kappa = 2\lambda$ (Garraway 1997). The enlarged system is Markovian; tracing out the mode gives the
non-Markovian qubit dynamics. With one excitation a two-level mode suffices; a three-level mode is computed as a
check of the truncation.

**Route 3, time-local master equation.** Differentiating $\rho_{11} = |G|^2\rho_{11}(0)$ gives $\dot\rho_{11} = 2\mathrm{Re}(\dot G/G)\rho_{11}$, the
amplitude-damping form with $\gamma(t) = -2\mathrm{Re}(\dot G/G)$ (the imaginary part would give a frequency shift and vanishes
here at resonance, since $G$ is real). The validation also inverts $\hat G(s)$ numerically (Talbot's method) as a fourth,
independent check of $G(t)$.

**Intermediate maps.** $\Phi(t, s) = \Phi(t)\Phi(s)^{-1}$ exists where $G(s) \neq 0$. It is the amplitude-damping map with
$G \to G(t)/G(s)$, which is CP iff $|G(t)/G(s)| \le 1$. When $|G|$ increases (revival), the intermediate map would need
$1 - p < 0$ for $p = 1 - |G(t)/G(s)|^2$, and its Choi matrix has a negative eigenvalue. The full map $\Phi(t)$ always has $|G(t)| \le 1$.

**BLP measure.** For the pair $\rho_1 = |1\rangle\langle1|$, $\rho_2 = |0\rangle\langle0|$, the trace distance is $D(t) = |G(t)|^2$. The measure
$\mathcal N$ sums the increases of $D$. It is zero in the weak-coupling regime and positive when $|G|$ revives.


# Open quantum systems: methods, results and development record

This file collects the methods, the results and the development record of the project. The physics is in
`theory.md` and the derivations in `derivation.md`.

## Methods

### Code

| file | content |
|---|---|
| `src/lindblad.py` | operators and conventions, vectorization, Lindblad right-hand side and Liouvillian, exact propagation (`expm`), RK4 with an optional time-dependent rate, steady state, purity, entropy, Bloch vector, partial trace, concurrence, fidelity, Choi matrix, channel diagnostics, Kraus reconstruction, standard Kraus channels |
| `src/nonmarkov.py` | Lorentzian reservoir: exact amplitude $G(t)$ and its derivative, time-local rate, exact map, pseudomode embedding, TCL integration, channel and intermediate-map superoperators, trace distance and BLP measure |
| `src/experiments.py` | experiments E1 to E7 (below) and the QuTiP comparison |
| `src/run_all.py` | runs the experiments, writes `results/`, evaluates 24 checks with thresholds fixed in the code |
| `src/figures.py` | seven figures and their questions |
| `src/interface.py` | two public functions (`evolve`, `concurrence`) for testing the simulator from outside |
| `validation/check_independent.py` | three checks that import nothing from `src/` |
| `validation/js_core_check.py` | the browser engine against the Python code |
| `interactive/` | browser engine (`lab_core.js`) and page template |

The simulator is plain NumPy and SciPy. QuTiP (version recorded in `results/experiment_results/numerics.json`) is used only as an
independent comparison and is imported inside a try block. If it were missing, the comparison check would record NaN
and fail; it is not skipped.

**Propagation.** For a time-independent generator, `evolve` computes $P = e^{\mathcal L\,\Delta t}$ once for a uniform time grid and
applies it repeatedly; for a non-uniform grid it computes $e^{\mathcal Lt}$ directly at each time. The error is round-off accumulated over the
grid, about $10^{-15}$ per step. RK4 is used for the time-dependent rate of the non-Markovian model and as a cross-check of
`expm`. Its order is measured, not assumed.

**No repair of states.** No function clips eigenvalues, renormalizes traces or symmetrizes a state after evolution.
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

All parameters are in `configs/default.json`. Randomness enters only through the seeded random states and generators of
E7 and the unit tests.

### Checks

`src/run_all.py` evaluates 24 checks. The thresholds were set from the expected size of round-off, discretization or
formula limitations before the production run, and none was changed afterwards.

* **Closed forms, at round-off level ($10^{-12}$ to $10^{-10}$):** amplitude damping, Kraus equivalence, $T_1$ and $T_2$ fits,
  closed-system Rabi formula and purity, steady state, Liouvillian spectrum, trace preservation, Kraus from Choi,
  partial trace, pseudomode.
* **Looser where the method limits accuracy:** concurrence $10^{-8}$ (dephasing) and $10^{-7}$ (damping, rank-deficient states,
  derivation.md, Section 6); QuTiP $10^{-8}$ (its adaptive integrator at rtol $10^{-11}$); TCL by RK4 $10^{-8}$; sudden-death
  time within one grid step.
* **Structural:** all valid maps have Choi eigenvalues $\ge -10^{-12}$; the negative-rate map has a Choi eigenvalue below
  $-10^{-6}$; RK4 order $\ge 3.9$; $T_2 \le 2T_1$ in every case; the strong-coupling run shows negative rates, BLP $> 0$, a
  non-CP intermediate map and a CP full map, and the weak-coupling run shows none of these.

The TCL equation is integrated only in the weak-coupling regime. At strong coupling $\gamma(t)$ diverges where $G(t) = 0$,
and integrating through the poles would test the integrator's handling of singularities rather than the physics. The
strong-coupling dynamics is instead obtained from the exact solution and the pseudomode, which agree to $10^{-15}$.

### Independent validation

Three routes in `validation/check_independent.py` share no code with `src/`:

1. the optical Bloch equations, three real ODEs for $(x, y, z)$ integrated by DOP853, for all six driven cases;
2. quantum-jump trajectories (4000, $dt = 0.002$), whose average must match the recorded excited population within
   4.5 standard errors at every time (about 5000 comparisons, so the expected maximum of $|z|$ is near 4);
3. Talbot inversion of $\hat G(s)$ at 30 digits for the non-Markovian amplitude.

In addition, `src/interface.py` was tested from outside with randomly drawn generators and states, against a
real-valued ODE form of the Lindblad equation and a 40-digit concurrence. The same test rejects six deliberately
broken versions of the engine (wrong anticommutator sign, missing factor 1/2, $L\otimes L$ for $\bar L\otimes L$, wrong commutator
sign, Euler instead of exact propagation, concurrence without spin flip). The $L\otimes L$ error is only caught because the
random generators use complex jump operators.

### Development record

The following problems were found and corrected during development, before the production run. They are listed because
each is a plausible mistake for anyone writing such a simulator.

1. **Basis convention.** An early version used $\sigma_-$ written as $|1\rangle\langle0|$ while describing $|0\rangle$ as the excited state in
   a comment; the operator then raised the energy in the code's own labeling. The basis was fixed to $|0\rangle$ = ground
   throughout, and the sign of the coherence rotation ($e^{+i\omega t}$ for $H = -\frac\omega2Z$) was rederived. An analytic
   reference used for testing had the opposite sign at first and was corrected in the same way.
2. **Non-linear "exact" map.** The first exact solution of the non-Markovian model set $\rho_{00}(t) = 1 - |G|^2\rho_{11}(0)$, which
   is correct for normalized inputs but not linear. Its Choi matrix, built from non-normalized basis operators, then had
   a negative eigenvalue. Written as $\rho_{00} + (1 - |G|^2)\rho_{11}$, the map is linear and its Choi matrix is positive.
3. **Concurrence precision.** A double-precision reference used for testing and the project's implementation differed by
   up to $6\times10^{-9}$ for rank-deficient states. Both were right to their precision: the square roots of zero eigenvalues
   amplify round-off. The reference was moved to 40 digits; the tolerance was set to $10^{-7}$ before any project result
   was compared with it.
4. **QuTiP 5 interface.** The comparison first called `mesolve` with positional collapse operators and `qutip.Options`,
   the QuTiP 4 interface; QuTiP 5 rejects this. It now passes `c_ops` and `options` as keywords.
5. **Overflow in $G(t)$.** The $\cosh/\sinh$ form of $G$ overflows to $\infty\cdot 0$ for $\lambda t \gg 1$ (the Markov-limit unit test, $\lambda = 1000$, $t = 5$).
   $G$ is now written as a sum of decaying exponentials, which is the same function without overflow.
6. **Interactive page speed.** The first page integrated with RK4 steps of 0.005 and took about 3 s per slider movement. A
   step of at most 0.025 changes the state by less than $10^{-8}$ in the most demanding slider setting and takes about
   20 ms.

## Results

All numbers below are from the production run (`experiment_results/*.json`, `experiment_results/checks.json`,
`experiment_results/metrics.json`) and from `validation/`. The run took 20 s on two cores; 24 of 24 checks passed. Theory: theory.md; derivations: derivation.md.

### What is being tested

Most results in this project have closed forms. The point of the computation is therefore not to discover the decay
laws but to establish that a general-purpose simulator, which knows nothing about those forms, reproduces them to
round-off, and then to use the same simulator where closed forms are less transparent: driven dynamics, two-qubit
entanglement, the structure of maps, and the non-Markovian model. Agreement at the $10^{-15}$ level is the expected
outcome of a correct implementation; anything worse needs an explanation, and the analysis gives one where it occurs.

### Amplitude damping and dephasing

For a mixed initial state with coherence ($\rho_{11} = 0.8$, $\rho_{01} = 0.3 - 0.25i$), $\gamma_1 = 1$ and $\omega = 5$, the excited population
and the coherence agree with $e^{-\gamma_1t}$ and $e^{(i\omega - \gamma_1/2)t}$ to $2.2\times10^{-16}$ and $2.0\times10^{-16}$ over $t \le 6$. The two-operator
Kraus map reproduces the Lindblad evolution to $8.9\times10^{-16}$, RK4 with 6000 steps to $7.7\times10^{-12}$, and QuTiP's `mesolve` to
$2.1\times10^{-10}$. The QuTiP difference is the largest of these and is set by its adaptive integrator at the requested
relative tolerance $10^{-11}$ accumulated over 121 output times, not by a disagreement in the equation. The trace stays 1
to $6.7\times10^{-16}$. A straight-line fit of $\ln\rho_{11}$ gives $T_1 = 1/\gamma_1$ to machine precision.

Purity is not monotonic. It falls from 0.985 to a minimum of 0.673 at $t = 0.70$ as the populations mix, and rises again
to 0.997 at $t = 6$ as the state approaches the pure ground state; the entropy rises from 0.044 to 0.509 and falls again
(`amplitude_damping.png`). Amplitude damping is a
non-unital channel, and for such channels purity is not a measure of how much noise has acted.

For twelve combinations of $\gamma_1 \in \{0.2, 0.5, 1\}$ and $\gamma_\phi \in \{0, 0.1, 0.3, 1\}$, $T_2$ fitted from the decay of $|\rho_{01}(t)|$ agrees
with $1/(\gamma_1/2 + 2\gamma_\phi)$ to a relative $9.5\times10^{-15}$, and $T_2 \le 2T_1$ in all cases, with equality for $\gamma_\phi = 0$
(`dephasing_T2.png`). The Ramsey signal $\langle X\rangle(t)$, detuned by 3, shows the same envelope. The two processes were first
implemented and checked separately; the relation then holds without any adjustment, which is a direct check of the
convention $\mathcal D[Z]$ with rate $\gamma_\phi$ and $T_\phi = 1/(2\gamma_\phi)$.

### The driven, damped qubit

Six cases were run to $t = 30$ (`rabi.png`). Without dissipation, the excited population follows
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
same map produces a matrix with eigenvalue $-0.33$ at $t = 1$. The project reports this as a violation; it does not
clip the eigenvalue, and `entropy` refuses such a matrix.

### The non-Markovian extension

This part is kept separate from the Markovian core, and its results are validated independently of the Lindblad
code. In the weak-coupling regime ($\gamma_0 = 1$, $\lambda = 10$) the exact solution, the pseudomode embedding (two and three mode
levels) and RK4 integration of the time-local master equation agree to $3\times10^{-15}$, $1\times10^{-15}$ and $8\times10^{-15}$. The rate
$\gamma(t)$ starts at 0, rises within about $1/\lambda$, and stays positive (its smallest grid value, 0.22, is at the first time step).
The population is indistinguishable from $e^{-\gamma_0t}$ on the scale of `non_markovian.png`, and the BLP measure is zero.

In the strong-coupling regime ($\lambda = 0.2$) the excited population falls to zero at $t \approx 6.3$ and revives to 0.123
at $t = 10.48$. Exact solution and pseudomode agree to $2.4\times10^{-15}$. The time-local rate is negative on 28 % of the
grid and diverges at the zeros of $G(t)$; the grid minimum of $-121$ only reflects how close a grid point happens to fall
to a pole, which is why the TCL equation was integrated only for weak coupling. The trace distance between the evolved
$|1\rangle$ and $|0\rangle$ increases during the revival, giving a BLP measure of 0.123. The full map $\Phi(t)$ remains completely
positive (smallest Choi eigenvalue $-2.8\times10^{-16}$, round-off), while the intermediate map $\Phi(t, t - 0.05)$ has a Choi
eigenvalue as low as $-2.04$ during the revival: the dynamics is physical but not CP-divisible. A Talbot inversion of
$\hat G(s)$ at 30 digits reproduces the recorded population in both regimes to $2\times10^{-16}$.

### Numerical method

RK4 against the exact propagator over $t = 3$ for a random generator: errors from $1.1\times10^{-7}$ ($n = 50$) to $1.6\times10^{-12}$
($n = 800$), observed orders 4.08, 4.04, 4.02, 4.01 (`rk4_convergence.png`). The superoperator and the matrix form of
the generator agree to $1.6\times10^{-15}$ for a random operator, and QuTiP 5.3.1 agrees on a random three-level generator to
$1.4\times10^{-12}$.

### Limitations

* The Markovian generators are given, not derived from a system-bath model; the regime of validity of each (weak
  coupling, broad bath, secular approximation) is asserted, not tested.
* Only zero-temperature baths except for the thermal channel example; constant rates.
* The non-Markovian model is a single exactly solvable case with one excitation. Its conclusions about
  CP-divisibility and information backflow are specific to it, although the diagnostics are general.
* Concurrence is reliable to about $10^{-8}$ for rank-deficient states, whatever the observed agreement.
* The interactive page integrates with RK4 at steps up to 0.025; its numbers differ from the Python results by up to
  about $10^{-8}$ in its most demanding settings (`validation/js_core_check.json`).


# Figures

Each figure answers the question in its caption; the discussion is in the write-up.

![Why does the coherence of a decaying qubit vanish at half the rate of the population, and why are purity and entropy not monotonic?](figures/amplitude_damping.png)

![How do energy relaxation and pure dephasing combine into the coherence time T2, and why can T2 never exceed 2 T1?](figures/dephasing_T2.png)

![How do damping and dephasing turn Rabi oscillations into a mixed steady state, and how does detuning change the oscillation?](figures/rabi.png)

![Why can entanglement vanish in finite time while correlations decay smoothly, and which initial states show sudden death?](figures/entanglement.png)

![Which generators produce completely positive maps, and how does the Choi matrix expose a generator with a negative rate?](figures/complete_positivity.png)

![When does a reservoir with memory make the decay rate negative, and how does information flow back into the qubit?](figures/non_markovian.png)

![Does the RK4 integrator converge to the exact propagator at fourth order?](figures/rk4_convergence.png)

# References

1. Gorini, Vittorio, Kossakowski, Andrzej, Sudarshan, E. C. G. (1976). *Completely positive dynamical semigroups of N-level systems*. doi:10.1063/1.522979.
2. Lindblad, G. (1976). *On the generators of quantum dynamical semigroups*. doi:10.1007/BF01608499.
3. Kraus, Karl (1983). *States, Effects, and Operations Fundamental Notions of Quantum Theory*. doi:10.1007/3-540-12732-1.
4. Choi, Man-Duen (1975). *Completely positive linear maps on complex matrices*. doi:10.1016/0024-3795(75)90075-0.
5. Wootters, William K. (1998). *Entanglement of Formation of an Arbitrary State of Two Qubits*. doi:10.1103/PhysRevLett.80.2245.
6. Yu, Ting, Eberly, J. H. (2004). *Finite-Time Disentanglement Via Spontaneous Emission*. doi:10.1103/PhysRevLett.93.140404.
7. Yu, Ting, Eberly, J. H. (2009). *Sudden Death of Entanglement*. doi:10.1126/science.1167343.
8. Breuer, Heinz-Peter, Petruccione, Francesco (2007). *The Theory of Open Quantum Systems*. doi:10.1093/acprof:oso/9780199213900.001.0001.
9. Garraway, B. M. (1997). *Nonperturbative decay of an atomic system in a cavity*. doi:10.1103/PhysRevA.55.2290.
10. Breuer, Heinz-Peter, Laine, Elsi-Mari, Piilo, Jyrki (2009). *Measure for the Degree of Non-Markovian Behavior of Quantum Processes in Open Systems*. doi:10.1103/PhysRevLett.103.210401.
11. Rivas, Ángel, Huelga, Susana F., Plenio, Martin B. (2010). *Entanglement and Non-Markovianity of Quantum Evolutions*. doi:10.1103/PhysRevLett.105.050403.
12. Rivas, Ángel, Huelga, Susana F, Plenio, Martin B (2014). *Quantum non-Markovianity: characterization, quantification and detection*. doi:10.1088/0034-4885/77/9/094001.
13. Johansson, J.R., Nation, P.D., Nori, Franco (2012). *QuTiP: An open-source Python framework for the dynamics of open quantum systems*. doi:10.1016/j.cpc.2012.02.021.
14. Johansson, J.R., Nation, P.D., Nori, Franco (2013). *QuTiP 2: A Python framework for the dynamics of open quantum systems*. doi:10.1016/j.cpc.2012.11.019.
15. Dalibard, Jean, Castin, Yvan, Mølmer, Klaus (1992). *Wave-function approach to dissipative processes in quantum optics*. doi:10.1103/PhysRevLett.68.580.
16. Torrey, H. C. (1949). *Transient Nutations in Nuclear Magnetic Resonance*. doi:10.1103/PhysRev.76.1059.
17. Bloch, F. (1946). *Nuclear Induction*. doi:10.1103/PhysRev.70.460.
18. TALBOT, A. (1979). *The Accurate Numerical Inversion of Laplace Transforms*. doi:10.1093/imamat/23.1.97.
19. Havel, Timothy F. (2003). *Robust procedures for converting among Lindblad, Kraus and matrix representations of quantum dynamical semigroups*. doi:10.1063/1.1518555.
20. Zurek, Wojciech Hubert (2003). *Decoherence, einselection, and the quantum origins of the classical*. doi:10.1103/RevModPhys.75.715.
21. Nielsen, Michael A., Chuang, Isaac L. (2012). *Quantum Computation and Quantum Information*. doi:10.1017/CBO9780511976667.