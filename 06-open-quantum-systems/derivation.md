# Derivations

$\hbar = 1$. Basis $|0\rangle$ = ground, $|1\rangle$ = excited; $\sigma_- = |0\rangle\langle1|$, $\sigma_+ = \sigma_-^\dagger$, $Z = \mathrm{diag}(1,-1)$.
$\mathcal D[L]\rho = L\rho L^\dagger - \frac12\{L^\dagger L, \rho\}$.

## 1. Vectorization and the Liouvillian

Stack the columns of $\rho$ into $\mathrm{vec}(\rho)\in\mathbb C^{d^2}$. For any matrices, $\mathrm{vec}(AXB) = (B^T\otimes A)\,\mathrm{vec}(X)$. Applying this term by term:
$$[H,\rho] \to (I\otimes H - H^T\otimes I)\,\mathrm{vec}\rho,\qquad L\rho L^\dagger \to (\bar L\otimes L)\,\mathrm{vec}\rho,$$
$$L^\dagger L\rho \to (I\otimes L^\dagger L)\,\mathrm{vec}\rho,\qquad \rho L^\dagger L \to ((L^\dagger L)^T\otimes I)\,\mathrm{vec}\rho,$$
using $(L^\dagger)^T = \bar L$. So $\frac{d}{dt}\mathrm{vec}\rho = \mathcal L\,\mathrm{vec}\rho$ with
$$\mathcal L = -i(I\otimes H - H^T\otimes I) + \sum_k\gamma_k\left(\bar L_k\otimes L_k - \tfrac12 I\otimes L_k^\dagger L_k - \tfrac12(L_k^\dagger L_k)^T\otimes I\right),$$
and for a time-independent generator $\mathrm{vec}\rho(t) = e^{\mathcal Lt}\mathrm{vec}\rho(0)$. Using $L\otimes L$ instead of $\bar L\otimes L$ is a common slip; it is
correct only for real $L$.

*Checks:* unit test of the vec identity; `generator_consistency` compares $\mathcal L\,\mathrm{vec}X$ with the matrix form for a random $X$.

## 2. Trace preservation and complete positivity of the Lindblad form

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

## 3. Amplitude damping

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

## 4. Dephasing and the $T_2$ relation

$L = Z$, $L^\dagger L = I$: $\mathcal D[Z]\rho = Z\rho Z - \rho$, whose diagonal is zero and whose off-diagonal is $-2\rho_{01}$. So
$\dot\rho_{01} \supset -2\gamma_\phi\rho_{01}$. The two dissipators add: $\rho_{01}(t) \propto e^{-(\gamma_1/2 + 2\gamma_\phi)t}$, so
$$\frac1{T_2} = \frac{\gamma_1}{2} + 2\gamma_\phi = \frac1{2T_1} + \frac1{T_\phi},\qquad T_\phi \equiv \frac{1}{2\gamma_\phi}.$$
Since $\gamma_\phi \ge 0$, $T_2 \le 2T_1$. Conventions differ between texts: some write the dephasing operator as $\sqrt{\gamma_\phi/2}\,Z$
or use $|1\rangle\langle1|$, which changes the numerical meaning of $\gamma_\phi$ but not the relation in terms of $T_\phi$.

## 5. Optical Bloch equations and the steady state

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

## 6. Partial trace and concurrence

$(\rho_A)_{ik} = \sum_j\rho_{(ij),(kj)}$ with the composite index $(ij) = i\,d_B + j$; in code, reshape to $(d_A, d_B, d_A, d_B)$ and contract
the second and fourth indices. For $|\Phi^+\rangle$, $\rho_A = I/2$ and $S_A = \ln 2$.

**Concurrence.** For a pure state $C = |\langle\psi|Y\otimes Y|\psi^*\rangle|$; Wootters' extension to mixed states uses the eigenvalues of
$\rho\tilde\rho$, $\tilde\rho = (Y\otimes Y)\rho^*(Y\otimes Y)$. For the Werner state $p|\Phi^+\rangle\langle\Phi^+| + (1-p)I/4$, $C = \max(0, (3p-1)/2)$.

**Numerical floor.** For a rank-$r$ state, $\rho\tilde\rho$ has $4 - r$ zero eigenvalues. Round-off makes them $O(10^{-16})$, and the
square root turns this into $O(10^{-8})$. Double precision cannot do better with this formula, so concurrences below about $10^{-7}$ are
not resolved.

## 7. Two-qubit dynamics under local channels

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

## 8. Fitting $T_1$ and $T_2$

$T_1$ is obtained by a least-squares fit of $\ln\rho_{11}(t)$ to a line, and $T_2$ from the envelope $|\rho_{01}(t)|$, which is
what a Ramsey experiment measures after removing the oscillation at the detuning. For exact exponentials the fit is
exact to round-off; this tests that the simulated decay is a pure exponential with the predicted rate, not only
that one time point matches.

## 9. The non-Markovian model: three routes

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
