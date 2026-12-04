# Solutions to the notebook exercises

Conventions as in derivation.md: $\hbar = 1$, $|0\rangle$ = ground, $\sigma_- = |0\rangle\langle1|$, $Z = \mathrm{diag}(1,-1)$,
$\mathcal D[L]\rho = L\rho L^\dagger - \frac12\{L^\dagger L,\rho\}$.

## 1. Dephasing with $Z$ or with a projector

Let $P = |1\rangle\langle1| = \frac12(I - Z)$. $P$ is a projector, so $P^\dagger P = P$, and
$$P\rho P = \tfrac14(\rho - Z\rho - \rho Z + Z\rho Z),\qquad \tfrac12\{P,\rho\} = \tfrac12\rho - \tfrac14(Z\rho + \rho Z).$$
Subtracting, the terms $Z\rho + \rho Z$ cancel and
$$\mathcal D[P]\rho = \tfrac14(Z\rho Z - \rho) = \tfrac14\mathcal D[Z]\rho,$$
using $\mathcal D[Z]\rho = Z\rho Z - \rho$ (since $Z^\dagger Z = I$). So $\gamma_P\mathcal D[P]$ and $\gamma_\phi\mathcal D[Z]$ give identical dynamics for
$\gamma_\phi = \gamma_P/4$. With the projector form the coherence decays at $\gamma_P/2$; with $Z$ at $2\gamma_\phi$. This is why quoted
dephasing rates must always be read together with the jump operator they belong to. The invariant quantity is
$T_\phi$.

## 2. Liouvillian spectrum of the resonantly driven qubit

From derivation.md, Section 5, at $\Delta = 0$ the eigenvalues are $0$, $-\Gamma_2$ and
$$\mu_\pm = -\frac{\gamma_1 + \Gamma_2}{2} \pm \sqrt{\frac{(\gamma_1 - \Gamma_2)^2}{4} - \Omega^2}.$$
With $\gamma_\phi = 0$, $\Gamma_2 = \gamma_1/2$, so
$$\mu_\pm = -\frac{3\gamma_1}{4} \pm \sqrt{\frac{\gamma_1^2}{16} - \Omega^2}.$$
For $\Omega > \gamma_1/4$ the pair is complex: the population oscillates at $\sqrt{\Omega^2 - \gamma_1^2/16}$ with envelope $e^{-3\gamma_1t/4}$
(Torrey's result). For $\Omega < \gamma_1/4$ both are real and negative: an overdamped approach to the steady state. Expanding the
square root for $\Omega \ll \gamma_1$ gives $-\mu_+ \approx \gamma_1/2 + 2\Omega^2/\gamma_1$, so the slow relaxation is set by the coherence decay
$\Gamma_2 = \gamma_1/2$, slightly accelerated by the drive. (Numerically, for $\gamma_1 = 1$, $\Omega = 0.1$: $\mu_+ = -0.52087$, against
$-0.52$ from the expansion.) The transition is at
$\Omega = \gamma_1/4$, where the two eigenvalues coincide (an exceptional point of $\mathcal L$, where it is not diagonalizable).

## 3. No sudden death for $|\alpha| \ge |\beta|$

$C(t) = 2(1-p)|\beta|\max(0, |\alpha| - |\beta|p)$ with $p = 1 - e^{-\gamma_1t} \in [0, 1)$ for finite $t$. If $|\alpha| \ge |\beta|$, then
$|\alpha| - |\beta|p \ge |\beta|(1 - p) > 0$ for every finite $t$ (when $\beta \neq 0$), and $1 - p > 0$, so $C(t) > 0$. It vanishes only as
$t \to \infty$, as $C \approx 2|\beta|(|\alpha| - |\beta|)e^{-\gamma_1t}$ for $|\alpha| > |\beta|$, and as $2|\beta|^2e^{-2\gamma_1t}$ for $|\alpha| = |\beta|$ (the
Bell state). The physical reason: the population $|\beta|^2p(1-p)$ in $|01\rangle$ and $|10\rangle$, created when one qubit decays,
competes with the remaining coherence $|\alpha\beta|(1-p)$. When the doubly excited component dominates, the incoherent
singly excited population catches up with the coherence at finite $p$.

## 4. CP-divisibility of the Lorentzian model

The map $\Phi(t)$ acts as $\rho_{11} \to |G|^2\rho_{11}$, $\rho_{10} \to G\rho_{10}$, $\rho_{00} \to \rho_{00} + (1 - |G|^2)\rho_{11}$. Its inverse exists where
$G(s) \ne 0$, and $\Phi(t)\Phi(s)^{-1}$ is the same form with $g = G(t)/G(s)$. For a map of this form with amplitude $g$,
the Choi matrix $\sum_{ij}|i\rangle\langle j|\otimes\Phi(|i\rangle\langle j|)$ has the nonzero entries
$$C_{00,00} = 1,\quad C_{00,11} = g,\quad C_{11,00} = \bar g,\quad C_{11,11} = |g|^2,\quad C_{10,10} = 1 - |g|^2.$$
The $2\times2$ block on $\{|00\rangle, |11\rangle\}$ has eigenvalues $0$ and $1 + |g|^2$; the remaining eigenvalues are $1 - |g|^2$ and $0$. So
the map is CP iff $|g| \le 1$, i.e. $|G(t)| \le |G(s)|$. The intermediate map from $s$ to $t > s$ is CP for all $s < t$ iff
$|G|$ is non-increasing, which is exactly the condition that $\gamma(t) = -2\,\mathrm{Re}(\dot G/G) \ge 0$. During a revival $|G|$ grows,
$1 - |g|^2 < 0$, and the Choi matrix has the negative eigenvalue recorded in `non_markovian.json`
(`min_choi_intermediate`).

## 5. When $L\otimes L$ happens to be right

The correct term is $\bar L\otimes L$ (derivation.md, Section 1). $L\otimes L = \bar L\otimes L$ exactly when $\bar L = L$, that is when $L$ has
real matrix elements in the computational basis. $\sigma_-$, $\sigma_+$, $X$, $Z$ and $|1\rangle\langle1|$ are all real, so the mistake is
invisible for every textbook example of amplitude damping and dephasing. It shows up for $Y$, for $\sigma_- e^{i\phi}$ with
$\phi \ne 0, \pi$, and for general complex jump operators. For $L = Y$: $\bar Y = -Y$, so the wrong generator has the sign of
the $Y\rho Y$ term reversed, $\gamma(-Y\rho Y - \rho)$ instead of $\gamma(Y\rho Y - \rho)$, which preserves neither trace nor positivity: for $\rho = |0\rangle\langle0|$ it gives
$\dot\rho = -\gamma(|0\rangle\langle0| + |1\rangle\langle1|)$, so the trace falls at rate $2\gamma$ and $\rho_{11}$ becomes negative at once. A test with real jump operators only would
never see this error; complex ones are needed.
