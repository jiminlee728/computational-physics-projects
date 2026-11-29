# Derivations

Conventions as in theory.md: cell $n$ contains $A_n$, $B_n$; intracell hopping $v$, intercell hopping $w$;
$r = v/w$; open chains have $N$ cells.

## 1. Bloch Hamiltonian

Write the single-particle state as $|\psi\rangle = \sum_n (a_n|A_n\rangle + b_n|B_n\rangle)$. The Schrödinger
equation $H\psi = E\psi$ gives, for every $n$,

$$E a_n = v b_n + w b_{n-1}, \qquad E b_n = v a_n + w a_{n+1}.$$

For a periodic chain insert the Bloch ansatz $a_n = e^{ikn}u_A$, $b_n = e^{ikn}u_B$ (both sublattices assigned the
cell coordinate $n$, the "basis" or periodic gauge):

$$E u_A = (v + w e^{-ik})u_B, \qquad E u_B = (v + w e^{ik})u_A.$$

This is $H(k)u = Eu$ with $H(k) = \begin{pmatrix}0 & h \\ h^* & 0\end{pmatrix}$, $h(k) = v + w e^{-ik}$, and
$H(k + 2\pi) = H(k)$. Eliminating $u_B$ gives $E^2 = |h|^2$:

$$E_\pm = \pm|v + w e^{-ik}| = \pm\sqrt{v^2 + w^2 + 2vw\cos k}.$$

**Gap.** $|h|^2 = (v - w)^2 + 2vw(1 + \cos k) \geq (v - w)^2$, with equality only at $k = \pi$. The gap between the
bands is $2|v - w|$.

**Eigenvectors.** With $h = |h|e^{i\phi}$, the normalized lower-band state is
$u_-(k) = \frac{1}{\sqrt{2}}(1, -e^{-i\phi(k)})^T$ up to a phase. Both components have modulus $1/\sqrt{2}$ for every
$k$, as required by chiral symmetry for $E \neq 0$.

**Periodic chain of N cells.** The allowed momenta are $k_m = 2\pi m/N$, and the $2N$ real-space eigenvalues are
$\{E_\pm(k_m)\}$. Experiment E1 checks this to round-off.

## 2. Winding number

Let $d(k) = (\mathrm{Re}\,h, -\mathrm{Im}\,h) = (v + w\cos k, w\sin k)$. Then $d_x + i d_y = h^*(k) = v + w e^{ik}$.
With $z = e^{ik}$, as $k$ runs from $-\pi$ to $\pi$ the point $z$ runs once counter-clockwise around the unit circle,
and

$$\nu = \frac{1}{2\pi i}\oint_{|z|=1}\frac{f'(z)}{f(z)}dz, \qquad f(z) = v + wz.$$

By the argument principle, $\nu$ is the number of zeros of $f$ inside the unit disk (there are no poles). The only
zero is $z_0 = -v/w$, so

$$\nu = \begin{cases}1, & v < w,\\ 0, & v > w,\end{cases}$$

and $\nu$ is undefined at $v = w$ where the zero lies on the contour (the gap closes). The project evaluates $\nu$
in three ways: by accumulating the phase of $h^*$ along a fine $k$ grid (`winding_phase`), by the contour integral
$\nu = \frac{1}{2\pi i}\int_{-\pi}^{\pi} \frac{\partial_k h^*}{h^*}dk$ with the analytic derivative
$\partial_k h^* = iwe^{ik}$ on a periodic grid (`winding_integral`), and, in `validation/check_independent.py`, by counting zeros of
$f(z)$ inside the unit disk.

## 3. Zak phase in a discretized Brillouin zone

### 3.1 Wilson loop

On a grid $k_j = -\pi + 2\pi j/M$, let $|u_j\rangle$ be numerically computed lower-band states with arbitrary phases.
Define

$$\gamma = -\arg\prod_{j=0}^{M-1}\langle u_j|u_{j+1}\rangle, \qquad |u_M\rangle = e^{-i2\pi X}|u_0\rangle,$$

where $X$ is the intracell position operator (zero in the periodic gauge). Each $|u_j\rangle$ appears once as a ket
and once as a bra, so a change $|u_j\rangle \to e^{i\alpha_j}|u_j\rangle$ cancels in the product: $\gamma$ is gauge
invariant for every $M$. For smooth gauges, $\langle u_j|u_{j+1}\rangle = 1 + \langle u|\partial_k u\rangle\delta k +
O(\delta k^2)$ and since $\langle u|\partial_k u\rangle$ is imaginary, $-\arg\prod \to -\oint \mathrm{Im}\langle u|\partial_k
u\rangle dk = i\oint\langle u|\partial_k u\rangle dk$, the continuum Berry phase.

### 3.2 Value in the periodic gauge

Write $h = |h|e^{i\phi}$. The lower-band state is $u_- = \frac{1}{\sqrt2}(1, -e^{-i\phi})^T$; indeed
$H(k)u_- = \frac{1}{\sqrt2}(-he^{-i\phi}, h^*)^T = -|h|\,u_-$. Then

$$\partial_k u_- = \frac{1}{\sqrt2}(0,\ i\phi'e^{-i\phi})^T, \qquad
\langle u_-|\partial_k u_-\rangle = \frac12(-e^{i\phi})(i\phi'e^{-i\phi}) = -\frac{i}{2}\phi',$$

so the Berry connection is $\mathcal{A} = i\langle u_-|\partial_k u_-\rangle = \phi'/2$ and

$$\gamma = \oint\mathcal{A}\,dk = \frac12\left[\phi(\pi) - \phi(-\pi)\right].$$

Since $h = v + we^{-ik}$ winds clockwise, $\phi$ changes by $-2\pi\nu$ and $\gamma = -\pi\nu \equiv \pi\nu \pmod{2\pi}$.

**Why the discrete loop is exact here.** For neighbouring grid points with phase increment
$\Delta_j = \phi_{j+1} - \phi_j$ (taking $|\Delta_j| < \pi$),

$$\langle u_j|u_{j+1}\rangle = \frac12\left(1 + e^{i\phi_j}e^{-i\phi_{j+1}}\right) = \cos(\Delta_j/2)\,e^{-i\Delta_j/2}.$$

The phase of every overlap is exactly $-\Delta_j/2$, so $-\arg\prod_j\langle u_j|u_{j+1}\rangle = \frac12\sum_j\Delta_j$,
which equals the continuum result for any $M$ that resolves the winding. This relies on $|u_A| = |u_B|$, i.e. on
chiral symmetry. E3 confirms quantization to round-off already for $M = 4$.

### 3.3 Dependence on the position of B

If the $B$ site is assigned the position $n + d$ instead of $n$, the Bloch ansatz $b_n = e^{ik(n + d)}u_B$ gives
$H_d(k) = U(k)H_0(k)U(k)^\dagger$ with $U = \mathrm{diag}(1, e^{-ikd})$, i.e. $h_d = e^{ikd}h$. Then
$u_d = (u_A, e^{-ikd}u_B)$ and

$$i\langle u_d|\partial_k u_d\rangle = i\langle u_0|\partial_k u_0\rangle + d|u_B|^2 = i\langle u_0|\partial_k u_0\rangle +
\frac{d}{2}.$$

Integrating over the zone adds $2\pi\cdot d/2$:

$$\gamma_d = \pi\nu + \pi d \pmod{2\pi}.$$

The boundary condition $u_d(k + 2\pi) = e^{-i2\pi X}u_d(k)$ with $X = \mathrm{diag}(0, d)$ is what the Wilson loop
in Section 3.1 uses. For $d = 1/2$ (sites equally spaced) the two phases have $\gamma = \pm\pi/2$; they still differ
by $\pi$.

### 3.4 Dependence on the choice of unit cell

Grouping the sites as $(B_n, A_{n+1})$ instead of $(A_n, B_n)$ exchanges $v$ and $w$. In the periodic gauge,
$\gamma(v, w) - \gamma(w, v) = \pi(\nu(v, w) - \nu(w, v)) = \pm\pi$. The same chain has Zak phase 0 or $\pi$ depending
on this choice; only the difference between the two dimerizations of a given description is meaningful, together
with the quantization.

## 4. Zero modes of the semi-infinite chain

At $E = 0$ the equations of Section 1 decouple into one equation for each sublattice:

$$0 = v a_n + w a_{n+1}\quad(\text{from } E b_n), \qquad 0 = v b_n + w b_{n-1}\quad(\text{from } E a_n).$$

For a chain starting with $A_0$ the second equation at $n = 0$ reads $0 = v b_0$ (no $b_{-1}$), so $b_n = 0$ for all
$n$. The first gives $a_{n+1} = -r\,a_n$, so

$$a_n = a_0(-r)^n.$$

The state is normalizable if and only if $r < 1$, i.e. $\nu = 1$. Its probability on cell $n$ is
$|a_n|^2 \propto r^{2n} = e^{-2n/\xi}$ with $\xi = 1/\ln(1/r)$. Near the transition, $r = 1 - \epsilon$ gives
$\ln(1/r) = \epsilon + O(\epsilon^2)$ and $\xi \approx 1/\epsilon$.

The same argument at the right end of a chain ending with $B_{N-1}$ gives a zero mode on the $B$ sublattice,
$b_{N-1-n} = b_{N-1}(-r)^n$.

**Disordered hoppings.** With cell-dependent $v_n$, $w_n$ the recursion becomes $a_{n+1} = -(v_n/w_n)a_n$, so
$\ln|a_n/a_0| = -\sum_{m<n}\ln|w_m/v_m|$. By the law of large numbers this decreases linearly with slope
$\xi_0^{-1} = \langle\ln|w|\rangle - \langle\ln|v|\rangle$. For $x$ uniform on $[-\frac12, \frac12]$ and
$F(y) = y\ln|y| - y$ (an antiderivative of $\ln|y|$),

$$\langle\ln|a + Wx|\rangle = \frac{F(a + W/2) - F(a - W/2)}{W}.$$

## 5. Finite-size splitting of the edge modes

For a chain of $N$ cells, let $|L\rangle$ be the left zero mode truncated to the chain and $|R\rangle$ its mirror
image. With $N_0^2 = (1 - r^2)/(1 - r^{2N})$,

$$|L\rangle = N_0\sum_{n=0}^{N-1}(-r)^n|A_n\rangle, \qquad |R\rangle = N_0\sum_{n=0}^{N-1}(-r)^n|B_{N-1-n}\rangle.$$

$|L\rangle$ satisfies every zero-energy equation except the one at the far end: $(H|L\rangle)$ has a single nonzero
component, on $B_{N-1}$, equal to $v\,a_{N-1}$ (the term $w\,a_N$ that would cancel it is missing). Therefore

$$\langle R|H|L\rangle = b_{N-1}\cdot v\,a_{N-1} = N_0\cdot vN_0(-r)^{N-1}, \qquad \langle L|H|L\rangle = \langle R|H|R\rangle = 0$$

(the last by chiral symmetry, since $|L\rangle$ lives on $A$ only). In the two-dimensional subspace spanned by
$|L\rangle$, $|R\rangle$, which are orthogonal, the Hamiltonian is $\begin{pmatrix}0 & t\\ t & 0\end{pmatrix}$ with
$|t| = vN_0^2r^{N-1}$, giving $E = \pm|t|$:

$$|E| = v(1 - r^2)\frac{r^{N-1}}{1 - r^{2N}} \simeq \frac{w^2 - v^2}{w}\left(\frac{v}{w}\right)^N.$$

The second form drops $r^{2N}$, and the projection neglects the admixture of bulk states, which is of relative
order $r^{2N}$ and $(t/\Delta)^2$. The formula is therefore asymptotic: E6 measures the relative error as a function
of $N$ and finds it below $10^{-2}$ for $N \geq 24$ in all four cases.

## 6. Real-space winding number

Let $Q = \sum_n \mathrm{sgn}(E_n)|n\rangle\langle n|$ (flat-band Hamiltonian) on the open chain. Chiral symmetry
implies $\Gamma Q\Gamma = -Q$, so $Q$ is off-diagonal in the sublattice basis with blocks $Q_{AB}$ and
$Q_{BA} = Q_{AB}^\dagger$. For a translation-invariant system, $Q_{AB}$ is the Fourier transform of
$q(k) = h(k)/|h(k)|$ and

$$\frac{1}{L'}\mathrm{Tr}'(Q_{BA}[X, Q_{AB}]) \to \frac{1}{2\pi}\int_{-\pi}^{\pi} q^*(k)\,i\partial_k q(k)\,dk
= -\frac{1}{2\pi}\oint d\arg q,$$

because $[X, \cdot]$ becomes $i\partial_k$ in momentum space and $q^*\partial_k q = i\,\partial_k\arg q$ for $|q| = 1$.
With $q = h/|h|$ winding clockwise, the right-hand side is $+\nu$. The trace is
restricted to the central half of the chain to avoid the edges. The clean chain gives $+1$ for $w > v$, as the
implementation confirms to $10^{-15}$ for $N = 200$. Corrections in a clean chain come from the
exponential tails of $Q$ (range of order $\xi$) reaching the trace region from the edges, so the error decreases
exponentially with $N$.

## 7. Finite-size crossover with disorder

The real-space winding of a disordered chain measures whether the zero-energy log-amplitude
$S_n = \sum_{m<n}\ln|w_m/v_m|$ grows across the region that the trace samples. $S_n$ is a random walk with drift
$\mu = \xi_0^{-1}$ and variance $\sigma^2 = \mathrm{Var}\ln|w| + \mathrm{Var}\ln|v|$ per cell. The drift dominates
the spread after

$$N^* = \sigma^2/\mu^2$$

cells. For $N \lesssim N^*$ a sizeable fraction of realizations look locally trivial, even when the infinite chain
is topological. Using $G(y) = y(\ln^2|y| - 2\ln|y| + 2)$ (an antiderivative of $\ln^2|y|$),

$$\mathrm{Var}\ln|a + Wx| = \frac{G(a + W/2) - G(a - W/2)}{W} - \langle\ln|a + Wx|\rangle^2.$$

A Gaussian estimate for a trace region of $N/2$ cells puts the probability that $S$ decreases across it near
$\Phi(-\sqrt{N/2N^*})$, which is about one percent at $N = 10N^*$. This is used (before the runs, as a stated
criterion) to decide which runs test the large-$N$ limit: $|\langle\nu\rangle - 1| < 0.05$ for $N \geq 10N^*$. The
estimate is heuristic; E8 reports how well it describes the measured crossover.

## 8. Effect of chiral-breaking disorder on the edge mode

With on-site energies $\epsilon_j$, first-order perturbation theory for the left edge state gives
$\delta E = \sum_n \epsilon_{A,n}|a_n|^2 = (1 - r^2)\sum_n \epsilon_{A,n} r^{2n}$. For $r = 1/2$ the edge site carries
75% of the weight, so the shift is of the order of $\epsilon_{A,0}$. The two edge states shift independently, and
the spectrum loses its $E \to -E$ symmetry.
