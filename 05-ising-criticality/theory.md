# Theory: critical phenomena, universality and real-space renormalization in the Ising model

## 1. The question

A ferromagnet loses its spontaneous magnetization at a critical temperature. Near that point, quantities such as the
susceptibility and the correlation length diverge as powers of $|T - T_c|$. The exponents of those power laws are the
same for systems with very different microscopic details: a uniaxial magnet, a liquid-gas critical point and a binary
alloy share them. The project asks how a lattice of spins with only nearest-neighbour coupling produces such
behaviour, and how far a computer simulation of finite lattices can extract it.

The two-dimensional Ising model is the right place to ask, because almost every quantity of interest is known exactly.
A simulation can therefore be judged against the truth, not against another simulation.

## 2. The model

Spins $s_i = \pm 1$ sit on the sites of an $L \times L$ square lattice with periodic boundaries, $N = L^2$:
$$H = -J\sum_{\langle ij\rangle} s_i s_j - h\sum_i s_i ,$$
with each nearest-neighbour pair counted once. We set $J = k_B = 1$, so $T$ is measured in units of $J/k_B$ and $h$ in
units of $J$. Thermal averages are canonical, $\langle A\rangle = Z^{-1}\sum_{\{s\}} A\, e^{-H/T}$, with $2^N$ terms.

Per-spin observables: energy $e = \langle H\rangle/N$, magnetization $m = \sum_i s_i/N$, specific heat
$C = (\langle H^2\rangle - \langle H\rangle^2)/(NT^2)$ and susceptibility $\chi = N(\langle m^2\rangle - \langle m\rangle^2)/T$
(derivation.md, Section 6).

## 3. Phase transition and symmetry breaking

At $h = 0$ the Hamiltonian is unchanged when every spin flips. On any finite lattice this symmetry makes
$\langle m\rangle = 0$ at every temperature: the system tunnels between the up and down states, slowly at low $T$ but
always eventually. A phase transition exists only for $N \to \infty$, where the time and the free-energy barrier for that
tunnelling diverge and the symmetry is spontaneously broken below $T_c$. On a finite lattice we therefore use $\langle |m|\rangle$
and $\langle m^2\rangle$, which stay nonzero in the ordered phase, and we must interpret everything as a finite-size version
of the infinite-system behaviour (Section 6).

## 4. Exact results used for comparison

* **Critical temperature.** Kramers and Wannier (1941) showed that the high- and low-temperature expansions map onto
  each other under $\sinh 2K\,\sinh 2K^* = 1$, $K = J/T$. If there is a single transition it must sit at the self-dual
  point, $\sinh 2K_c = 1$, i.e. $T_c = 2/\ln(1+\sqrt2) = 2.269185\ldots$ (derivation.md, Section 5).
* **Free energy and energy.** Onsager (1944) computed the free energy for $h = 0$. The energy per spin is
  $$e(T) = -\coth 2K\left[1 + \frac{2}{\pi}(2\tanh^2 2K - 1)\,K_1(\kappa)\right],\qquad \kappa = \frac{2\sinh 2K}{\cosh^2 2K},$$
  with $K_1$ the complete elliptic integral of the first kind with modulus $\kappa$. At $T_c$, $e = -\sqrt2$, and the specific heat
  diverges logarithmically.
* **Spontaneous magnetization.** Yang (1952): $M(T) = [1 - \sinh^{-4}(2K)]^{1/8}$ for $T < T_c$.
* **Finite lattices.** Kaufman (1949) gave $Z$ exactly for an $L\times L$ torus. Ferdinand and Fisher (1969) derived from it
  $C(T_c, L) = (8/\pi)K_c^2\ln L + \text{const} + O(\ln L/L)$. The project's independent validation uses Kaufman's formula as the
  exact finite-$L$ reference.
* **Critical exponents.**

  | exponent | definition | 2D Ising |
  |---|---|---|
  | $\alpha$ | $C \sim |t|^{-\alpha}$ | 0 (logarithm) |
  | $\beta$ | $M \sim (-t)^{\beta}$ | 1/8 |
  | $\gamma$ | $\chi \sim |t|^{-\gamma}$ | 7/4 |
  | $\nu$ | $\xi \sim |t|^{-\nu}$ | 1 |
  | $\eta$ | $G(r) \sim r^{-(d-2+\eta)}$ at $T_c$ | 1/4 |

  with $t = (T-T_c)/T_c$. They satisfy the scaling relations $\alpha + 2\beta + \gamma = 2$, $\gamma = \nu(2-\eta)$ and hyperscaling
  $d\nu = 2-\alpha$ with $d = 2$, which a reader can check from the table.

## 5. Correlation length, scaling and universality

The connected correlation function $G(r) = \langle s_0 s_r\rangle - \langle s\rangle^2$ decays as $e^{-r/\xi}$ away from $T_c$.
As $T \to T_c$ the correlation length $\xi$ grows without bound, and at $T_c$ the decay becomes a power law. The scaling
hypothesis states that near $T_c$ the singular part of the free energy depends on $t$ and $h$ only through the combination
fixed by $\xi$: lengths are measured in units of $\xi$, and the microscopic lattice spacing drops out. All exponents then
follow from two of them (Section 4).

Universality is the statement that the exponents and certain amplitude ratios depend only on the dimension, the
symmetry of the order parameter and the range of the interactions, not on lattice details. The renormalization group
explains it (Section 8).

## 6. Finite-size scaling

On a lattice of size $L$, $\xi$ cannot exceed $L$, so all singularities are rounded. Finite-size scaling (Fisher and Barber 1972;
Binder 1981) replaces the $\xi$-dependence with $L$: near $T_c$ an observable that diverges as $|t|^{-x}$ obeys
$$Q(T, L) = L^{x/\nu}\, \mathcal{Q}(t L^{1/\nu})$$
with a universal scaling function $\mathcal{Q}$. Three consequences are used:

* at $T = T_c$, $\chi \propto L^{\gamma/\nu}$, $\langle |m|\rangle \propto L^{-\beta/\nu}$ and $C \propto \ln L$ (because $\alpha = 0$);
* the Binder cumulant $U = 1 - \langle m^4\rangle/(3\langle m^2\rangle^2)$ is dimensionless ($x = 0$), so $U(T_c, L)$ tends to a
  universal constant and curves for different $L$ cross at $T_c$, up to corrections to scaling;
* the slope $dU/dT$ at $T_c$ grows as $L^{1/\nu}$.

$U$ goes from $2/3$ in the ordered phase (two delta peaks at $\pm M$) to $0$ in the disordered phase (Gaussian distribution
of $m$). Corrections to scaling are small in the 2D Ising model, but they exist, which is why every fit below is repeated
over several ranges of $L$.

## 7. Monte Carlo sampling

### 7.1 Markov chains

We cannot sum $2^{16384}$ terms for $L = 128$. Markov chain Monte Carlo generates a sequence of configurations whose
distribution converges to $\pi(s) \propto e^{-H(s)/T}$. Sufficient conditions are ergodicity (any state reachable) and
stationarity of $\pi$. The latter is usually guaranteed through detailed balance, $\pi(s)P(s\to s') = \pi(s')P(s'\to s)$.

### 7.2 Metropolis

Propose flipping one spin and accept with probability $\min(1, e^{-\Delta E/T})$, where $\Delta E = 2s_i(\sum_{j\in nn(i)}s_j + h)$.
This satisfies detailed balance for each single-spin move (derivation.md, Section 1). A sweep is $N$ such steps at
randomly chosen sites.

Detailed balance of each move guarantees that $\pi$ is stationary, but not that the chain reaches it. A first version of
this project visited the sites in a fixed checkerboard order. Because Metropolis never rejects a move with
$\Delta E \le 0$, such moves are forced, and the composite sweep turned out not to be irreducible. An exact analysis of
all states of the $3\times3$ and $4\times4$ tori at $h = 0$ found small sets of states that the sweep maps onto each other
deterministically and that the main chain never enters (derivation.md, Section 1). The project's state-histogram test
detected this on the $3\times3$ lattice. Choosing sites at random removes the problem, since any single flip is then
possible from any state.

### 7.3 Wolff cluster updates and critical slowing down

Near $T_c$, the system is made of correlated regions of all sizes up to $\xi$. Single-spin flips change these regions
by diffusion of their boundaries, so the number of sweeps needed to produce an independent configuration grows as
$\tau \sim \xi^z \to L^z$ with $z \approx 2.17$ for Metropolis (Nightingale and Blöte 1996). This is critical slowing down.

The Wolff (1989) algorithm, based on the Fortuin-Kasteleyn representation and on Swendsen and Wang (1987), grows a
cluster from a random seed. It adds aligned neighbours with probability $p = 1 - e^{-2J/T}$ and flips the whole cluster;
the flip is always accepted (derivation.md, Section 2). The clusters have the size distribution of the physical correlated
regions, so large regions are flipped in one step and $z$ is reduced to a small value. Wolff updates are defined here only
for $h = 0$, since a field would require an acceptance step or a ghost spin.

A Wolff sweep in this project is a fixed number $k = \mathrm{round}(N/\langle C\rangle)$ of clusters, which flips about $N$ spins
on average, so that autocorrelation times of both algorithms are measured in comparable units of work. The number
must be fixed: stopping once $N$ spins have been flipped makes the measurement time depend on the state and biases the
averages (derivation.md, Section 3, and writeup.md).

## 8. The renormalization group

Kadanoff (1966) proposed coarse-graining: replace each $b \times b$ block by a single block spin, here by majority rule
with a random choice for ties. If the block spins interact through an Ising-like Hamiltonian with renormalized
couplings $K'$, the map $K \to K' = R(K)$ relates the lattice at length scale $b$ to the original. Wilson (1971) made
this a systematic tool. A fixed point $K^* = R(K^*)$ is scale invariant, as the critical point must be. Linearizing near it,
$K' - K^* = \lambda (K - K^*)$ with $\lambda = b^{1/\nu}$; since lengths shrink by $b$ per step, $\xi' = \xi/b$ gives
$\nu = \ln b / \ln\lambda$ (derivation.md, Section 11). The flow away from $K^*$ in either direction explains why the
critical point is unstable: low temperatures flow to perfect order, high temperatures to infinite temperature.
Universality follows because microscopically different models flow to the same fixed point, whose eigenvalues fix the
exponents.

In practice, $R$ generates many couplings (next-nearest neighbour, four-spin and so on). Instead of computing them, this
project measures the map directly by Monte Carlo RG matching (Swendsen 1979). A lattice of size $L$ blocked $n$ times
and a lattice of size $L/2$ blocked $n-1$ times have the same final size. If the smaller one at temperature $T'$
reproduces the short-range correlations of the larger one at $T$, then $T \to T'$ is one RG step with $b = 2$, read
along the nearest-neighbour coupling direction. This gives an RG map measured from simulated configurations, with
known systematic errors: it is a one-parameter projection, and majority rule is not a perfect RG transformation.

## 9. External field and metastability

A nonzero $h$ breaks the up-down symmetry: $\langle m\rangle$ is nonzero at every $T$, and there is no phase transition for
$h \neq 0$. Below $T_c$ the line $h = 0$ is a first-order transition, where $m$ jumps from $-M$ to $+M$. A lattice
magnetized against a small field is metastable: it must nucleate a critical droplet of the favoured phase, which at low
$T$ takes very long. Sweeping $h$ at finite speed therefore traces a hysteresis loop. The loop is a dynamical effect of
the simulation, not an equilibrium property.

## 10. Limitations

* Results are for finite periodic lattices up to $128 \times 128$. Infinite-system statements are extrapolations,
  with the fit ranges reported.
* Statistical errors assume that runs are much longer than the autocorrelation time; this is checked (run length
  over $\tau$) for every series used.
* The block-spin RG does not compute renormalized couplings and uses a single matched observable at a time. The
  measured $\nu$ from it is expected to carry a systematic error larger than its statistical one.
* Only the nearest-neighbour ferromagnet on the square lattice is simulated. Universality is discussed, not tested on
  other lattices.
