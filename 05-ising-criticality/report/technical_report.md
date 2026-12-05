---
title: "Critical phenomena, universality and real-space renormalization in the Ising model"
subtitle: "Project write-up"
---


# Theory: critical phenomena, universality and real-space renormalization in the Ising model

## The question

A ferromagnet loses its spontaneous magnetization at a critical temperature. Near that point, quantities such as the
susceptibility and the correlation length diverge as powers of $|T - T_c|$. The exponents of those power laws are the
same for systems with very different microscopic details: a uniaxial magnet, a liquid-gas critical point and a binary
alloy share them. The project asks how a lattice of spins with only nearest-neighbour coupling produces such
behaviour, and how far a computer simulation of finite lattices can extract it.

The two-dimensional Ising model is the right place to ask, because almost every quantity of interest is known exactly.
A simulation can therefore be judged against the truth, not against another simulation.

## The model

Spins $s_i = \pm 1$ sit on the sites of an $L \times L$ square lattice with periodic boundaries, $N = L^2$:
$$H = -J\sum_{\langle ij\rangle} s_i s_j - h\sum_i s_i ,$$
with each nearest-neighbour pair counted once. We set $J = k_B = 1$, so $T$ is measured in units of $J/k_B$ and $h$ in
units of $J$. Thermal averages are canonical, $\langle A\rangle = Z^{-1}\sum_{\{s\}} A\, e^{-H/T}$, with $2^N$ terms.

Per-spin observables: energy $e = \langle H\rangle/N$, magnetization $m = \sum_i s_i/N$, specific heat
$C = (\langle H^2\rangle - \langle H\rangle^2)/(NT^2)$ and susceptibility $\chi = N(\langle m^2\rangle - \langle m\rangle^2)/T$
(derivation.md, Section 6).

## Phase transition and symmetry breaking

At $h = 0$ the Hamiltonian is unchanged when every spin flips. On any finite lattice this symmetry makes
$\langle m\rangle = 0$ at every temperature: the system tunnels between the up and down states, slowly at low $T$ but
always eventually. A phase transition exists only for $N \to \infty$, where the time and the free-energy barrier for that
tunnelling diverge and the symmetry is spontaneously broken below $T_c$. On a finite lattice we therefore use $\langle |m|\rangle$
and $\langle m^2\rangle$, which stay nonzero in the ordered phase, and we must interpret everything as a finite-size version
of the infinite-system behaviour (Section 6).

## Exact results used for comparison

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

## Correlation length, scaling and universality

The connected correlation function $G(r) = \langle s_0 s_r\rangle - \langle s\rangle^2$ decays as $e^{-r/\xi}$ away from $T_c$.
As $T \to T_c$ the correlation length $\xi$ grows without bound, and at $T_c$ the decay becomes a power law. The scaling
hypothesis states that near $T_c$ the singular part of the free energy depends on $t$ and $h$ only through the combination
fixed by $\xi$: lengths are measured in units of $\xi$, and the microscopic lattice spacing drops out. All exponents then
follow from two of them (Section 4).

Universality is the statement that the exponents and certain amplitude ratios depend only on the dimension, the
symmetry of the order parameter and the range of the interactions, not on lattice details. The renormalization group
explains it (Section 8).

## Finite-size scaling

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

## Monte Carlo sampling

### Markov chains

We cannot sum $2^{16384}$ terms for $L = 128$. Markov chain Monte Carlo generates a sequence of configurations whose
distribution converges to $\pi(s) \propto e^{-H(s)/T}$. Sufficient conditions are ergodicity (any state reachable) and
stationarity of $\pi$. The latter is usually guaranteed through detailed balance, $\pi(s)P(s\to s') = \pi(s')P(s'\to s)$.

### Metropolis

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

### Wolff cluster updates and critical slowing down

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

## The renormalization group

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

## External field and metastability

A nonzero $h$ breaks the up-down symmetry: $\langle m\rangle$ is nonzero at every $T$, and there is no phase transition for
$h \neq 0$. Below $T_c$ the line $h = 0$ is a first-order transition, where $m$ jumps from $-M$ to $+M$. A lattice
magnetized against a small field is metastable: it must nucleate a critical droplet of the favoured phase, which at low
$T$ takes very long. Sweeping $h$ at finite speed therefore traces a hysteresis loop. The loop is a dynamical effect of
the simulation, not an equilibrium property.

## Limitations

* Results are for finite periodic lattices up to $128 \times 128$. Infinite-system statements are extrapolations,
  with the fit ranges reported.
* Statistical errors assume that runs are much longer than the autocorrelation time; this is checked (run length
  over $\tau$) for every series used.
* The block-spin RG does not compute renormalized couplings and uses a single matched observable at a time. The
  measured $\nu$ from it is expected to carry a systematic error larger than its statistical one.
* Only the nearest-neighbour ferromagnet on the square lattice is simulated. Universality is discussed, not tested on
  other lattices.


# Derivations

Units $J = k_B = 1$, $\beta = 1/T$, $K = \beta J$. $N = L^2$ spins, periodic boundaries. Each section ends with the place where
the result is used or checked.

## Detailed balance and the Metropolis rule

A Markov chain with transition matrix $P(s \to s')$ leaves $\pi$ invariant if $\sum_s \pi(s)P(s\to s') = \pi(s')$. Detailed balance,
$\pi(s)P(s\to s') = \pi(s')P(s'\to s)$, implies it: summing over $s$ gives $\pi(s')\sum_s P(s'\to s) = \pi(s')$.

Write $P = g\,A$, a proposal probability $g$ times an acceptance probability $A$. For a single-spin flip at a chosen site
$g$ is symmetric, so detailed balance needs $A(s\to s')/A(s'\to s) = e^{-\beta\Delta E}$ with $\Delta E = H(s') - H(s)$. The choice
$A = \min(1, e^{-\beta\Delta E})$ satisfies it: if $\Delta E > 0$, the ratio is $e^{-\beta\Delta E}/1$; if $\Delta E \le 0$, it is
$1/e^{\beta\Delta E}$.

Flipping $s_i$ changes only the bonds at site $i$ and its field term:
$$\Delta E = 2 s_i\Big(\sum_{j\in nn(i)} s_j + h\Big).$$

A sweep applies $N$ such moves at randomly chosen sites. Each move leaves $\pi$ invariant, so the sweep does.

**Stationarity is not ergodicity.** The chain converges to $\pi$ only if it is also irreducible (and aperiodic). With
random sites this is immediate: from any state, any single spin can be flipped with probability at least
$N^{-1}e^{-8\beta}$, so every state reaches every other. With a *fixed* site order it can fail. A move with $\Delta E \le 0$
is made with probability 1, so a configuration in which every site, at its turn, has $\Delta E \le 0$ is mapped
deterministically to the next one. If two such configurations map onto each other, they form a closed 2-cycle
that no other state leads into. For the checkerboard order at $h = 0$, an exact enumeration of one-sweep transitions
(branching on every optional move) gives the strongly connected components of the transition graph:

| lattice | main closed class | other closed classes | their Boltzmann weight at $T_c$ |
|---|---|---|---|
| $3\times3$ | 504 states | 4 two-cycles (8 states, $E = -2, 6$) | $1.8\times10^{-3}$ |
| $4\times4$ | 65500 states | 18 two-cycles (36 states, $E = 0$, $M = 0$) | $6.5\times10^{-6}$ |

The transition matrix of the $3\times3$ sweep built explicitly satisfies $\pi P = \pi$ to $3\times10^{-17}$ and has eigenvalue
1 five times and eigenvalue $-1$ four times: stationary, but reducible and partly periodic. The run then samples $\pi$
restricted to the main class. A field $h \neq 0$ makes the $\Delta E = 0$ moves optional, which is why the same test
passed with $h = 0.3$.

*Check:* the visit frequencies of all 512 states of a $3\times3$ lattice, with and without a field (E1).

## Wolff cluster algorithm

**Fortuin-Kasteleyn.** For each bond, $e^{K s_is_j} = e^{K}\left[(1-p) + p\,\delta_{s_is_j}\right]$ with $p = 1 - e^{-2K}$. Check:
for $s_i = s_j$ the right side is $e^K$; for $s_i \ne s_j$ it is $e^K(1-p) = e^{-K}$. Expanding the product over bonds turns
$Z$ into a sum over spins and bond configurations. A bond is "occupied" with weight $p$ only between equal spins.

**Wolff move.** Pick a random seed site. Add each neighbour that has the seed's sign with probability $p$, repeat from
the added sites, and flip the resulting cluster $c$. Consider the reverse move, which grows the same cluster from the
same seed in the flipped configuration. Inside the cluster both moves make the same choices. The only difference is at
the boundary $\partial c$. In the forward move, every boundary bond to a spin equal to the cluster spin was rejected,
with probability $(1-p)^{n_=}$. In the reverse move the roles of equal and unequal boundary neighbours are swapped,
giving $(1-p)^{n_{\ne}}$. Hence
$$\frac{P(s\to s')}{P(s'\to s)} = (1-p)^{n_= - n_{\ne}} = e^{-2K(n_= - n_{\ne})}.$$
Flipping the cluster changes the energy by $\Delta E = 2(n_= - n_{\ne})$ (each formerly satisfied boundary bond costs 2,
each formerly unsatisfied one gains 2), so $\pi(s')/\pi(s) = e^{-2K(n_= - n_{\ne})}$. This equals the transition ratio
above, so detailed balance holds with acceptance 1. The same seed can be chosen with the same probability in both
directions. A field $h$ would add $e^{-\beta h\Delta M}$, which is not compensated, so the code refuses $h \neq 0$.

*Check:* $3\times3$ state histograms with Wolff at $T = 2.5$ and $T = 1.8$ (E1), and $4\times4$ exact enumeration.

## Why a Wolff "sweep" must contain a fixed number of clusters

Each cluster flip leaves $\pi$ invariant, so any fixed sequence of them does too. Suppose instead the code measures
whenever the cumulative number of flipped spins first exceeds $N$ (the project's first implementation did this). The
number of flips before a measurement then depends on the cluster sizes, which depend on the configuration. A
measurement is taken at a stopping time correlated with the state, and the measured configurations are not
distributed as $\pi$.

A simple way to see the direction of the bias: the condition "the last cluster brought the total over $N$" is more
likely to be met by a large cluster, and a large cluster is more likely in an ordered configuration. Ordered states
are oversampled, so $\langle e\rangle$ is too low and $\langle |m|\rangle$ too high. On the $4\times4$ lattice at $T = 2.5$ the
first implementation gave $\langle e\rangle = -1.595$ against the exact $-1.379$, and $\langle |m|\rangle = 0.851$ against
$0.765$. With $k$ fixed after equilibration, the deviations dropped to the statistical level ($|z| < 2$ at four
temperatures).

*Check:* E1 (exact enumeration, both algorithms) and the Metropolis-Wolff agreement at $T_c$ (E3, E4).

## Small lattices exactly

All $2^N$ states of $N \le 16$ are enumerated and Boltzmann sums done directly. A useful hand check is the $2\times2$
torus: with periodic boundaries each nearest-neighbour pair appears twice, the allowed energies are $-8, 0, +8$ with
degeneracies $2, 12, 2$, and $Z = 2e^{8K} + 12 + 2e^{-8K}$. This is also a warning: the smallest periodic lattices double
count bonds and are not representative of the thermodynamic limit.

*Check:* tests/test_ising.py; figure exact_comparison.

## Kramers-Wannier duality and $T_c$

**High temperature.** $e^{Ks_is_j} = \cosh K(1 + s_is_j\tanh K)$. Expanding the product over the $2N$ bonds, the sum over
spins kills every term in which some spin appears an odd number of times. What remains are closed graphs on the lattice:
$$Z = 2^N\cosh^{2N}K\sum_{\text{closed graphs }G}(\tanh K)^{|G|}.$$

**Low temperature.** Start from the ordered state and draw the boundaries between up and down domains on the dual
lattice (also square). Each unit of boundary costs $2K$:
$$Z = 2e^{2NK}\sum_{\text{closed graphs }G^*}e^{-2K|G^*|}.$$

The two graph sums are the same function of their arguments, so $\tanh K^* = e^{-2K}$ maps the high-temperature
expansion at $K^*$ onto the low-temperature expansion at $K$. Equivalently, $\sinh 2K\sinh 2K^* = 1$. If the free energy has
exactly one singularity, it must lie at the fixed point $K = K^*$, i.e. $\sinh 2K_c = 1$:
$$K_c = \tfrac12\ln(1+\sqrt2) = 0.440687\ldots,\qquad T_c = 2/\ln(1+\sqrt2) = 2.269185\ldots$$

The same dual coupling gives the exact correlation length above $T_c$, $1/\xi = 2(K^* - K)$ (used in `exact.py` only to
judge finite-size effects at the Onsager comparison temperatures).

## Fluctuation relations

With $Z = \sum e^{-\beta H}$: $\langle H\rangle = -\partial_\beta\ln Z$ and $\partial_\beta\langle H\rangle = -(\langle H^2\rangle - \langle H\rangle^2)$. Hence
$$C = \frac{1}{N}\frac{\partial\langle H\rangle}{\partial T} = \frac{\beta^2}{N}\left(\langle H^2\rangle - \langle H\rangle^2\right).$$
Similarly, with $M = \sum_is_i$, $\partial_h\langle M\rangle = \beta(\langle M^2\rangle - \langle M\rangle^2)$, so
$\chi = \partial\langle m\rangle/\partial h = \beta(\langle M^2\rangle - \langle M\rangle^2)/N$. On a finite lattice at $h = 0$ we have $\langle M\rangle = 0$. Two
estimators follow: $\chi = \beta\langle M^2\rangle/N$, used for scaling at $T_c$, and $\chi' = \beta(\langle M^2\rangle - \langle|M|\rangle^2)/N$, which stays
finite below $T_c$ and is used for the peaks. Both scale as $L^{\gamma/\nu}$ at $T_c$.

## Autocorrelation and the error of a mean

For a stationary series $x_t$ with variance $\sigma^2$ and normalized autocorrelation $\rho(t)$,
$$\mathrm{Var}\Big(\frac1n\sum_{t=1}^n x_t\Big) = \frac{\sigma^2}{n}\Big[1 + 2\sum_{t=1}^{n-1}\Big(1 - \frac tn\Big)\rho(t)\Big] \simeq \frac{\sigma^2}{n}\,2\tau_{\rm int},\qquad \tau_{\rm int} = \frac12 + \sum_{t\ge1}\rho(t).$$
The naive error $\sigma/\sqrt n$ is too small by $\sqrt{2\tau_{\rm int}}$. Summing the noisy estimated $\rho(t)$ to $n$ diverges in
variance, so the sum is cut at the smallest window $W \ge c\,\tau_{\rm int}(W)$ with $c = 6$ (Sokal 1997). The relative error of
$\tau_{\rm int}$ is approximately $\sqrt{2(2W+1)/n}$. For an AR(1) process $x_t = \phi x_{t-1} + \epsilon_t$, $\rho(t) = \phi^t$ and
$\tau_{\rm int} = \frac12(1+\phi)/(1-\phi)$, a unit test of the estimator.

**Blocking** (Flyvbjerg and Petersen 1989). Average consecutive blocks of length $b$ and compute the naive error of the
block means. For $b \gg \tau_{\rm int}$ the blocks are independent and the naive error reaches a plateau equal to
$\sigma\sqrt{2\tau_{\rm int}/n}$. The two methods are independent estimates of the same quantity, which is the content of the
`blocking_vs_tau` check.

## Jackknife

For a nonlinear function $f$ of means, such as $C$ or $U$, split the data into $n_b$ blocks longer than $\tau$. Let
$\hat f_{(i)}$ be $f$ evaluated with block $i$ removed and $\bar f_{(\cdot)}$ their average. Then
$$\hat f_{\rm JK} = n_b\hat f - (n_b - 1)\bar f_{(\cdot)},\qquad \sigma^2_{\rm JK} = \frac{n_b - 1}{n_b}\sum_i\big(\hat f_{(i)} - \bar f_{(\cdot)}\big)^2.$$
The first removes the $O(1/n)$ bias of $f$; for $f$ linear, $\sigma_{\rm JK}$ reduces to the standard error of the block means (unit
test). All errors of $C$, $\chi$, $U$, crossings and slopes in this project are jackknife errors with $n_b = 40$.

## Single-histogram reweighting

A sample from $\pi_\beta$ also contains information about nearby $\beta'$:
$$\langle A\rangle_{\beta'} = \frac{\sum_s A(s)e^{-(\beta'-\beta)E(s)}e^{-\beta E(s)}}{\sum_s e^{-(\beta'-\beta)E(s)}e^{-\beta E(s)}} = \frac{\langle A\,e^{-(\beta'-\beta)E}\rangle_\beta}{\langle e^{-(\beta'-\beta)E}\rangle_\beta}$$
(Ferrenberg and Swendsen 1988). With $h = 0$, $E$ is the interaction energy. The method is reliable while the reweighted
energy distribution overlaps well with the sampled one, i.e. $|\Delta\beta|\,\sigma_E \lesssim 1$, where $\sigma_E \approx T\sqrt{NC}$. On
the simulated grid (spacing 0.0125 in $T$), reweighting is used only up to half a grid step, $|\Delta T| \le 0.00625$. For
$L = 128$ at $T_c$, $|\Delta\beta|\sigma_E \approx 0.00625\sqrt{NC}/T \approx 0.6$.

*Check:* `reweighting_consistency`, which compares $U$ reweighted from each grid point to its neighbour with the
neighbour's direct value.

## Finite-size scaling

The singular part of the free energy density of a system of size $L$ is assumed to scale as
$f_s(t, h, L^{-1}) = b^{-d}f_s(b^{1/\nu}t, b^{y_h}h, b/L)$ for any $b$. Choosing $b = L$:
$f_s = L^{-d}\mathcal F(tL^{1/\nu}, hL^{y_h})$. Derivatives in $h$ give
$$m \sim L^{-d + y_h}\,\mathcal M(tL^{1/\nu}),\qquad \chi \sim L^{-d + 2y_h}\,\mathcal X(tL^{1/\nu}).$$
With $\beta/\nu = d - y_h$ and $\gamma/\nu = 2y_h - d$ this gives $\langle|m|\rangle \propto L^{-\beta/\nu}$ and $\chi \propto L^{\gamma/\nu}$ at $t = 0$.
The ratio $U$ of moments of $m$ is scale invariant, $U = \mathcal U(tL^{1/\nu})$, so
$$\frac{dU}{dT}\Big|_{T_c} = \frac{L^{1/\nu}}{T_c}\,\mathcal U'(0) \propto L^{1/\nu},$$
and $U(T_c, L) = \mathcal U(0)$ is independent of $L$: Binder curves cross at $T_c$. Corrections to scaling add terms like
$L^{-\omega}$ to all of these, which shift the crossing of $L$ and $2L$ by $O(L^{-\omega - 1/\nu})$.

For $\alpha = 0$ the power law degenerates into a logarithm. Ferdinand and Fisher (1969) obtained from Kaufman's exact
solution $C(T_c, L) = \frac{8}{\pi}K_c^2\left[\ln L + 0.1909\ldots\right] + O(\ln L/L)$, where the coefficient is
$(8/\pi)K_c^2 = 0.49454$. The independent validation checks this coefficient numerically from Kaufman's formula before the project uses it.

## Linearized RG and the matching method

Let $T' = R(T)$ be one RG step with scale factor $b$ along the temperature direction, with fixed point $T^* = R(T^*)$. Near it
$T' - T^* \approx \lambda(T - T^*)$, $\lambda = R'(T^*)$. Correlation lengths in lattice units transform as $\xi(T') = \xi(T)/b$. With
$\xi \propto |T - T^*|^{-\nu}$, this gives $|\lambda|^{-\nu} = b^{-1}$, so
$$\nu = \frac{\ln b}{\ln\lambda}.$$
$\lambda > 1$ means $T^*$ is unstable, i.e. temperature is a relevant direction.

**Matching** (Swendsen 1979). Let $\langle O\rangle_{L,n}(T)$ be a short-range observable of the configuration blocked $n$ times
from size $L$. If blocking is an exact RG, the $L$ system blocked $n$ times at $T$ equals the $L/2$ system blocked $n-1$
times at $T' = R(T)$, because both are $n-1$ RG steps away from the same $L/2^{\,n}$-size lattice:
$$\langle O\rangle_{L,n}(T) = \langle O\rangle_{L/2,\,n-1}(T').$$
Comparing at equal final size cancels most finite-size effects. The equation is solved for $T'$ by interpolating the
smaller system's data on the temperature grid. In practice, majority rule is not exact. The RG generates further
couplings, and matching one observable projects the flow onto one direction, so the measured $\lambda$ depends somewhat on
the observable and on $n$. Larger $n$ makes the result closer to the fixed point.

## Kaufman's finite-lattice partition function

For the $L\times L$ torus (Kaufman 1949; in the form of Ferdinand and Fisher 1969),
$$Z = \tfrac12(2\sinh2K)^{N/2}\sum_{i=1}^4 Z_i,\qquad Z_{1,2} = \prod_{r=0}^{L-1}2\left\{\begin{smallmatrix}\cosh\\ \sinh\end{smallmatrix}\right\}\tfrac L2\gamma_{2r+1},\quad Z_{3,4} = \prod_{r=0}^{L-1}2\left\{\begin{smallmatrix}\cosh\\ \sinh\end{smallmatrix}\right\}\tfrac L2\gamma_{2r},$$
with $\cosh\gamma_l = \cosh2K\coth2K - \cos(\pi l/L)$ for $l \ge 1$ and the signed $\gamma_0 = 2K + \ln\tanh K$. The sign of $\gamma_0$ changes at $K_c$ and
makes $Z_4$ negative below $T_c$. The validation code evaluates $\ln Z$ at 50 digits and differentiates it numerically.
It first reproduces brute-force enumeration of the $3\times3$ and $4\times4$ lattices to $10^{-12}$, then supplies exact $e(T_c, L)$
and $C(T_c, L)$ for every simulated $L$.


# Ising project: what I did and what I found

These are my notes for the project, written after the final run. The physics is in `theory.md` and the derivations
in `derivation.md`. It took me three full runs to get here, and the first two are described below because what went
wrong in them taught me more than the final numbers did.

## Setup

### Code

| file | content |
|---|---|
| `src/ising.py` | lattice, energy, Metropolis random-site sweep, Wolff cluster, fixed-k Wolff sweep, adaptive Wolff equilibration, state histogram (numba) |
| `src/exact.py` | exact enumeration up to $4\times4$, Onsager energy, Yang magnetization, exact $\xi$ above $T_c$ |
| `src/stats.py` | autocorrelation (FFT), $\tau_{\rm int}$ with automatic window, blocking, jackknife, weighted fits, parametric bootstrap |
| `src/rg.py` | majority-rule block spins ($b = 2$, random tie break), short-range observables, matching interpolation |
| `src/experiments.py` | E1-E7, reweighting and jackknife of derived quantities, crossing search, exponent fits, RG matching |
| `src/run_all.py` | runs everything and writes `results/`, 19 checks (thresholds set before the big run) |
| `src/interface.py` | `sample(L, T, n_eq, n_meas, seed)` (Metropolis), what the tests call |
| `validation/check_independent.py` | Kaufman's exact finite-lattice $Z$; imports nothing from `src/` |
| `validation/js_core_check.js` | the browser engine against $4\times4$ exact enumeration |

### Experiments

| | content | lattice, algorithm | length |
|---|---|---|---|
| E1 | exact enumeration $L = 2, 3, 4$; MC at 6 temperatures; state histograms $3\times3$ | Metropolis and Wolff | $2\times10^5$ sweeps; histograms $10^6$ samples, every 50 sweeps |
| E2 | Onsager energy and Yang magnetization at 8 temperatures | $L = 64$, Wolff | $2\times10^4$ |
| E3 | $\tau_{\rm int}$ of $|m|$ and $e$ at $T_c$, $L = 8 \ldots 128$; blocking | both | Metropolis $10^5$ to $3\times10^5$; Wolff $5\times10^4$ |
| E4 | FSS: 21 temperatures in $[2.15, 2.40]$ plus exact $T_c$; block-spin observables | $L = 8 \ldots 128$, Wolff | $4\times10^4$ ($L \le 16$) down to $1.2\times10^4$ ($L = 128$) |
| E5 | field $h \in [-0.5, 0.5]$ at three temperatures; hysteresis at $T = 1.5, 2.0$ | $L = 32$, Metropolis | 5000; loops 200 sweeps per field value |
| E6 | RG matching from the E4 block-spin data | pairs $(128, n) / (64, n-1)$ and $(64, n)/(32, n-1)$ | |
| E7 | hot and cold starts at $T = 2.0$, $T_c$, $3.0$; 3 replicas | $L = 64$, Metropolis | 5000 |

Equilibration: 1000 to 5000 sweeps, thrown away. For E4, the equilibration time is more than 100 Wolff autocorrelation
times at every point (Wolff $\tau_{\rm int} \lesssim 3$). For E3, Metropolis at $L = 128$ uses 5000 sweeps, several times
$\tau_{\rm int}$, from a random start.

### Analysis choices

I decided all of these before the big run, so I couldn't tune them to make the numbers look nicer.

* **Error bars.** Errors on means and on nonlinear functions of means ($C$, $\chi$, $U$, crossings, slopes) use the jackknife
  over 40 blocks; each block is far longer than $\tau_{\rm int}$ (checked by `run_length`). Blocking errors and the
  $\tau_{\rm int}$ formula are compared for one Metropolis series.
* **Reweighting.** Single-histogram reweighting only from the nearest simulated temperature (at most half a grid step,
  0.00625). The leave-one-block-out samples are reweighted consistently, so the jackknife includes the reweighting.
* **Binder crossings.** For each pair $(L, 2L)$: scan $T \in [2.20, 2.34]$ in steps of 0.0005, find the sign change of
  $U_L - U_{2L}$ by linear interpolation, in the full sample and in each paired leave-one-block-out sample. The two lattices are
  independent, so deleting block $i$ from both is a valid jackknife of the joint estimate.
* **Exponents.** Weighted least squares of $\ln Q$ against $\ln L$ at the exact $T_c$, for $Q = \chi = \beta N\langle m^2\rangle$,
  $\langle|m|\rangle$ and $-dU/dT$ (central reweighted difference, $\pm 0.003$). The primary fit range is $L \ge 16$; $L \ge 8$ and
  $L \ge 32$ are reported to show the drift. Errors are from the fit covariance, and I cross-checked them with a parametric bootstrap
  (2000 resamples). $\nu = 1/(1/\nu)$, $\gamma = (\gamma/\nu)\,\nu$, $\beta = (\beta/\nu)\,\nu$ and $\eta = 2 - \gamma/\nu$ with propagated errors. I never use the
  exact exponents as inputs; the only exact thing going in is that I fit at the exact $T_c$. The crossing analysis
  gives a separate $T_c$ estimate.
* **Specific heat.** Linear fit of $C(T_c, L)$ against $\ln L$, compared with the Ferdinand-Fisher coefficient
  $(8/\pi)K_c^2 = 0.4945$, which `validation/check_independent.py` recomputes from Kaufman's formula.
* **Dynamic exponents.** Fit of $\ln\tau_{\rm int}$ against $\ln L$ for $L \ge 16$, weighted by the error estimate of
  $\tau_{\rm int}$.
* **RG.** For each pair and each of two observables (nearest- and next-nearest-neighbour correlation), $T'$ is found by linear
  interpolation of the smaller system's data on the temperature grid. $\lambda$ and $T^*$ come from a straight-line fit of $T'$
  against $T$ for $|T - T_c| \le 0.04$, and $\nu_{\rm RG} = \ln 2/\ln\lambda$.

**Thresholds.** For checks that compare finite-$L$ data with an exact finite-$L$ result (enumeration, Kaufman), or with
an infinite-$L$ result where the finite-size correction is exponentially small (Onsager and Yang at $L = 64$ away from
$T_c$), I require $|z| < 4$. With up to 48 $z$-values per check, the largest should be around 3 if the errors are right. For exponents I require $|{\rm measured} - {\rm exact}| < 3\sigma + \delta$, where $\delta$ is an allowance for
corrections to scaling that I picked before the run: 0.01 for $\gamma/\nu$ and $\beta/\nu$, 0.05 for $1/\nu$, 0.03 for the $\ln L$
coefficient of $C$. I'm writing them down so you can judge whether they're reasonable, and I didn't touch them after seeing
the results. The Binder crossing of the largest pair must lie within $3\sigma$ of the exact $T_c$, with no allowance.

### Bugs I found in test runs

These came up in small test runs before the first full run:

1. **Biased Wolff measurements.** My first Wolff sweep flipped clusters until at least $N$ spins had been flipped, then
   measured. On $4\times4$ at $T = 2.5$ this gave $\langle e\rangle = -1.595$ against the exact $-1.379$. It took me a while to see why: the stopping rule
   correlates the measurement time with the state (derivation.md, Section 3). Now a sweep is a fixed number $k$ of
   clusters, chosen once after equilibration, and all $L = 3, 4$ comparisons agree within $|z| < 2$.
2. **Cost of the first fix.** Choosing $k$ from a random start near $T_c$ gave $k \approx N/1.5$. As the lattice ordered, the
   clusters grew and equilibration became very slow (I killed a test with $L = 256$ after 10 minutes). Equilibration
   now uses the adaptive rule (flip until $N$ spins), which is harmless because nothing is measured there; $k$ is fixed
   afterwards.
3. **Detailed-balance test.** With samples every 4 sweeps, two of the four $3\times3$ histograms gave chi-square p-values
   of $3\times10^{-5}$ and $4\times10^{-4}$. Wolff updates at $T = 1.8$ flip nearly the whole lattice, so the sign of the state
   has a period-2 memory, and the counts were not independent. The chi-square statistic assumes independence. I raised the
   thinning to 50 sweeps and left the test and its threshold alone.
4. **Unit tests.** Two of my test expectations were wrong and one function had a removable singularity. $U$ for
   independent spins is $2/(3N)$, not 0. A cold start at $T = 1$ can show a single flipped spin, at rate $e^{-8}$ per site
   (I checked this separately). The Onsager formula evaluated $0\cdot\infty$ at exactly $T_c$; it now returns the limit $-\sqrt2$.

### First full run: the ergodicity bug

The first full run (788 s) passed 18 of 19 checks. The detailed-balance histogram failed for one
of its four chains: Metropolis on the $3\times3$ torus at $T = 2.5$, $h = 0$, with $\chi^2 = 3395$ for 511 degrees of freedom,
while the same sampler with $h = 0.3$ and both Wolff chains passed. Here's how I tracked it down:

1. Thinning by 49, 50 or 51 sweeps, or by 1 or 2, gave the same $\chi^2/\mathrm{dof} \approx 2.7$ at $3\times10^5$ samples, and the
   ratio grew with the number of samples: a bias, not correlated noise or a parity effect of the thinning.
2. Two independent seeds deviated from the Boltzmann weights in the same way (the $E = -2$, $|M| = 1$ class was
   underpopulated by about 9 standard errors in both), and only 504 of 512 states were visited.
3. The exact $512\times512$ transition matrix of one sweep satisfies $\pi P = \pi$ to $3\times10^{-17}$, yet has eigenvalue 1 five
   times. A strongly-connected-component analysis of the one-sweep transition graph
   (`validation/sweep_ergodicity_analysis.py`) showed four closed 2-cycles outside the main class for $L = 3$ and 18 for
   $L = 4$ (derivation.md, Section 1).

So the checkerboard sweep order itself was the problem. I replaced it with random site selection, which is irreducible
by construction, in `src/ising.py` and in the browser engine. On the $3\times3$ torus the histogram test then gave $\chi^2/\mathrm{dof} = 0.99$ ($T = 2.5$)
and 1.01 ($T = 4$). I kept all 19 checks and their thresholds as they were and reran everything.

To be fair to the first run, the effect on the first run's even-lattice data was below its resolution: on $4\times4$ the unreachable
states carry Boltzmann weight $6.5\times10^{-6}$ at $T_c$, and the first run's other Metropolis checks (exact $4\times4$
comparison, agreement with Wolff at $T_c$ for $L = 8$ to 128, hot and cold starts) had passed. So for those lattices it was
mostly a formality, but it was still a real bug, and I didn't use any numbers from that run. Random-site sweeps are
about twice as slow per sweep at $L = 128$ (memory access), and their autocorrelation times in sweeps differ from those
of the checkerboard order; the reported dynamic exponents refer to random-site updates.

### Second full run: Metropolis runs too short at large L

The second full run (random-site Metropolis, 1011 s) passed 18 of 19 checks. The detailed-balance histogram now
passed ($p = 0.032$, lowest of four chains). `algorithms_agree_at_tc` failed: at $L = 128$ the Metropolis Binder cumulant
was $0.6355 \pm 0.0053$ against Wolff's $0.6090 \pm 0.0009$ ($z = 4.84$), with $\chi$ and $e$ displaced in the same, more ordered,
direction ($z = 3.3$ and $-2.5$), and smaller displacements of the same sign at $L = 64$. Agreement for $L \le 32$ was within
$|z| < 1$.

The random-site sweep has longer autocorrelation times in sweep units than the checkerboard sweep of the first run:
$\tau_{\rm int}(|m|) = 762 \pm 188$ at $L = 64$ and $1736 \pm 647$ at $L = 128$. With 300000 sweeps in 40 jackknife blocks, each block
spanned only about $4\tau$ at $L = 128$, so the blocks were correlated and the error bars too small. To tell a sampler
bias apart from a short-run fluctuation, I ran two independent Metropolis chains at $L = 64$ with 20000 equilibration
sweeps and 600000 measured sweeps each (just a diagnostic, not part of the reported results). Pooled, they gave
$U = 0.6155 \pm 0.0031$, $\chi = 705.1 \pm 8.4$, $e = -1.42457 \pm 0.00100$, against Wolff's $0.6139 \pm 0.0013$, $705.4 \pm 3.8$ and
$-1.42525 \pm 0.00077$; the exact finite-lattice energy is $-1.42394$. So the sampler is fine; the failed
comparison just came from a run that was too short for the slower dynamics.

For the third run I set the Metropolis run lengths at $T_c$ with a simple rule: each of the 40 blocks spans at
least $15\,\tau_{\rm int}(|m|)$, with $\tau$ taken from the second run. This gives 600000 sweeps at $L = 64$ and 1200000 at
$L = 128$. I also raised equilibration from 5000 to 20000 sweeps (more than $10\tau$ at $L = 128$). Thresholds stayed the same,
and everything under Results is from the third run.

## Results

Numbers are from the third full run (`experiment_results/*.json`, `experiment_results/metrics.json`,
`experiment_results/checks.json`; 2067 s on two cores), from `validation/`, and, where
stated, from the two earlier runs described above. All 19 checks passed in the third run.
$J = k_B = 1$; $T_c = 2/\ln(1+\sqrt2) = 2.269185$.

### Are the samplers correct?

Before trusting anything about critical behaviour, I wanted both samplers to get known answers right. On the $4\times4$ lattice
(65536 states, summed exactly) the Metropolis and Wolff averages of $e$, $C$, $\langle|m|\rangle$ and $U$ at six temperatures agree
with exact enumeration, the largest deviation being $2.85\sigma$ among 48 comparisons. On the $3\times3$ lattice the visit
frequencies of all 512 states, sampled every 50 sweeps ($10^6$ samples), are consistent with the Boltzmann weights: $p$-values
0.032 (Metropolis, $T = 2.5$), 0.75 (Metropolis, $h = 0.3$), 0.92 (Wolff, $T = 2.5$) and 0.29 (Wolff, $T = 1.8$, where 51 states of
very small weight were not visited).

This histogram test is the one that failed in the first full run. A fixed-order Metropolis sweep satisfies
$\pi P = \pi$ but is not irreducible at $h = 0$: it has closed 2-cycles that the main chain never enters (derivation.md,
Section 1, and above). This test caught a bug that every other check had missed, because on the
lattices used for physics the unreachable states carried weight below $10^{-5}$. The sampler now chooses sites at random.

On $64\times64$, energies agree with Onsager's infinite-lattice result to within $2.1\sigma$ at eight temperatures away from $T_c$,
and $\langle|m|\rangle$ agrees with Yang's spontaneous magnetization to within $1.2\sigma$ at four temperatures below $T_c$. At
$T = 1.5$, for example, $e = -1.95111 \pm 0.00007$ against $-1.95112$ and $\langle|m|\rangle = 0.98649 \pm 0.00002$ against $0.98650$. Above $T_c$,
$\langle|m|\rangle$ stays finite on a finite lattice (0.0998 at $T = 2.5$), as it must, since it measures the typical size of
fluctuations of $m$ and not a spontaneous magnetization. `validation/check_independent.py` also compares Monte Carlo energies and
specific heats with Kaufman's exact finite-lattice partition function.

### Autocorrelation and critical slowing down

At $T_c$ the integrated autocorrelation time of $|m|$ for random-site Metropolis, in sweeps, is

| $L$ | 8 | 16 | 32 | 64 | 128 |
|---|---|---|---|---|---|
| Metropolis $\tau(\|m\|)$ | $9.2 \pm 0.4$ | $43 \pm 4$ | $162 \pm 23$ | $790 \pm 140$ | $2750 \pm 650$ |
| Wolff $\tau(\|m\|)$ | 1.54 | 1.17 | 1.60 | 1.46 | 1.93 |

A weighted fit for $L \ge 16$ gives $z = 2.04 \pm 0.10$ for $|m|$ and $1.57 \pm 0.06$ for the energy. The accepted value for local
Metropolis-type dynamics of the 2D Ising model is $z \approx 2.17$ (Nightingale and Blöte 1996); the estimate here is $1.3\sigma$
below it, from four sizes and with $\tau$ errors of 15-25 % at the largest sizes. The energy relaxes faster than the
magnetization, as is usual: it is a local quantity, while $m$ needs whole domains to change. Wolff times stay between 1
and 2 sweeps up to $L = 128$. Their $L$ dependence is not a clean power law ($\chi^2/{\rm dof} = 19$ for a fit), partly because the
number of clusters per sweep $k$ is an integer that changes with $L$ and sets the time unit. The cost per sweep is
1.16 ms for Metropolis and 1.64 ms for Wolff at $L = 128$, so for $|m|$ at $T_c$ Wolff is about 1000 times more efficient
per unit of computer time on the largest lattice.

This is why the error of a mean has to include $\tau$. For Metropolis at $L = 32$ the naive standard error of $\langle|m|\rangle$ is $3.7\times10^{-4}$; the
blocking curve rises and levels off at $6.2\times10^{-3}$, while $\sigma_{\rm naive}\sqrt{2\tau} = 6.7\times10^{-3}$ for $\tau = 162$. The two estimates
differ by 7 %, and ignoring the correlation would have understated the error by a factor 17 (`autocorrelation.png`).

The same Metropolis runs compare the two algorithms at $T_c$. For $L \le 64$ the largest deviation in $e$, $U$ or $\chi$ is
$1.15\sigma$. At $L = 128$ the Metropolis Binder cumulant ($0.6282 \pm 0.0055$), susceptibility ($2491 \pm 56$) and energy
($-1.42127 \pm 0.00105$) lie $3.4\sigma$, $3.1\sigma$ and $2.4\sigma$ from the Wolff values on the ordered side, and the Metropolis energy lies
$2.1\sigma$ below Kaufman's exact $-1.41908$, while Wolff ($-1.41914 \pm 0.00032$) agrees with it. The check passed at its
threshold of $4\sigma$, but the offset has the same sign as the $4.8\sigma$ failure of the second run, and the two runs share
their random-number stream (the third run continues the second's). The measured $\tau = 2750$ is also larger than the
1736 used to size the run, so the 40 jackknife blocks are about $11\tau$ long rather than the intended $15\tau$.

This bugged me, so to decide between a sampler bias and an underestimated error I ran two more Metropolis chains at
$L = 128$ with new seeds, 40000 equilibration sweeps and 1200000 measured sweeps each (a diagnostic, separate from the main run;
script and log in `validation/diagnostics/`). Pooled, they give $U = 0.6125 \pm 0.0050$, $\chi = 2356 \pm 41$ and
$e = -1.41920 \pm 0.00073$: within $0.5\sigma$ of Wolff and of Kaufman's exact energy. Their two estimates of $\tau(|m|)$, 3279 and 2218,
differ by 50 %, which shows how poorly $\tau$ is known from a run of a few hundred $\tau$. The random-site Metropolis sampler
is therefore unbiased at $L = 128$; the offset of the production chain is a slow fluctuation that its error bars, computed
from blocks only about $11\tau$ long, understate. The lesson for me is that Metropolis data at $T_c$ on lattices of this
size need runs of thousands of $\tau$, or several independent chains, before their error bars can be trusted.

None of the finite-size scaling results below uses Metropolis data; they come from Wolff runs only.

### Locating $T_c$

Binder cumulants of successive sizes, computed by single-histogram reweighting of Wolff runs at 21 temperatures from 2.15 to 2.40 plus
$T_c$ for each size and with jackknife errors over pairs of sizes, cross at

| sizes | $T_{\rm cross}$ | deviation from $T_c$ | $U_{\rm cross}$ |
|---|---|---|---|
| 8, 16 | $2.2602 \pm 0.0039$ | $-2.3\sigma$ | 0.616 |
| 16, 32 | $2.2715 \pm 0.0018$ | $+1.3\sigma$ | 0.609 |
| 32, 64 | $2.2712 \pm 0.0017$ | $+1.2\sigma$ | 0.610 |
| 64, 128 | $2.2668 \pm 0.0009$ | $-2.8\sigma$ | 0.619 |

The crossings scatter around $T_c$ without a visible drift; corrections to scaling are of the order of $10^{-3}$ in
temperature here. The largest-size crossing lies $2.8\sigma$ below $T_c$, within the pre-set check threshold of $3\sigma$ but at its
edge; its error comes from the Binder cumulants of only two runs, and the slope of $U$ at the crossing is small, so a
modest error in $U$ becomes a larger one in $T$. The crossing values of $U$ are near 0.61, consistent with the known
universal value 0.6107 for periodic square lattices. Reweighting was checked against direct runs at intermediate
temperatures (largest deviation $2.8\sigma$).

The susceptibility peaks (connected susceptibility, from reweighting) move towards $T_c$ with $L$: 2.334 ($L = 32$), 2.301
($L = 64$), 2.286 ($L = 128$); for $L = 8, 16$ the maximum lies beyond the scanned range. This is the familiar shift
$T_{\rm peak} - T_c \propto L^{-1/\nu}$, but three points are too few for an independent estimate of $\nu$.

### Critical exponents from finite-size scaling at $T_c$

Power-law fits of Wolff data at the exact $T_c$, for $L$ from the indicated minimum to 128:

| $L_{\min}$ | $\gamma/\nu$ | $\beta/\nu$ | $1/\nu$ (Binder slope) | slope of $C$ vs $\ln L$ |
|---|---|---|---|---|
| 8 | $1.7519 \pm 0.0019$ | $0.1243 \pm 0.0012$ | $0.82 \pm 0.08$ | $0.499 \pm 0.011$ |
| 16 | $1.7530 \pm 0.0031$ | $0.1233 \pm 0.0020$ | $0.81 \pm 0.10$ | $0.484 \pm 0.020$ |
| 32 | $1.7416 \pm 0.0054$ | $0.1302 \pm 0.0035$ | $0.69 \pm 0.11$ | $0.512 \pm 0.038$ |
| exact | 1.75 | 0.125 | 1 | 0.4945 |

The ratios $\gamma/\nu$ and $\beta/\nu$ agree with the exact values to $1\sigma$ for $L_{\min} = 8$ and 16 and to $1.6\sigma$ and $1.5\sigma$ for
$L_{\min} = 32$. The $\chi^2$ per degree of freedom of these fits is 4-6, larger than 1, which means the statistical errors of the
individual points are smaller than the scatter caused by corrections to scaling; the quoted errors are statistical only.
From $\gamma/\nu$, $\eta = 2 - \gamma/\nu = 0.248 \pm 0.002$ (exact 1/4).

The specific heat grows as $\ln L$ with slope $0.499 \pm 0.011$, against the Ferdinand-Fisher coefficient $(8/\pi)K_c^2 = 0.4945$. A power
law $C \propto L^{\alpha/\nu}$ would also describe five points tolerably; the logarithm is the exact result, and the independent
validation checks the coefficient on exact finite-lattice data up to $L = 512$.

$1/\nu$ from the derivative of the Binder cumulant is the weakest result: $0.82 \pm 0.08$ for $L_{\min} = 8$, $2.2\sigma$ below 1, and
lower for larger $L_{\min}$ with larger errors. The slope is a difference quotient of reweighted data and is noisy. The
check on $1/\nu$ passed only in the sense that its pre-set criterion, $|\Delta| - 3\sigma < 0.05$, was met; the measurement does not
determine $\nu$ to better than about 10-15 %. The derived $\nu = 1.22 \pm 0.12$, $\gamma = 2.1 \pm 0.2$ and $\beta = 0.15 \pm 0.02$ inherit this
uncertainty. The block-spin RG below gives a much better $\nu$.

### Block spins and the RG map

I applied majority-rule blocking with $b = 2$ to Wolff configurations of $L = 128$ and $L = 64$. For each pair of blocking
levels, the temperature $T'$ at which the smaller lattice, blocked once less, reproduces the nearest- and
next-nearest-neighbour correlations of the blocked larger lattice defines the RG map $T \to T'$ (Swendsen matching). The
fixed point and the eigenvalue $\lambda = dT'/dT$ there are:

| lattices, levels | observable | $T^*$ | $\lambda$ | $\nu = \ln 2/\ln\lambda$ |
|---|---|---|---|---|
| 128/64, 2/1 | nn | 2.2674 | 1.985 | 1.011 |
| 128/64, 3/2 | nn | 2.2691 | 1.994 | 1.004 |
| 128/64, 4/3 | nn | 2.2690 | 1.990 | 1.007 |
| 128/64, 4/3 | nnn | 2.2690 | 2.002 | 0.999 |
| 64/32, 3/2 | nn | 2.2689 | 2.031 | 0.978 |

At the deepest blocking levels the fixed point agrees with $T_c$ to $2\times10^{-4}$ and $\lambda$ with $b^{1/\nu} = 2$ to 0.5 %. The fixed
point is unstable: under repeated blocking, the nearest-neighbour correlation at $T = 2.15$ grows from 0.805 to 0.993 (flow
to the ordered fixed point), at $T = 2.40$ it falls from 0.602 to 0.178 (flow to infinite temperature), and at $T = 2.2692$ it
stays between 0.699 and 0.728 (`rg_flow.png`). The first blocking step is less accurate (2/1: $T^* = 2.2674$), as expected,
because the original Hamiltonian is not yet close to the fixed-point Hamiltonian and matching two observables cannot
fully compensate. I didn't compute the renormalized couplings themselves.

### Field, hysteresis and starting conditions

A field breaks the $m \to -m$ symmetry: on $32\times32$ at $T = 1.8$, 2.269 and 3.0, $m(h) = -m(-h)$ holds within $2.4\sigma$ at all 30 fields
(`field.png`); the pre-set check, restricted to the paramagnetic temperature $T = 3.0$, where metastability cannot
interfere, gives $1.7\sigma$. Sweeping $h$ from $+0.8$ to $-0.8$ and back at $T = 1.5$, 200 sweeps per field step, the magnetization at $h = 0$
is $+0.986$ on the way down and $-0.987$ on the way up: the system stays in the metastable state, because reversing a
$32\times32$ domain at $T = 1.5$ requires nucleating a droplet whose free-energy barrier is far beyond reach in 200 sweeps.
This is hysteresis of a finite-time protocol, not of the equilibrium state, which is symmetric at $h = 0$.

Hot and cold starts on $64\times64$ (three replicas each, 5000 Metropolis sweeps) reach the same late-time energy at $T = 2.0$
and 3.0. At $T_c$ the six replicas scatter between $-1.377$ and $-1.440$, much more than their individual error bars
($\approx 0.008$), and the largest hot-cold difference is $3.8\sigma$. The cause is the run length: 5000 sweeps is about $6\tau$ at
$L = 64$, so each replica's error bar, computed from its own late-time samples, misses the slow fluctuations. The check
passed, but honestly at $T_c$ it isn't a sensitive test of equilibration. No stripe states appeared from hot starts at $T = 2.0$ in
this run.

### Conclusions and limitations

What I'm confident about: both samplers reproduce exact finite-lattice averages and Boltzmann weights; Onsager's
energy and Yang's magnetization are reproduced on $64\times64$; critical slowing down of local updates ($z = 2.04 \pm 0.10$) and
its near absence for Wolff; $T_c$ from Binder crossings within $3\times10^{-3}$ of the exact value; $\gamma/\nu$ and $\beta/\nu$ within $1\sigma$
of 7/4 and 1/8; the logarithmic specific heat with the exact coefficient; and an RG eigenvalue that gives $\nu$ within 1 %
of 1.

What I'm less sure about, or didn't do: The finite-size scaling fits have $\chi^2/{\rm dof}$ of 4-6, so the statistical errors do
not include corrections to scaling. $1/\nu$ from Binder slopes is determined only to about 10 %. The largest
Metropolis runs at $T_c$ are marginal relative to their autocorrelation time, and the hot-cold test at $T_c$ is
insensitive for the same reason. Lattices are at most $128\times128$; the RG uses two matching observables and does not compute
renormalized couplings. All of this concerns the 2D nearest-neighbour model; universality is discussed in theory.md
but not tested on a second model.

## A note on the final run

The third run (2067 s) passed all 19 checks, but I didn't want to just stop there. At $L = 128$ the Metropolis-Wolff comparison still showed a $3.4\sigma$ offset in
the Binder cumulant, on the same, ordered, side as in the second run, whose random-number stream the third run
continues. The measured $\tau(|m|) = 2753$ was larger than the 1736 used to size the run. Two independent chains with new
seeds (1.2 million sweeps each, about 24 minutes) agreed with Wolff to within $0.5\sigma$ and with the exact energy, and their
own $\tau$ estimates differed by 50 %. The offset is a fluctuation with an understated error, not a bias; that's why I discuss it
under Results instead of treating the passing check as the end of the story. The hot-cold equilibration check at
$T_c$ (3.8 against a threshold of 4) has the same cause: replicas of 5000 sweeps, about $6\tau$, whose error bars miss the
slow modes.


# Figures

The discussion of each figure is in the write-up.

![Do both samplers reproduce exact enumeration of the 4x4 lattice within their error bars, and how strongly do tiny lattices round off the transition?](figures/exact_comparison.png)

![Are the 512 states of a 3x3 lattice visited with their Boltzmann probabilities, including in a field and with cluster updates?](figures/detailed_balance.png)

![How close is a 64x64 lattice to the exact infinite-lattice energy and spontaneous magnetization, and where does the finite size show?](figures/onsager.png)

![How do the autocorrelation times of local and cluster updates grow with L at T_c, and does blocking give the same error as the integrated autocorrelation time?](figures/autocorrelation.png)

![How do the Binder cumulant, susceptibility, specific heat and magnetization sharpen with system size near T_c (dashed line: exact T_c)?](figures/fss_observables.png)

![Where do Binder cumulants of successive sizes cross, and do the crossings approach the exact critical temperature as L grows?](figures/binder_crossing.png)

![Do the susceptibility, magnetization and Binder slope at T_c follow power laws in L, and does the specific heat grow logarithmically (alpha = 0)?](figures/scaling_at_tc.png)

![Do data for all sizes fall on one curve when T and chi are rescaled with the measured exponents, and where does the collapse fail?](figures/data_collapse.png)

![Under majority-rule blocking, which temperatures flow toward order or disorder, and where is the unstable fixed point of the measured map T -> T'?](figures/rg_flow.png)

![What do typical configurations look like below, at and above T_c, and why does the critical configuration look statistically similar after each blocking step?](figures/snapshots.png)

![How does a field destroy the transition's symmetry, and why does the low-temperature magnetization lag behind a swept field (metastability)?](figures/field.png)

![How long do Metropolis chains take to forget their initial state, and what happens when a random start is quenched below T_c?](figures/equilibration.png)

# References

1. Onsager, Lars (1944). *Crystal Statistics. I. A Two-Dimensional Model with an Order-Disorder Transition*. doi:10.1103/PhysRev.65.117.
2. Yang, C. N. (1952). *The Spontaneous Magnetization of a Two-Dimensional Ising Model*. doi:10.1103/PhysRev.85.808.
3. Kramers, H. A., Wannier, G. H. (1941). *Statistics of the Two-Dimensional Ferromagnet. Part I*. doi:10.1103/PhysRev.60.252.
4. Kaufman, Bruria (1949). *Crystal Statistics. II. Partition Function Evaluated by Spinor Analysis*. doi:10.1103/PhysRev.76.1232.
5. Ferdinand, Arthur E., Fisher, Michael E. (1969). *Bounded and Inhomogeneous Ising Models. I. Specific-Heat Anomaly of a Finite Lattice*. doi:10.1103/PhysRev.185.832.
6. Metropolis, Nicholas, Rosenbluth, Arianna W., Rosenbluth, Marshall N., Teller, Augusta H., Teller, Edward (1953). *Equation of State Calculations by Fast Computing Machines*. doi:10.1063/1.1699114.
7. Wolff, Ulli (1989). *Collective Monte Carlo Updating for Spin Systems*. doi:10.1103/PhysRevLett.62.361.
8. Swendsen, Robert H., Wang, Jian-Sheng (1987). *Nonuniversal critical dynamics in Monte Carlo simulations*. doi:10.1103/PhysRevLett.58.86.
9. Fortuin, C.M., Kasteleyn, P.W. (1972). *On the random-cluster model*. doi:10.1016/0031-8914(72)90045-6.
10. Binder, K. (1981). *Finite size scaling analysis of ising model block distribution functions*. doi:10.1007/BF01293604.
11. Fisher, Michael E., Barber, Michael N. (1972). *Scaling Theory for Finite-Size Effects in the Critical Region*. doi:10.1103/PhysRevLett.28.1516.
12. Ferrenberg, Alan M., Swendsen, Robert H. (1988). *New Monte Carlo technique for studying phase transitions*. doi:10.1103/PhysRevLett.61.2635.
13. Kadanoff, Leo P. (1966). *Scaling laws for Ising models near T_c*. doi:10.1103/PhysicsPhysiqueFizika.2.263.
14. Wilson, Kenneth G. (1971). *Renormalization Group and Critical Phenomena. I. Renormalization Group and the Kadanoff Scaling Picture*. doi:10.1103/PhysRevB.4.3174.
15. Swendsen, Robert H. (1979). *Monte Carlo Renormalization Group*. doi:10.1103/PhysRevLett.42.859.
16. Flyvbjerg, H., Petersen, H. G. (1989). *Error estimates on averages of correlated data*. doi:10.1063/1.457480.
17. Sokal, A. (1997). *Monte Carlo Methods in Statistical Mechanics: Foundations and New Algorithms*. doi:10.1007/978-1-4899-0319-8_6.
18. Nightingale, M. P., Blöte, H. W. J. (1996). *Dynamic Exponent of the Two-Dimensional Ising Model and Monte Carlo Computation of the Subdominant Eigenvalue of the Stochastic Matrix*. doi:10.1103/PhysRevLett.76.4548.
19. Salas, Jesús, Sokal, Alan D. (2000). *Universal Amplitude Ratios in the Critical Two-Dimensional Ising Model on a Torus*. doi:10.1023/A:1018611122166.
20. Newman, M E J, Barkema, G T (1999). *Monte Carlo Methods in Statistical Physics*. doi:10.1093/oso/9780198517962.001.0001.
21. Landau, David P., Binder, Kurt (2014). *A Guide to Monte Carlo Simulations in Statistical Physics*. doi:10.1017/CBO9781139696463.