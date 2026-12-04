# Derivations

Units $J = k_B = 1$, $\beta = 1/T$, $K = \beta J$. $N = L^2$ spins, periodic boundaries. Each section ends with the place where
the result is used or checked.

## 1. Detailed balance and the Metropolis rule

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

## 2. Wolff cluster algorithm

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

## 3. Why a Wolff "sweep" must contain a fixed number of clusters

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

## 4. Small lattices exactly

All $2^N$ states of $N \le 16$ are enumerated and Boltzmann sums done directly. A useful hand check is the $2\times2$
torus: with periodic boundaries each nearest-neighbour pair appears twice, the allowed energies are $-8, 0, +8$ with
degeneracies $2, 12, 2$, and $Z = 2e^{8K} + 12 + 2e^{-8K}$. This is also a warning: the smallest periodic lattices double
count bonds and are not representative of the thermodynamic limit.

*Check:* tests/test_ising.py; figure exact_comparison.

## 5. Kramers-Wannier duality and $T_c$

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

## 6. Fluctuation relations

With $Z = \sum e^{-\beta H}$: $\langle H\rangle = -\partial_\beta\ln Z$ and $\partial_\beta\langle H\rangle = -(\langle H^2\rangle - \langle H\rangle^2)$. Hence
$$C = \frac{1}{N}\frac{\partial\langle H\rangle}{\partial T} = \frac{\beta^2}{N}\left(\langle H^2\rangle - \langle H\rangle^2\right).$$
Similarly, with $M = \sum_is_i$, $\partial_h\langle M\rangle = \beta(\langle M^2\rangle - \langle M\rangle^2)$, so
$\chi = \partial\langle m\rangle/\partial h = \beta(\langle M^2\rangle - \langle M\rangle^2)/N$. On a finite lattice at $h = 0$ we have $\langle M\rangle = 0$. Two
estimators follow: $\chi = \beta\langle M^2\rangle/N$, used for scaling at $T_c$, and $\chi' = \beta(\langle M^2\rangle - \langle|M|\rangle^2)/N$, which stays
finite below $T_c$ and is used for the peaks. Both scale as $L^{\gamma/\nu}$ at $T_c$.

## 7. Autocorrelation and the error of a mean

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

## 8. Jackknife

For a nonlinear function $f$ of means, such as $C$ or $U$, split the data into $n_b$ blocks longer than $\tau$. Let
$\hat f_{(i)}$ be $f$ evaluated with block $i$ removed and $\bar f_{(\cdot)}$ their average. Then
$$\hat f_{\rm JK} = n_b\hat f - (n_b - 1)\bar f_{(\cdot)},\qquad \sigma^2_{\rm JK} = \frac{n_b - 1}{n_b}\sum_i\big(\hat f_{(i)} - \bar f_{(\cdot)}\big)^2.$$
The first removes the $O(1/n)$ bias of $f$; for $f$ linear, $\sigma_{\rm JK}$ reduces to the standard error of the block means (unit
test). All errors of $C$, $\chi$, $U$, crossings and slopes in this project are jackknife errors with $n_b = 40$.

## 9. Single-histogram reweighting

A sample from $\pi_\beta$ also contains information about nearby $\beta'$:
$$\langle A\rangle_{\beta'} = \frac{\sum_s A(s)e^{-(\beta'-\beta)E(s)}e^{-\beta E(s)}}{\sum_s e^{-(\beta'-\beta)E(s)}e^{-\beta E(s)}} = \frac{\langle A\,e^{-(\beta'-\beta)E}\rangle_\beta}{\langle e^{-(\beta'-\beta)E}\rangle_\beta}$$
(Ferrenberg and Swendsen 1988). With $h = 0$, $E$ is the interaction energy. The method is reliable while the reweighted
energy distribution overlaps well with the sampled one, i.e. $|\Delta\beta|\,\sigma_E \lesssim 1$, where $\sigma_E \approx T\sqrt{NC}$. On
the simulated grid (spacing 0.0125 in $T$), reweighting is used only up to half a grid step, $|\Delta T| \le 0.00625$. For
$L = 128$ at $T_c$, $|\Delta\beta|\sigma_E \approx 0.00625\sqrt{NC}/T \approx 0.6$.

*Check:* `reweighting_consistency`, which compares $U$ reweighted from each grid point to its neighbour with the
neighbour's direct value.

## 10. Finite-size scaling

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

## 11. Linearized RG and the matching method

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

## 12. Kaufman's finite-lattice partition function

For the $L\times L$ torus (Kaufman 1949; in the form of Ferdinand and Fisher 1969),
$$Z = \tfrac12(2\sinh2K)^{N/2}\sum_{i=1}^4 Z_i,\qquad Z_{1,2} = \prod_{r=0}^{L-1}2\left\{\begin{smallmatrix}\cosh\\ \sinh\end{smallmatrix}\right\}\tfrac L2\gamma_{2r+1},\quad Z_{3,4} = \prod_{r=0}^{L-1}2\left\{\begin{smallmatrix}\cosh\\ \sinh\end{smallmatrix}\right\}\tfrac L2\gamma_{2r},$$
with $\cosh\gamma_l = \cosh2K\coth2K - \cos(\pi l/L)$ for $l \ge 1$ and the signed $\gamma_0 = 2K + \ln\tanh K$. The sign of $\gamma_0$ changes at $K_c$ and
makes $Z_4$ negative below $T_c$. The validation code evaluates $\ln Z$ at 50 digits and differentiates it numerically.
It first reproduces brute-force enumeration of the $3\times3$ and $4\times4$ lattices to $10^{-12}$, then supplies exact $e(T_c, L)$
and $C(T_c, L)$ for every simulated $L$.
