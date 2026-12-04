# Solutions to the notebook exercises

Numbers are from the third production run (`experiment_results/`). $J = k_B = 1$, $T_c = 2.269185$.

## 1. Fixed-order sweeps: stationary but not ergodic

Each single-site Metropolis move $P_k$ (site $k$) satisfies detailed balance, $\pi(s)P_k(s\to s') = \pi(s')P_k(s'\to s)$, and therefore
leaves $\pi$ invariant: $\sum_s\pi(s)P_k(s\to s') = \pi(s')\sum_sP_k(s'\to s) = \pi(s')$. A sweep in a fixed order is the product
$P = P_1P_2\cdots P_N$, and $\pi P = \pi$ follows by applying the invariance $N$ times. The product is not itself reversible
(its time reverse visits the sites in the opposite order), so it does not satisfy detailed balance. It does not need
to: stationarity is what the sampling requires, together with irreducibility and aperiodicity.

Irreducibility can fail. A move with $\Delta E \le 0$ is accepted with probability 1. On the $3\times3$ torus, with the site order
$(0,0), (0,2), (1,1), (2,0), (2,2), (0,1), (1,0), (1,2), (2,1)$ used by the first version of the code, the configuration

```
- + -
+ + -
- - -
```

($E = -2$) has the property that every site, at its turn, has $\Delta E \le 0$. Every spin is therefore flipped, with probability 1,
and the sweep produces the global flip of the configuration, which has the same property. The pair is a closed
2-cycle: the chain stays in it forever if it starts there and never enters it otherwise. The exhaustive search in
`validation/sweep_ergodicity_analysis.py` finds four such 2-cycles on $3\times3$ and eighteen on $4\times4$. At $h \ne 0$ the
moves with $\Delta E = 0$ become moves with $\Delta E > 0$ for one of the two spin orientations, and the cycles open. Random site
selection makes the chain irreducible for any $h$.

## 2. Metropolis cost at $L = 256$

The variance of a mean over $n$ sweeps is $\sigma^2 2\tau/n$ for the same observable and the same equilibrium distribution, so
equal errors require $n_M/n_W = \tau_M/\tau_W$. Extrapolating the measured Metropolis $\tau(|m|) = 2753$ at $L = 128$ with
$z = 2.04$ gives $\tau_M(256) \approx 2753\times2^{2.04} \approx 1.1\times10^4$ sweeps. The Wolff time stays near 2 sweeps. Hence
$n_M \approx 10^4\times1.1\times10^4/2 \approx 6\times10^7$ sweeps. At four times the measured cost per sweep at $L = 128$ (1.16 ms), this is
about 70 hours of one core, against about 70 s for the $10^4$ Wolff sweeps (1.64 ms per sweep at $L = 128$, times 4). The
uncertainty of this estimate is dominated by $z$ and by the 25 % error of $\tau_M(128)$, but the conclusion, three orders
of magnitude, is robust.

## 3. Binder crossings with $L \ge 32$ only

The two crossings with $L \ge 32$ are $2.2712 \pm 0.0017$ (32, 64) and $2.2668 \pm 0.0009$ (64, 128). Their weighted mean is
$2.2677 \pm 0.0008$, $1.9\sigma$ below $T_c$. $T_c$ moves by about $10^{-3}$ compared with using all sizes, within the error. The two
crossings differ from each other by $2.3\sigma$, which is a reminder that the jackknife errors of the crossings are
themselves uncertain: they come from two finite runs per size, and the crossing angle of the Binder curves is small.
There is no systematic drift with $L$ that would justify an extrapolation in $L^{-1/\nu - \omega}$ with these data.

## 4. Decimation instead of majority rule

This variant was not computed in the project; the answer describes what to expect and how to test it. Decimation keeps
one spin per $2\times2$ block. The blocked spins are then original spins, so correlation functions of the decimated
lattice are exactly the original correlations at twice the distance: no information is created, only discarded. The
matching procedure still finds the fixed point at $T_c$, because at $T_c$ correlations are scale invariant. But
decimation in two dimensions generates long-range and multi-spin couplings quickly, the blocked Hamiltonian stays
further from the fixed-point Hamiltonian, and matching only nearest- and next-nearest-neighbour correlations leaves a
larger error in $\lambda$ at a given level. In practice one expects $T^*$ near $T_c$ but $\lambda$ further from 2 than with majority
rule, converging more slowly with the number of levels. To test it, replace the block function in `src/rg.py` by
`s[::2, ::2]` and rerun `rg_flow` with a few thousand configurations.

## 5. Scaling relations

With $\alpha = 0$ (logarithmic specific heat), $\beta = \nu\cdot(\beta/\nu)$ and $\gamma = \nu\cdot(\gamma/\nu)$, Rushbrooke's relation $\alpha + 2\beta + \gamma = 2$ becomes,
after using hyperscaling $2 - \alpha = d\nu$, the statement $2\beta/\nu + \gamma/\nu = d = 2$. The ratios are measured much better than $\nu$:
$2\times0.1243 + 1.7519 = 2.0005 \pm 0.003$ (errors combined as if independent; they come from the same runs, so this is
approximate). Written instead with the separately measured $\nu = 1.22 \pm 0.12$, $\alpha + 2\beta + \gamma = 0 + 0.30 + 2.14 = 2.44 \pm 0.25$, which
is $1.8\sigma$ from 2 and only reflects the poor $1/\nu$ from Binder slopes. The second relation, $\gamma = \nu(2-\eta)$, is not a
test here: the project defines $\eta$ as $2 - \gamma/\nu$, so it holds identically. A genuine test of Fisher's relation would
need $\eta$ from the decay of the correlation function at $T_c$, $G(r) \sim r^{-\eta}$, which the project does not measure.
