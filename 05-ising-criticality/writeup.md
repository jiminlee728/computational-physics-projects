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
