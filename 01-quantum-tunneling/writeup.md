# Tunneling project: what I did and what I found

These are my working notes for the project, written after the final run. All numbers come from `results/metrics.json`
and `results/checks.json`, which `src/run_all.py` writes (the final run took about 37 minutes on one core). I use
$\hbar = m = 1$ everywhere.

## Setting up the simulation

I solved the time-dependent Schrodinger equation on a grid with spacing $\Delta x = 0.1$. I used a cell-centred grid on
purpose, so that barrier edges at multiples of 0.1 fall exactly on cell boundaries and the barrier on the grid has the
same width as the real one. That detail ended up mattering a lot (see the convergence part below). The box is 819.2
long (8192 points), and I doubled or quadrupled it for the widest packets ($\sigma = 40, 80$) so the packet always
starts at least $6\sigma$ from the barrier. At both ends there is a quadratic absorbing potential
$W = 10^{-3}(|x| - x_c)^2$ over the last 100 units, so the outgoing waves don't wrap around the periodic box. I measured
its reflection to be below $10^{-17}$ for $0.7 \le k \le 2$. The detector that measures transmitted flux sits at
$x_d = 30$, far enough from the barrier that the evanescent tail doesn't matter.

The main solver is the Strang split-operator method with FFTs. To have something completely independent I also
wrote a Crank-Nicolson solver (finite differences, implicit, hard walls) and ran it at $\Delta x = 0.1, 0.05, 0.025$. For
the exact side I used transfer matrices, which give $T(E)$ exactly for piecewise-constant potentials.

I measured the transmission in three different ways, because I didn't fully trust any single one. The flux
transmission is the time integral of the probability current at the detector, $\int j(x_d,t)\,dt$. The region
transmission is the probability to the right of the detector at the end, plus whatever the right absorber has eaten.
And without absorbers I could also just look at the weight at $k > 0$ in momentum space after the packets have
separated. On the theory side I compared with $T(E_0)$ at the packet's central energy and with the bandwidth average
$\bar T = \int|\phi(k)|^2T(k)\,dk$. Resonance widths come from the FWHM of $T(E)$ on 200 000 energies, and the decay rate
from the slope of $\ln P_\text{well}(t)$ after the incident packet has gone past. Every parameter is in
`configs/default.json`.

The time step deserves its own story. I started with $\Delta t = 0.02$. For the single barrier ($V_0 = 1$) the flux and
region transmissions agreed to $2\times10^{-5}$, but for the double barrier ($V_0 = 2$) they disagreed by up to 10% of the
transmitted probability. I checked the continuity equation directly at several detector positions and it was
violated, $j(x_d) \neq \partial_tP(x > x_d)$. Looking at the momentum distribution, $3.5\times10^{-4}$ of the probability
was sitting at $|k| > 15$, i.e. at energies above 110, which the packet can't physically reach. This weight got
bigger when I refined the grid (more unresolved modes), went away when I smoothed the barrier edges over three cells,
and dropped to $3\times10^{-8}$ at $\Delta t = 0.01$. So it is a splitting error at the sharp edges (derivation.md,
Section 6): the pointwise current doesn't follow these junk components but the region measure counts them. After
that I used $\Delta t = 0.01$ for everything. Part 6 of the notebook reproduces the effect.

## Free packet first

I started with a free Gaussian ($\sigma = 4$, $k_0 = 1.5$) since the exact answer is known. The split-operator result
matches it to $1.0\times10^{-11}$ in $L_2$ at $t = 40$, which makes sense because with $V = 0$ the kinetic step is exact
in Fourier space. Norm and energy are conserved to $10^{-12}$ and $5\times10^{-15}$.

Crank-Nicolson was off by 0.189, which scared me at first. But it reproduces the exact evolution of its own discrete
Hamiltonian to $5.2\times10^{-13}$, so the code is right; the 0.189 is the dispersion error of the three-point Laplacian.
The phase error I estimated at $k_0$, $\frac{k_0^2}{2}\frac{(k_0\Delta x)^2}{12}t = 0.169$ rad, explains most of it, and
the rest is the group velocity being slightly too small. So at the same grid spacing the spectral method is much
better, and I kept Crank-Nicolson only as an independent cross-check.

## One scattering event

For a single barrier with $V_0 = 1$, $a = 1$ and a packet with $k_0 = 1.3$ ($E_0 = 0.845$, below the barrier) and
$\sigma = 10$, the probability to the right of the barrier ends up 0.602965, the weight at $k > 0$ is 0.602966, and the
flux integral is 0.602949. So the three measures agree to $2\times10^{-5}$. $T(E_0)$ is 0.604068 and the bandwidth average
is 0.603599. The remaining $6.3\times10^{-4}$ between simulation and bandwidth average is from discretizing the sharp
barrier: in the Crank-Nicolson runs the same packet gives 0.602950, 0.603454 and 0.603564 on the three grids, so the gap
shrinks by about 4 each time (second order) and extrapolates to the bandwidth average within $10^{-5}$.

![single barrier carpet plot](figures/single_barrier_carpet.png)

The carpet plot above shows the packet splitting. In momentum space (`figures/momentum_space.png`) you can see the
transmitted peak shifted to larger $k$ than the incident one, because the faster components tunnel more easily. Inside
the barrier $|\psi|$ just decays without oscillating, and on the left there is a standing wave from the incident and
reflected parts interfering (`figures/wavefunction_components.png`).

## Packets versus T(E)

Then I ran 36 packets: barrier widths 0.6, 1 and 2, twelve momenta between 0.70 and 2.02 each, all with $\sigma = 10$.
The largest difference between the packet transmission and the bandwidth average was $1.22\times10^{-3}$ (I had set
$2\times10^{-3}$ as my threshold beforehand). Compared with $T(E_0)$ the largest difference was $6.0\times10^{-3}$, five times
bigger. The flux and region measures never differed by more than $3.0\times10^{-5}$, and $T + R + P_\text{left over}$ added up
to one within $1.1\times10^{-11}$.

![packet transmission vs T(E)](figures/transmission_single.png)

So a packet measures the energy average of $T$, not $T$ at its central energy, which is what the derivation says
(derivation.md, Section 4). The difference from $T(E_0)$ is biggest where $T(E)$ curves the most, below the top of the
thick barrier and near the above-barrier maxima.

## The double barrier and resonances

The double barrier has $V_0 = 2$, barriers of width 0.8 and a separation of 6. Transfer matrices give four resonances
below $E = 2$, at $E = 0.0982$, 0.3919, 0.8790 and 1.5580, with widths $2.22\times10^{-3}$, $1.86\times10^{-2}$, $6.80\times10^{-2}$ and
0.182 (lifetimes $\hbar/\Gamma$ of 451, 53.8, 14.7 and 5.5). At each peak $T$ is one within $10^{-5}$, as it should be for a
symmetric structure.

![double barrier T(E)](figures/double_barrier_T.png)

This is the part I found most interesting. I sent packets centred exactly on the second resonance, where $T = 1$, and
varied their width:

| $\sigma$ | $\sigma_E/\Gamma$ | packet $P_T$ | bandwidth average |
|---|---|---|---|
| 5 | 4.76 | 0.1240 | 0.1238 |
| 10 | 2.38 | 0.2260 | 0.2258 |
| 20 | 1.19 | 0.3887 | 0.3884 |
| 40 | 0.60 | 0.6008 | 0.6005 |
| 80 | 0.30 | 0.8021 | 0.8023 |

Even right on resonance, a packet whose energy spread is about five times the line width gets only 12% through. You
need $\sigma_E \ll \Gamma$ to get close to one, and even $\sigma = 80$ only gives 0.80. In every case the simulation agrees
with the bandwidth average within $3\times10^{-4}$. The simple Lorentzian estimate $\pi\Gamma/(2\sqrt{2\pi}\sigma_E)$ gives
0.132 for $\sigma = 5$, 6% too high, because it ignores how the Gaussian curves over the line and the background
transmission between resonances.

![on-resonance transmission vs packet width](figures/bandwidth_resonance.png)

When I scanned packets across the resonance (`figures/resonance_scan.png`), the $\sigma = 10$ packets traced out a bump
that is much wider and lower than the real line, with a width set by $\sigma_E$ and not by $\Gamma$.

The other thing I wanted to see was the lifetime. After the incident packet has passed ($t > 229$), the probability
between the barriers decays exponentially. Fitting between $t = 229$ and 684 gives a decay rate of 0.018540, and the
line width from $T(E)$ is 0.018596, so they agree to 0.30%. It was really satisfying to see that the width of the line
in the stationary picture and the decay rate in the time-dependent picture are the same number, since they come from
the same pole of the scattering amplitude.

![decay of the trapped probability](figures/resonance_decay.png)

## Convergence, and the sharp-barrier problem

Measured convergence orders: the split operator in $\Delta t$ (on a smooth barrier) gives 2.09, Crank-Nicolson in $\Delta t$
gives 2.00, and Crank-Nicolson in $\Delta x$ on the free packet gives 1.99. All of these are what they should be. With
tanh-smoothed barrier edges the split operator converges spectrally in $\Delta x$ (errors $2.9\times10^{-3}$, $1.6\times10^{-6}$,
$1.3\times10^{-10}$, $2.9\times10^{-11}$) until it hits the floor of the reference solution.

![convergence](figures/convergence.png)

With the sharp barrier it's different. The errors are 0.215, 0.210, $1.2\times10^{-3}$ and $6.4\times10^{-4}$, so nothing happens
and then it suddenly drops by two orders of magnitude between $\Delta x = 0.2$ and 0.1. That is exactly where the barrier
edges at $\pm0.5$ start falling on cell boundaries; at $\Delta x = 0.4$ and 0.2 the barrier on the grid simply has the wrong
width. So for a discontinuous potential there isn't really a clean convergence order, and the important thing is that
the grid represents the barrier correctly. That's why I chose $\Delta x = 0.1$.

In time, the split operator on the sharp barrier looked like order 3.56 between $\Delta t = 0.005$ and 0.04, which is not
a real order but the high-$k$ artifact dominating at large steps. The transmission itself ($\sigma = 5$) changes by less
than $4\times10^{-4}$ between $\Delta t = 0.02$ and 0.005.

When comparing the two solvers I had to shrink the split-operator time step with $\Delta x^2$. With sharp barriers the
split operator needs roughly $\Delta t \lesssim 1/E_\text{max} \propto \Delta x^2$, while Crank-Nicolson is stable at any
$\Delta t$. With that scaling the two transmissions agree to $3.4\times10^{-5}$ on the finest grid
(`figures/solver_comparison.png`).

The absorber also works well. At $\eta = 10^{-3}$ the reflected probability stays below $1.5\times10^{-17}$ for $k_0 = 0.7$
and below $10^{-26}$ for 1.3 and 2.0. If I make it ten times stronger the slow packet reflects $3.5\times10^{-9}$, so a too
strong absorber starts to act like a barrier. Without any absorber the transmitted packet just comes back in from the
left (`figures/boundary_wraparound.png`).

## Things that went wrong

My first full run failed four of my own checks. None of them was a physics problem, but I learned something from
each one. First, my Crank-Nicolson accuracy check used a bound of 0.1 that I had guessed without thinking about
dispersion (the real error is 0.189, and 0.169 is predicted). I replaced it with a much stricter comparison against the
exact discrete evolution ($5\times10^{-13}$ against a threshold of $10^{-8}$). Second, the split-operator and
Crank-Nicolson transmissions differed by 0.011 on the finest grid, because I had kept $\Delta t$ fixed while refining
$\Delta x$; scaling $\Delta t$ with $\Delta x^2$ fixed it without touching the threshold. Third, I had measured the
split-operator time order on the sharp barrier, where it isn't asymptotic yet (I got 1.41); now I measure it on a smooth
barrier and report the sharp case separately. Fourth, my spatial convergence test compared solutions on cell-centred
grids that are not nested, by subsampling, so it was comparing values at shifted points. Now I evaluate the coarse
solutions at the fine grid points through their Fourier interpolant. I didn't loosen any threshold to make things
pass.

## Cross-checks

Apart from the unit tests in `tests/test_core.py` (transfer matrix against the analytic formula, exact free
evolution, unitarity, continuity equation and so on) and the 21 checks that `run_all.py` writes, I wrote
`validation/check_independent.py`, which doesn't import anything from `src/`. It re-solves the stationary problem
with Numerov integration and averages over the packet with Gauss-Hermite quadrature. It finds the second resonance at
the same energy, a width within 0.30% of my measured decay rate, and packet averages within $1.0\times10^{-3}$ of my
simulated transmissions. `validation/check_hermiticity.py` checks Hermiticity of the finite-difference Hamiltonian and
unitarity of both propagators. I also tested `src/interface.py` against a separate reference propagator with random
parameters the code had never seen ($V_0 = 0.915$, width 1.28, $\sigma = 2.20$, $k_0 = 1.40$, box length 95.96). That
test harness isn't in this repo, but the results were an error of $8.9\times10^{-6}$ against the reference, a time-step
order of 2.0005, and linearity and time reversibility to $10^{-14}$.

## Limitations

Everything is one-dimensional with static, piecewise-constant barriers and a single particle, so there are no
inelastic processes. For sharp barriers the agreement between packets and the bandwidth average at my resolution is
limited to about $10^{-3}$ by how the discontinuity is sampled. I didn't simulate the lowest resonance in time
($\hbar/\Gamma \approx 451$) because it would need packets several hundred units wide and a box of several thousand. The
interactive page uses the same method on a smaller box (4096 points), so it's only accurate for resonances with
$\Gamma \gtrsim 10^{-2}$. I checked its JavaScript against the Python code ($T$ to $4\times10^{-15}$, wavefunctions to
$3\times10^{-11}$), and its packet transmission matches the bandwidth average to $7\times10^{-4}$ for the single barrier and
$3.4\times10^{-4}$ for the double barrier.
