---
title: "Quantum tunneling with wavepackets"
subtitle: "Project write-up"
date: "2026-11-29"
---


# Theory: wavepacket scattering on one-dimensional barriers

## The physical problem

A particle prepared as a localized wavepacket moves toward a region where the potential energy exceeds part of
its kinetic energy. Classically every component with energy below the barrier is reflected. Quantum mechanically
part of the probability crosses the barrier, and for two barriers the crossing probability can reach one at
particular energies. These two effects, tunneling and resonant transmission, are usually introduced with
monochromatic plane waves, while any real particle is a packet with a spread of energies. I wanted to understand how
the time-dependent picture (a packet that splits, partly trapped and partly transmitted) is related to the
stationary transmission coefficient $T(E)$, and when the two descriptions agree.

Throughout, the code uses units with $\hbar = m = 1$. A reference length $l_0$ fixes the energy unit
$\hbar^2/(m l_0^2)$ and the time unit $m l_0^2/\hbar$. For an electron with $l_0 = 1\ \mathrm{nm}$ the energy
unit is $76.2\ \mathrm{meV}$ and the time unit is $8.64\ \mathrm{fs}$, so the barrier heights used here (1 and 2)
correspond to 76 and 152 meV, the order of magnitude of band offsets in semiconductor heterostructures.

## Time evolution and unitarity

The state obeys the time-dependent Schrodinger equation

$$ i\hbar\,\partial_t\psi(x,t) = \hat H\psi(x,t),\qquad \hat H = \frac{\hat p^2}{2m} + V(\hat x). $$

For a time-independent Hamiltonian the solution is $\psi(t) = \hat U(t)\psi(0)$ with
$\hat U(t) = e^{-i\hat H t/\hbar}$. Because $\hat H$ is Hermitian, $\hat U^\dagger\hat U = 1$ and the norm
$\int|\psi|^2dx$ is conserved. Unitarity is therefore not an extra assumption but the statement that probability
is neither created nor destroyed. A numerical propagator should inherit it; both schemes used here do (Section 5
of derivation.md), which makes the norm a sharp test of the implementation rather than of the physics.

The energy $\langle\hat H\rangle$ is conserved as well, since $[\hat H,\hat U(t)] = 0$. This holds for the exact
evolution; the discretized evolutions conserve slightly different quantities, and the size of the difference is
a measure of time-step error.

## Position and momentum representations

The momentum representation is the Fourier transform

$$ \phi(k,t) = \frac{1}{\sqrt{2\pi}}\int\psi(x,t)\,e^{-ikx}\,dx,\qquad p = \hbar k. $$

The kinetic energy is diagonal in $k$ and the potential is diagonal in $x$. This is the structural fact behind the
split-operator method: each part of the Hamiltonian is applied in the representation where it is a
multiplication. For a free particle $|\phi(k,t)|^2$ does not change in time, while a barrier transfers weight from
$+k$ to $-k$ (reflection) without changing $|k|$ once the scattering is complete, because energy is conserved.

## Gaussian wavepackets

The initial state

$$ \psi(x,0) = (2\pi\sigma^2)^{-1/4}\exp\!\left[-\frac{(x-x_0)^2}{4\sigma^2} + ik_0x\right] $$

has position spread $\sigma$ and momentum spread $\sigma_k = 1/(2\sigma)$, so it saturates
$\Delta x\,\Delta p = \hbar/2$. Its energy spread is $\sigma_E \approx \hbar^2k_0\sigma_k/m$. A wide packet is
nearly monochromatic and a narrow packet probes a band of energies. This trade-off controls everything that
follows: a narrow resonance of width $\Gamma$ can only be resolved by a packet with $\sigma_E \lesssim \Gamma$,
which means a spatial width $\sigma \gtrsim \hbar^2k_0/(2m\Gamma)$.

The free packet spreads as $\sigma(t) = \sigma\sqrt{1 + (\hbar t/2m\sigma^2)^2}$ while its centre moves with the
group velocity $\hbar k_0/m$. The exact solution (derivation.md, Section 1) is used to test both solvers.

## Probability current

From the Schrodinger equation and its complex conjugate one obtains the continuity equation
$\partial_t\rho + \partial_xj = 0$ with

$$ j(x,t) = \frac{\hbar}{m}\,\mathrm{Im}\!\left(\psi^*\partial_x\psi\right). $$

Integrating over time at a detector position $x_d$ to the right of the barrier gives the transmitted probability
$P_T = \int_0^\infty j(x_d,t)\,dt$. Measuring the same quantity as the probability found to the right of $x_d$ at a
late time is a different calculation; the two agree only if the discrete evolution respects the continuity
equation locally. This turned out to be a useful diagnostic (writeup.md).

## Stationary scattering

For fixed energy $E = \hbar^2k^2/2m$, a scattering state has the asymptotic form

$$ \psi_k(x) = \begin{cases} e^{ikx} + r(k)e^{-ikx}, & x\to-\infty\\ t(k)e^{ikx}, & x\to+\infty\end{cases} $$

and $T(E) = |t|^2$, $R(E) = |r|^2$, with $T + R = 1$ from current conservation. For a rectangular barrier of height
$V_0$ and width $a$ the coefficient is known in closed form (derivation.md, Section 2). For energies below $V_0$
it decays roughly as $e^{-2\kappa a}$ with $\kappa = \sqrt{2m(V_0-E)}/\hbar$; above $V_0$ it oscillates and reaches
one whenever an integer number of half wavelengths fits into the barrier.

For an arbitrary piecewise-constant potential the transfer-matrix method composes the matching conditions at each
interface (derivation.md, Section 3). It is exact for such potentials and is used here both for the double barrier
and for the grid-sampled version of each potential.

## Resonant transmission

Two barriers separated by a well of width $w$ form a cavity. At energies close to the quasi-bound levels of the
well the waves reflected back and forth between the barriers add in phase, and for a symmetric structure the
transmission reaches $T = 1$ even though each barrier alone transmits only a few percent. Near an isolated
resonance at $E_r$ the transmission takes the Breit-Wigner form

$$ T(E) \approx \frac{(\Gamma/2)^2}{(E - E_r)^2 + (\Gamma/2)^2}, $$

and the same pole of the scattering amplitude governs the time domain: probability placed in the well decays as
$e^{-\Gamma t/\hbar}$. The width $\Gamma$ is therefore measurable twice, from the line shape of $T(E)$ and from
the decay of a trapped packet, and comparing the two is one of the main tests in this project.

## Monochromatic versus finite-bandwidth transmission

A packet is a superposition of scattering states. If it starts far from the barrier, each momentum component
scatters independently and the cross terms between different $k$ average out at late times, so the transmitted
probability is

$$ P_T = \int_0^\infty|\phi(k)|^2\,T\!\left(\tfrac{\hbar^2k^2}{2m}\right)dk, $$

the bandwidth average of $T$ (derivation.md, Section 4). Two consequences follow. When $T(E)$ varies slowly across
the packet's energy spread, $P_T \approx T(E_0)$. When $T(E)$ has structure narrower than $\sigma_E$, as at a
resonance, $P_T$ can be far smaller than $T(E_0)$: a packet centred exactly on a resonance with
$\sigma_E \gg \Gamma$ transmits roughly $\pi\Gamma/(2\sqrt{2\pi}\,\sigma_E)$, not one. Confusing these two numbers is a
common error, and the project measures both.

## What the numerics must resolve

Three length scales matter: the wavelength $2\pi/k_0$, the barrier widths and the packet width. The grid spacing
must resolve the first two and the box must contain the packet and its spread during the whole run. Three time
scales matter: the barrier crossing time, the resonance lifetime $\hbar/\Gamma$ and the time step. Sharp potential
steps add a subtlety: their Fourier content is broad, and a splitting scheme with a time step that does not resolve
high-energy modes can populate them spuriously. I ran into exactly this (see writeup.md).


# Derivations

Units $\hbar = m = 1$ unless a dimensional argument needs them. Each section ends with the place where the result
enters the code.

## Free evolution of a Gaussian packet

**Starting point.** For $V = 0$ the Hamiltonian is $\hat p^2/2$, diagonal in momentum. A state evolves as
$\phi(k,t) = \phi(k,0)\,e^{-ik^2t/2}$.

**Momentum amplitude.** For $\psi(x,0) = (2\pi\sigma^2)^{-1/4}\exp[-(x-x_0)^2/4\sigma^2 + ik_0x]$, substituting
$y = x - x_0$ in $\phi(k,0) = (2\pi)^{-1/2}\int\psi(x,0)e^{-ikx}dx$ and completing the square,
$\int e^{-y^2/4\sigma^2 - i(k-k_0)y}dy = \sqrt{4\pi\sigma^2}\,e^{-\sigma^2(k-k_0)^2}$, so

$$ \phi(k,0) = \left(\frac{2\sigma^2}{\pi}\right)^{1/4} e^{-i(k-k_0)x_0}\,e^{-\sigma^2(k-k_0)^2}. $$

The modulus is a Gaussian of standard deviation $\sigma_k = 1/(2\sigma)$.

**Back to position space.** Multiplying by $e^{-ik^2t/2}$ and transforming back, the exponent remains quadratic in
$k$. Writing $k = k_0 + q$ and collecting powers of $q$,

$$ -\sigma^2q^2 - \tfrac{i}{2}tq^2 + iq(x - x_0 - k_0t) + \text{($q$-independent terms)}, $$

so the Gaussian integral over $q$ produces $\sqrt{\pi/a}$ with the complex width $a = \sigma^2 + it/2$:

$$ \psi(x,t) = (2\pi)^{-1/4}\sqrt{\frac{\sigma}{a}}\exp\!\left[-\frac{(x-x_0-k_0t)^2}{4a} + ik_0(x-x_0) - \frac{ik_0^2t}{2} + ik_0x_0\right]. $$

**Interpretation.** $|\psi|^2$ is a Gaussian centred at $x_0 + k_0t$ with variance
$|a|^2/\sigma^2 = \sigma^2[1 + (t/2\sigma^2)^2]$. The packet spreads because its components travel at different
group velocities; the imaginary part of $a$ produces a position-dependent phase (a chirp), visible in the phase
plots: the faster components lead.

**In the code.** `wavepacket.free_gaussian`; it is the reference in experiment E1 and in the tests.

## Rectangular barrier transmission

**Setup.** $V = V_0$ for $|x| < a/2$, zero otherwise. For $0 < E < V_0$ write $k = \sqrt{2E}$ and
$\kappa = \sqrt{2(V_0-E)}$. The solution is

$$ \psi = \begin{cases} e^{ikx} + re^{-ikx} & x < -a/2\\ Ce^{\kappa x} + De^{-\kappa x} & |x| < a/2\\ te^{ikx} & x > a/2.\end{cases} $$

**Matching.** Continuity of $\psi$ and $\psi'$ at both edges gives four linear equations for $r, C, D, t$.
Eliminating $C$ and $D$ (most cleanly with the transfer matrices of Section 3) yields

$$ \frac{1}{t}e^{ika} = \cosh\kappa a + \frac{i}{2}\left(\frac{\kappa}{k} - \frac{k}{\kappa}\right)\sinh\kappa a, $$

and therefore

$$ T = |t|^2 = \left[1 + \frac{V_0^2\sinh^2\kappa a}{4E(V_0 - E)}\right]^{-1}. $$

**Other energies.** For $E > V_0$, $\kappa = ik'$ with $k' = \sqrt{2(E-V_0)}$, and $\sinh\kappa a \to i\sin k'a$:
$T = [1 + V_0^2\sin^2k'a/(4E(E-V_0))]^{-1}$, which equals one when $k'a = n\pi$. At $E = V_0$ the interior solution
is linear, $C + Dx$, and the limit of either expression gives $T = [1 + mV_0a^2/(2\hbar^2)]^{-1}$.

**Interpretation.** For a thick barrier, $\sinh\kappa a \approx e^{\kappa a}/2$ and
$T \approx 16\,\tfrac{E(V_0-E)}{V_0^2}e^{-2\kappa a}$: the exponential is the familiar tunneling suppression, and
the prefactor accounts for the reflection at the two discontinuities.

**In the code.** `stationary.transmission_rect`, tested against the transfer-matrix method at energies below, at
and above $V_0$.

## Transfer-matrix method

**Starting point.** Divide the line into regions of constant potential $V_j$ with interfaces at $x_1 < \dots < x_N$.
In region $j$, $\psi = A_je^{ik_jx} + B_je^{-ik_jx}$ with $k_j = \sqrt{2(E - V_j)}$ (imaginary in forbidden regions;
if $E = V_j$ the solution is $A_j + B_jx$).

**Matching at one interface.** Continuity of $\psi$ and $\psi'$ at $x_b$ reads $D_j(x_b)\mathbf c_j = D_{j+1}(x_b)\mathbf c_{j+1}$ with

$$ D_j(x) = \begin{pmatrix} e^{ik_jx} & e^{-ik_jx}\\ ik_je^{ik_jx} & -ik_je^{-ik_jx}\end{pmatrix},\qquad \mathbf c_j = \begin{pmatrix}A_j\\B_j\end{pmatrix}. $$

**Composition.** $\mathbf c_0 = M\,\mathbf c_N$ with $M = \prod_j D_j(x_j)^{-1}D_{j+1}(x_j)$. Imposing an incoming
wave from the left and only an outgoing wave on the right, $\mathbf c_0 = (1, r)$ and $\mathbf c_N = (t, 0)$, so
$1 = M_{11}t$ and

$$ T = \frac{1}{|M_{11}|^2}. $$

Equal potentials at both ends mean equal $k$, so no velocity factor appears.

**Interpretation.** Each factor describes how one discontinuity mixes left- and right-moving waves. A double
barrier is a product of four such factors; resonances appear where the phases accumulated between the barriers
make $|M_{11}|$ minimal.

**In the code.** `stationary.transmission_tmm`. Independent check: `validation/check_independent.py` integrates
$\psi'' = 2(V-E)\psi$ with the Numerov method instead and recovers the same $T(E)$.

## Why a packet transmits the bandwidth average of T(E)

**Starting point.** Expand the incident packet in scattering states, $\psi(x,0) = \int\phi(k)\psi_k(x)\,dk/\sqrt{2\pi}$,
which is valid because the packet starts far to the left, where $\psi_k \approx e^{ikx}$ and its overlap with the
reflected and transmitted parts of $\psi_k$ is negligible.

**Evolution.** Each $\psi_k$ is an eigenstate: $\psi(x,t) = \int\phi(k)\psi_k(x)e^{-ik^2t/2}dk/\sqrt{2\pi}$.

**Late times, right side.** For $x$ to the right of the barrier, $\psi_k = t(k)e^{ikx}$, so
$\psi(x,t) = \int\phi(k)t(k)e^{ikx - ik^2t/2}dk/\sqrt{2\pi}$, a free packet with momentum amplitude $\phi(k)t(k)$.
By Parseval's theorem the probability it carries is

$$ P_T = \int|\phi(k)|^2|t(k)|^2dk = \int|\phi(k)|^2T(k)\,dk. $$

**Assumptions.** The packet must have negligible weight at $k < 0$ (true here: $k_0/\sigma_k \geq 14$), must start
outside the potential, and the time must be long enough for all transmitted components to have left the
scattering region. For a resonance this last condition means several lifetimes $\hbar/\Gamma$.

**Interpretation.** The time-dependent measurement does not "sample" $T$ at the central energy; it integrates
$T$ against the packet's energy distribution. Monochromatic and packet transmissions coincide only when $T$ is
nearly linear across $\sigma_E$.

**In the code.** `stationary.packet_average` (trapezoid rule); the validation script repeats it with Gauss-Hermite
quadrature.

## Resonance width and lifetime

**Starting point.** Near an isolated resonance the transmission amplitude has a pole at $E_r - i\Gamma/2$:
$t(E) \approx -i(\Gamma/2)/(E - E_r + i\Gamma/2)$ for a symmetric structure. Then $T = (\Gamma/2)^2/[(E-E_r)^2 + (\Gamma/2)^2]$,
whose full width at half maximum is $\Gamma$.

**Time domain.** A state built from energies near $E_r$ has the time dependence
$\int dE\,\frac{e^{-iEt/\hbar}}{E - E_r + i\Gamma/2}\,(\dots)$. Closing the contour in the lower half-plane picks up
the pole and gives an amplitude $\propto e^{-iE_rt/\hbar}e^{-\Gamma t/2\hbar}$, hence a probability between the barriers
decaying as $e^{-\Gamma t/\hbar}$.

**Assumptions.** The resonance must be isolated (neighbouring resonances further than many $\Gamma$ away) and the
fit window must start after the incident packet has passed, so that feeding has stopped.

**In the code.** `stationary.resonances` gives $\Gamma$ as the FWHM of $T(E)$; `experiments.double_barrier_study`
fits the decay of the probability between the barriers.

## Strang splitting

**Starting point.** $e^{-i(T+V)\Delta t}$ with non-commuting $T$ and $V$. The Baker-Campbell-Hausdorff expansion of
the symmetric product gives

$$ e^{-iV\Delta t/2}e^{-iT\Delta t}e^{-iV\Delta t/2} = e^{-iH\Delta t + O(\Delta t^3)}, $$

where the third-order term contains the nested commutators $[T,[T,V]]$ and $[V,[V,T]]$. The local error is
$O(\Delta t^3)$ and the global error after $t/\Delta t$ steps is $O(\Delta t^2)$.

**Unitarity.** Each factor is the exponential of $-i$ times a Hermitian operator, so the product is unitary
exactly, for any $\Delta t$. The norm is conserved to round-off, which is why the norm cannot detect time-step
errors.

**Implementation.** $e^{-iT\Delta t}$ is a multiplication by $e^{-ik^2\Delta t/2}$ after an FFT. On a periodic grid of
$N$ points the FFT represents $k$ up to $\pi/\Delta x$, and the kinetic factor is applied exactly to every resolved
mode.

**A limit of the expansion.** The error terms involve $[T,[T,V]]$, which grows like $k^2$ times the derivative
structure of $V$. For a discontinuous $V$ and modes with $E\Delta t \gtrsim 1$ the expansion is not small: the
splitting can couple low-energy amplitude into high-energy modes that the exact evolution would leave
(almost) empty. This is the mechanism investigated in writeup.md.

**In the code.** `split_operator.SplitOperator`.

## Crank-Nicolson

**Starting point.** The Cayley form of the propagator,
$(1 + iH\Delta t/2)\psi^{n+1} = (1 - iH\Delta t/2)\psi^n$.

**Unitarity.** $U = (1 + iH\Delta t/2)^{-1}(1 - iH\Delta t/2)$; for Hermitian $H$ the two factors commute and
$U^\dagger U = 1$. The discrete energy $\langle\psi|H|\psi\rangle$ is conserved exactly as well.

**Accuracy.** Expanding $U$ gives $e^{-iH\Delta t}$ to second order in $\Delta t$. The second-order finite-difference
Laplacian has symbol $-2(1 - \cos k\Delta x)/\Delta x^2 = -k^2[1 - (k\Delta x)^2/12 + \dots]$, so waves travel slightly
too slowly, with relative group-velocity error $(k\Delta x)^2/6$. This dispersion error, not the time step,
dominates the free-propagation error of this solver in E1.

**In the code.** `crank_nicolson.CrankNicolson` (sparse LU factorization once, two sparse products per step).

## Complex absorbing potential

**Starting point.** Replace $V$ by $V - iW$ with $W \geq 0$. Then

$$ \frac{d}{dt}\int|\psi|^2dx = -\frac{2}{\hbar}\int W|\psi|^2dx. $$

**Measurement.** The probability absorbed on the right, $A_R = \frac{2}{\hbar}\int dt\int_{x>0}W|\psi|^2dx$, is added to
the probability still present to the right of the detector. This gives the "region" transmission
$P_T^{(R)}$, independent of the flux integral $P_T^{(F)} = \int j(x_d,t)dt$.

**Reflection from the absorber.** A smooth quadratic $W = \eta(|x| - x_c)^2$ reflects little when it rises slowly
on the scale of the wavelength. The residual reflection is measured directly and is below $10^{-17}$ for the
chosen $\eta$.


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


# Additional figures

![Do the two solvers reproduce the exact spreading of a free Gaussian packet?](figures/free_propagation.png)

![What do Re psi, Im psi, |psi| and the phase look like while the packet is split by the barrier?](figures/wavefunction_components.png)

![How does scattering redistribute the momentum distribution?](figures/momentum_space.png)

![Does the measured packet transmission equal the bandwidth-averaged T(E), and do the flux and region measures agree?](figures/packet_vs_average.png)

![How do resonance energies move with the well width?](figures/resonance_heatmap.png)

![How does the packet transmission line shape around a resonance depend on bandwidth?](figures/resonance_scan.png)

![Do two independent discretizations give the same density and transmission?](figures/solver_comparison.png)

![What does a periodic grid do to outgoing waves without absorption?](figures/boundary_wraparound.png)

# References

1. Griffiths, David J., Schroeter, Darrell F. (2018). *Introduction to Quantum Mechanics*. doi:10.1017/9781316995433.
2. Sakurai, J. J., Napolitano, Jim (2020). *Modern Quantum Mechanics*. doi:10.1017/9781108587280.
3. Feit, M.D, Fleck, J.A, Steiger, A (1982). *Solution of the Schrödinger equation by a spectral method*. doi:10.1016/0021-9991(82)90091-2.
4. Goldberg, Abraham, Schey, Harry M., Schwartz, Judah L. (1967). *Computer-Generated Motion Pictures of One-Dimensional Quantum-Mechanical Transmission and Reflection Phenomena*. doi:10.1119/1.1973991.
5. Crank, J., Nicolson, P. (1947). *A practical method for numerical evaluation of solutions of partial differential equations of the heat-conduction type*. doi:10.1017/S0305004100023197.
6. Tsu, R., Esaki, L. (1973). *Tunneling in a finite superlattice*. doi:10.1063/1.1654509.
7. Chang, L. L., Esaki, L., Tsu, R. (1974). *Resonant tunneling in semiconductor double barriers*. doi:10.1063/1.1655067.
8. Kosloff, R., Kosloff, D. (1986). *Absorbing boundaries for wave propagation problems*. doi:10.1016/0021-9991(86)90199-3.
9. MUGA, J, PALAO, J, NAVARRO, B, EGUSQUIZA, I (2004). *Complex absorbing potentials*. doi:10.1016/j.physrep.2004.03.002.
10. Strang, Gilbert (1968). *On the Construction and Comparison of Difference Schemes*. doi:10.1137/0705041.
11. Breit, G., Wigner, E. (1936). *Capture of Slow Neutrons*. doi:10.1103/PhysRev.49.519.