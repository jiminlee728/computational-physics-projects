# Theory: wavepacket scattering on one-dimensional barriers

## 1. The physical problem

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

## 2. Time evolution and unitarity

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

## 3. Position and momentum representations

The momentum representation is the Fourier transform

$$ \phi(k,t) = \frac{1}{\sqrt{2\pi}}\int\psi(x,t)\,e^{-ikx}\,dx,\qquad p = \hbar k. $$

The kinetic energy is diagonal in $k$ and the potential is diagonal in $x$. This is the structural fact behind the
split-operator method: each part of the Hamiltonian is applied in the representation where it is a
multiplication. For a free particle $|\phi(k,t)|^2$ does not change in time, while a barrier transfers weight from
$+k$ to $-k$ (reflection) without changing $|k|$ once the scattering is complete, because energy is conserved.

## 4. Gaussian wavepackets

The initial state

$$ \psi(x,0) = (2\pi\sigma^2)^{-1/4}\exp\!\left[-\frac{(x-x_0)^2}{4\sigma^2} + ik_0x\right] $$

has position spread $\sigma$ and momentum spread $\sigma_k = 1/(2\sigma)$, so it saturates
$\Delta x\,\Delta p = \hbar/2$. Its energy spread is $\sigma_E \approx \hbar^2k_0\sigma_k/m$. A wide packet is
nearly monochromatic and a narrow packet probes a band of energies. This trade-off controls everything that
follows: a narrow resonance of width $\Gamma$ can only be resolved by a packet with $\sigma_E \lesssim \Gamma$,
which means a spatial width $\sigma \gtrsim \hbar^2k_0/(2m\Gamma)$.

The free packet spreads as $\sigma(t) = \sigma\sqrt{1 + (\hbar t/2m\sigma^2)^2}$ while its centre moves with the
group velocity $\hbar k_0/m$. The exact solution (derivation.md, Section 1) is used to test both solvers.

## 5. Probability current

From the Schrodinger equation and its complex conjugate one obtains the continuity equation
$\partial_t\rho + \partial_xj = 0$ with

$$ j(x,t) = \frac{\hbar}{m}\,\mathrm{Im}\!\left(\psi^*\partial_x\psi\right). $$

Integrating over time at a detector position $x_d$ to the right of the barrier gives the transmitted probability
$P_T = \int_0^\infty j(x_d,t)\,dt$. Measuring the same quantity as the probability found to the right of $x_d$ at a
late time is a different calculation; the two agree only if the discrete evolution respects the continuity
equation locally. This turned out to be a useful diagnostic (writeup.md).

## 6. Stationary scattering

For fixed energy $E = \hbar^2k^2/2m$, a scattering state has the asymptotic form

$$ \psi_k(x) = \begin{cases} e^{ikx} + r(k)e^{-ikx}, & x\to-\infty\\ t(k)e^{ikx}, & x\to+\infty\end{cases} $$

and $T(E) = |t|^2$, $R(E) = |r|^2$, with $T + R = 1$ from current conservation. For a rectangular barrier of height
$V_0$ and width $a$ the coefficient is known in closed form (derivation.md, Section 2). For energies below $V_0$
it decays roughly as $e^{-2\kappa a}$ with $\kappa = \sqrt{2m(V_0-E)}/\hbar$; above $V_0$ it oscillates and reaches
one whenever an integer number of half wavelengths fits into the barrier.

For an arbitrary piecewise-constant potential the transfer-matrix method composes the matching conditions at each
interface (derivation.md, Section 3). It is exact for such potentials and is used here both for the double barrier
and for the grid-sampled version of each potential.

## 7. Resonant transmission

Two barriers separated by a well of width $w$ form a cavity. At energies close to the quasi-bound levels of the
well the waves reflected back and forth between the barriers add in phase, and for a symmetric structure the
transmission reaches $T = 1$ even though each barrier alone transmits only a few percent. Near an isolated
resonance at $E_r$ the transmission takes the Breit-Wigner form

$$ T(E) \approx \frac{(\Gamma/2)^2}{(E - E_r)^2 + (\Gamma/2)^2}, $$

and the same pole of the scattering amplitude governs the time domain: probability placed in the well decays as
$e^{-\Gamma t/\hbar}$. The width $\Gamma$ is therefore measurable twice, from the line shape of $T(E)$ and from
the decay of a trapped packet, and comparing the two is one of the main tests in this project.

## 8. Monochromatic versus finite-bandwidth transmission

A packet is a superposition of scattering states. If it starts far from the barrier, each momentum component
scatters independently and the cross terms between different $k$ average out at late times, so the transmitted
probability is

$$ P_T = \int_0^\infty|\phi(k)|^2\,T\!\left(\tfrac{\hbar^2k^2}{2m}\right)dk, $$

the bandwidth average of $T$ (derivation.md, Section 4). Two consequences follow. When $T(E)$ varies slowly across
the packet's energy spread, $P_T \approx T(E_0)$. When $T(E)$ has structure narrower than $\sigma_E$, as at a
resonance, $P_T$ can be far smaller than $T(E_0)$: a packet centred exactly on a resonance with
$\sigma_E \gg \Gamma$ transmits roughly $\pi\Gamma/(2\sqrt{2\pi}\,\sigma_E)$, not one. Confusing these two numbers is a
common error, and the project measures both.

## 9. What the numerics must resolve

Three length scales matter: the wavelength $2\pi/k_0$, the barrier widths and the packet width. The grid spacing
must resolve the first two and the box must contain the packet and its spread during the whole run. Three time
scales matter: the barrier crossing time, the resonance lifetime $\hbar/\Gamma$ and the time step. Sharp potential
steps add a subtlety: their Fourier content is broad, and a splitting scheme with a time step that does not resolve
high-energy modes can populate them spuriously. I ran into exactly this (see writeup.md).
