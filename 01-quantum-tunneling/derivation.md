# Derivations

Units $\hbar = m = 1$ unless a dimensional argument needs them. Each section ends with the place where the result
enters the code.

## 1. Free evolution of a Gaussian packet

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

## 2. Rectangular barrier transmission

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

## 3. Transfer-matrix method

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

## 4. Why a packet transmits the bandwidth average of T(E)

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

## 5. Resonance width and lifetime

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

## 6. Strang splitting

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

## 7. Crank-Nicolson

**Starting point.** The Cayley form of the propagator,
$(1 + iH\Delta t/2)\psi^{n+1} = (1 - iH\Delta t/2)\psi^n$.

**Unitarity.** $U = (1 + iH\Delta t/2)^{-1}(1 - iH\Delta t/2)$; for Hermitian $H$ the two factors commute and
$U^\dagger U = 1$. The discrete energy $\langle\psi|H|\psi\rangle$ is conserved exactly as well.

**Accuracy.** Expanding $U$ gives $e^{-iH\Delta t}$ to second order in $\Delta t$. The second-order finite-difference
Laplacian has symbol $-2(1 - \cos k\Delta x)/\Delta x^2 = -k^2[1 - (k\Delta x)^2/12 + \dots]$, so waves travel slightly
too slowly, with relative group-velocity error $(k\Delta x)^2/6$. This dispersion error, not the time step,
dominates the free-propagation error of this solver in E1.

**In the code.** `crank_nicolson.CrankNicolson` (sparse LU factorization once, two sparse products per step).

## 8. Complex absorbing potential

**Starting point.** Replace $V$ by $V - iW$ with $W \geq 0$. Then

$$ \frac{d}{dt}\int|\psi|^2dx = -\frac{2}{\hbar}\int W|\psi|^2dx. $$

**Measurement.** The probability absorbed on the right, $A_R = \frac{2}{\hbar}\int dt\int_{x>0}W|\psi|^2dx$, is added to
the probability still present to the right of the detector. This gives the "region" transmission
$P_T^{(R)}$, independent of the flux integral $P_T^{(F)} = \int j(x_d,t)dt$.

**Reflection from the absorber.** A smooth quadratic $W = \eta(|x| - x_c)^2$ reflects little when it rises slowly
on the scale of the wavelength. The residual reflection is measured directly and is below $10^{-17}$ for the
chosen $\eta$.
