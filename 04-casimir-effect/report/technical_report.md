---
title: "Vacuum fluctuations, boundary conditions and regularization in the Casimir effect"
subtitle: "Project write-up"
---


# Theory: vacuum energy, boundaries and regularization

## The question

A free quantum field in its ground state still has a zero-point energy $\tfrac12\hbar\omega$ in every normal mode.
Summed over the infinitely many modes of any region, this energy is infinite. Boundaries change which modes exist,
so the infinite sum for a confined region differs from the infinite sum for the same region of free space. The
Casimir effect is the statement that this difference, once it is defined carefully, is finite, depends on the
separation of the boundaries, and therefore produces a force. The project examines how a finite force comes out of
a divergent expression, which parts of the calculation depend on how the divergence is handled, and which do not.

The calculation is carried out for two systems that should not be confused:

* a massless real scalar field in one space dimension (1+1D), confined to an interval $0 \le x \le a$ with four
  different boundary conditions; this is a model in which every step can be written out and checked;
* the electromagnetic field between two ideal, infinite, perfectly conducting parallel plates in three space
  dimensions, which gives the pressure $P = -\pi^2\hbar c/(240a^4)$ that Casimir obtained in 1948
  [casimir1948].

The 1+1D scalar result $-\pi\hbar c/(24a)$ is not a toy version of the electromagnetic number. The dimension of
space changes the power of $a$, the field has two polarizations instead of one, and the boundary condition is a
condition on $\mathbf E$ and $\mathbf B$ rather than on a scalar. What the two calculations share is the structure:
a mode sum, a regulator, a reference subtraction and a regulator-independent remainder.

## A field as a set of oscillators

The classical scalar field obeys the wave equation $\partial_t^2\phi = c^2\partial_x^2\phi$, which follows from the
action $S = \int dt\,dx\,\tfrac12[(\partial_t\phi)^2/c^2 - (\partial_x\phi)^2]$ (derivation.md, Section 1). Inside a
box the general solution is a superposition of standing waves $u_n(x)$ with frequencies $\omega_n$ fixed by the
boundary condition. Each mode amplitude $q_n(t)$ obeys $\ddot q_n = -\omega_n^2 q_n$: the field is a set of
independent harmonic oscillators, one per mode, and the Hamiltonian is the sum of their Hamiltonians.

Quantization replaces each oscillator by a quantum oscillator with ladder operators $a_n, a_n^\dagger$,
$[a_n, a_m^\dagger] = \delta_{nm}$. The vacuum $|0\rangle$ is the state with $a_n|0\rangle = 0$ for all $n$, and
$$H = \sum_n \hbar\omega_n\left(a_n^\dagger a_n + \tfrac12\right),\qquad E_0 = \langle 0|H|0\rangle = \tfrac12\hbar\sum_n\omega_n .$$
The spectra used in the project are (derivation.md, Section 2):

| boundary condition | conditions | $\omega_n$ | sign of the Casimir energy |
|---|---|---|---|
| Dirichlet | $\phi(0) = \phi(a) = 0$ | $n\pi c/a$, $n \ge 1$ | attractive, $-\pi\hbar c/24a$ |
| Neumann | $\phi'(0) = \phi'(a) = 0$ | $n\pi c/a$, $n \ge 0$ | same as Dirichlet (the $n = 0$ mode has $\omega = 0$) |
| mixed | $\phi(0) = 0$, $\phi'(a) = 0$ | $(n + \tfrac12)\pi c/a$ | repulsive, $+\pi\hbar c/48a$ |
| periodic | $\phi(0) = \phi(a)$, $\phi'(0) = \phi'(a)$ | $2\pi|n| c/a$, $n \in \mathbb Z$ | attractive, $-\pi\hbar c/6a$ |

## Why the sum diverges and what is subtracted

For Dirichlet walls $E_0 = (\pi\hbar c/2a)\sum_{n\ge1} n$, a sum of positive integers. It has no value. Truncating
after $N$ modes gives $\pi\hbar c\,N(N+1)/(4a)$, which grows like $N^2$ (Fig. `divergence_and_subtraction`).
Writing "$\sum n = -1/12$" does not describe this sum; it describes the value at $s = -1$ of the analytic
continuation of $\zeta(s) = \sum n^{-s}$, a different object (Section 5).

The physically meaningful quantity is a difference. A plate is a boundary between a region of length $a$ and the
rest of space. If the plate moves by $da$, the region inside grows and the region outside shrinks by the same
amount, so the extensive part of the vacuum energy, proportional to length, cancels between the two sides. What
remains is the part of the inside energy that does not scale with length. The calculation therefore compares
the confined field with a reference: the same length $a$ of unconfined space, whose modes form a continuum with
density $a/\pi$ per unit wavenumber.

Both energies are infinite, so the comparison needs a regulator first: each mode energy is multiplied by a
function $g(\epsilon\omega/c)$ with $g(0) = 1$ that suppresses frequencies above $c/\epsilon$, for instance
$e^{-\epsilon\omega/c}$. The regulator has a physical reading: no real boundary reflects arbitrarily high
frequencies, and a metal becomes transparent above its plasma frequency. With the regulator in place both sums are
finite, and their difference has a limit as $\epsilon \to 0$:
$$\Delta E(a, \epsilon) = E(a, \epsilon) - E_{\rm ref}(a, \epsilon) \;\longrightarrow\; -\frac{\pi\hbar c}{24a}.$$
The reference must use the same regulator as the mode sum. If it does not, the two $1/\epsilon^2$ terms no longer
cancel; this is a common and easily missed error.

## Force

The force on a wall is $F = -\partial\Delta E/\partial a$ at fixed regulator. In the 1+1D model this is
$-\pi\hbar c/(24a^2)$ for Dirichlet walls, an attraction. The reference term contributes $+E_{\rm ref}/a$ to the
force, which is the pressure of the unconfined vacuum pushing on the outside of the wall; it cancels the leading
divergence of the inside sum (derivation.md, Section 6). This "piston" reading is why the subtraction is more than
a bookkeeping device: a force needs both sides of the wall.

## Regularization, analytic continuation, renormalization

Three operations are often used interchangeably and are kept apart here.

* **Regularization** replaces the divergent expression by a family of finite ones labelled by a parameter
  ($\epsilon$), so that ordinary arithmetic applies. Exponential, Gaussian and sharp cutoffs are all regulators.
* **Analytic continuation** assigns a value to a divergent expression by recognizing it as the continuation of a
  convergent one. $\sum n^{-s}$ converges for $\mathrm{Re}\,s > 1$; its continuation to $s = -1$ is
  $\zeta(-1) = -1/12$. No cutoff and no subtraction appear. It reproduces the Casimir energy because the terms it
  drops, the poles in $\epsilon$, are exactly the terms the subtraction removes (derivation.md, Section 8).
* **Renormalization** is the physical step: the regulator-dependent terms are absorbed into quantities that are
  not predicted by the theory, here the energy density of empty space, which does not produce a force. What is
  predicted is the part that does not depend on how the divergence was handled.

The Euler-Maclaurin formula makes the relation explicit: the difference between a sum and an integral of the same
function depends only on the derivatives of the function at the endpoint. For the exponential and Gaussian
regulators the first derivative there is independent of $\epsilon$ and of the shape of $g$, and gives the Casimir
energy; the higher derivatives vanish as $\epsilon \to 0$. A sharp cutoff has no such expansion, and the computed
difference oscillates with growing amplitude instead of converging (Fig. `sharp_cutoff`).

## Electromagnetic field between ideal plates

Between perfectly conducting plates at $z = 0$ and $z = a$ the tangential electric field vanishes at the plates, so
$k_z = n\pi/a$. For $n \ge 1$ there are two polarizations (TE and TM); for $n = 0$ only the TM mode with a uniform
$E_z$ survives. Each $(n, \mathbf k_\parallel)$ mode has $\omega = c\sqrt{k_\parallel^2 + (n\pi/a)^2}$, and the
energy per unit area is a sum over $n$ of an integral over $\mathbf k_\parallel$. The same regulator-and-subtract
procedure, with the continuum in $k_z$ as reference, gives (derivation.md, Sections 10-11)
$$\frac{\Delta E}{A} = -\frac{\pi^2\hbar c}{720a^3},\qquad P = -\frac{\partial}{\partial a}\frac{\Delta E}{A} = -\frac{\pi^2\hbar c}{240a^4}.$$
At $a = 1\,\mu$m this is $-1.30$ mPa.

## What the ideal result assumes

The formula is the zero-temperature result for perfect conductors that reflect every frequency, with infinite,
flat, parallel plates and nothing between them. Each assumption fails in a laboratory:

* **Finite conductivity.** Real metals reflect well only below their plasma frequency; at separations of order
  $100$ nm the force is reduced by tens of percent relative to the ideal value. The Lifshitz theory, which uses the
  measured dielectric response, replaces the ideal formula [bordag2009].
* **Temperature.** Thermal photons add a contribution that matters when $a$ becomes comparable to
  $\hbar c/(k_BT)$, which is about $7.6\,\mu$m at 300 K.
* **Geometry.** Exactly parallel plates are hard to realize. Most precision measurements use a sphere and a plate
  [lamoreaux1997, mohideen1998]; a parallel-plate measurement was reported by Bressi et al. [bressi2002].
  Roughness, edges and finite size all modify the force.
* **Material and surface effects** such as patch potentials are absent from the model.

The project computes the idealized quantity; it does not model any of these corrections.

## What the Casimir effect does not determine

The calculation only ever uses energy differences. The term proportional to $a/\epsilon^2$, the energy density of
empty space, is discarded because it does not depend on the positions of the plates. The Casimir force therefore
says nothing about the absolute value of the vacuum energy density, or about its gravitational effect. The force
can also be derived without zero-point energies, as the retarded van der Waals interaction between the charges in
the plates, which vanishes as the fine-structure constant goes to zero [jaffe2005]. The mode-sum picture used here
is a convenient and correct way to compute the idealized limit, not evidence that zero-point energy is physical in
an absolute sense.


# Derivations

Units: $\hbar = c = 1$ unless written out. Energies are then inverse lengths; $\hbar c$ restores SI. The numbered
results are the ones the code in `src/casimir.py` evaluates or tests.

## Action and field equation

**Starting point.** A real scalar field $\phi(t, x)$ on $0 \le x \le a$ with the action
$$S[\phi] = \int dt \int_0^a dx\; \mathcal L,\qquad \mathcal L = \tfrac12(\partial_t\phi)^2 - \tfrac12(\partial_x\phi)^2 .$$
**Variation.** For $\phi \to \phi + \delta\phi$ with $\delta\phi$ vanishing at the initial and final times,
$$\delta S = \int dt\int_0^a dx\,\big[\partial_t\phi\,\partial_t\delta\phi - \partial_x\phi\,\partial_x\delta\phi\big]
= \int dt\int_0^a dx\,\big[-\partial_t^2\phi + \partial_x^2\phi\big]\delta\phi \;-\; \int dt\,\big[\partial_x\phi\,\delta\phi\big]_{x=0}^{x=a}.$$
The bulk term gives the Euler-Lagrange equation
$$\partial_t^2\phi - \partial_x^2\phi = 0 . \tag{1.1}$$
**Boundary term.** The second term must also vanish. This happens either because $\delta\phi = 0$ at the wall
(Dirichlet: $\phi$ fixed, here $\phi = 0$) or because $\partial_x\phi = 0$ there (Neumann, the "natural" boundary
condition), or because the contributions at $x = 0$ and $x = a$ cancel (periodic). The boundary conditions are
therefore not added by hand; they are the ways of making the variational problem well posed.

**Interpretation.** Equation (1.1) is the wave equation with speed 1. With $c$ restored and the action multiplied by
a constant with units of $\hbar c$, (1.1) becomes the usual wave equation for a field with speed $c$.

## Normal modes

**Separation.** Try $\phi = q(t)u(x)$. Then $\ddot q/q = u''/u = -\omega^2$, so $u'' = -\omega^2 u$ and
$\ddot q = -\omega^2 q$.

| bc | conditions on $u$ | $u_n(x)$ | $\omega_n$ |
|---|---|---|---|
| Dirichlet | $u(0) = u(a) = 0$ | $\sqrt{2/a}\,\sin(n\pi x/a)$ | $n\pi/a$, $n = 1, 2, \dots$ |
| Neumann | $u'(0) = u'(a) = 0$ | $\sqrt{2/a}\,\cos(n\pi x/a)$, and $1/\sqrt a$ for $n = 0$ | $n\pi/a$, $n = 0, 1, \dots$ |
| mixed | $u(0) = 0$, $u'(a) = 0$ | $\sqrt{2/a}\,\sin((n+\tfrac12)\pi x/a)$ | $(n + \tfrac12)\pi/a$, $n = 0, 1, \dots$ |
| periodic | $u(0) = u(a)$, $u'(0) = u'(a)$ | $e^{2\pi i n x/a}/\sqrt a$ | $2\pi|n|/a$, $n \in \mathbb Z$ |

For the mixed case, $u = \sin(kx)$ satisfies $u(0) = 0$, and $u'(a) = k\cos(ka) = 0$ requires $ka = (n+\tfrac12)\pi$.

The operator $-\partial_x^2$ with any of these conditions is self-adjoint, so the $u_n$ are orthonormal and complete:
$\int_0^a u_n u_m\,dx = \delta_{nm}$. The code checks the spectrum against an independent second-order
finite-difference Laplacian with the same conditions (`experiments.fd_laplacian_modes`), whose error behaves as
$(kh)^2/24$ for the eigenvalue $k$ and grid spacing $h$.

**Uniform notation.** All four spectra can be written as $\omega = c_0(n + \theta)$, $n = 0, 1, 2, \dots$, with
multiplicity $m$: Dirichlet and Neumann $c_0 = \pi/a$, $\theta = 1$ (the Neumann zero mode has no zero-point energy),
mixed $c_0 = \pi/a$, $\theta = \tfrac12$, periodic $c_0 = 2\pi/a$, $\theta = 1$, $m = 2$. Everything below uses
$$F(x) = \tfrac12\,m\,c_0\,x\;g(\epsilon c_0 x), \tag{2.1}$$
the regulated zero-point energy of the mode with continuous label $x$; the energy is $\sum_{n\ge0}F(n+\theta)$.

## Canonical quantization

**Momentum and Hamiltonian.** $\pi = \partial\mathcal L/\partial(\partial_t\phi) = \partial_t\phi$ and
$H = \int_0^a dx\,\tfrac12[\pi^2 + (\partial_x\phi)^2]$.

**Mode expansion.** Insert $\phi = \sum_n q_n(t)u_n(x)$ and $\pi = \sum_n p_n(t)u_n(x)$, $p_n = \dot q_n$.
Orthonormality and an integration by parts, $\int(\partial_x\phi)^2 = -\int\phi\,\partial_x^2\phi$ (the boundary
term vanishes for each condition in Section 1), give
$$H = \sum_n \tfrac12\left(p_n^2 + \omega_n^2 q_n^2\right): \tag{3.1}$$
one harmonic oscillator of unit mass per mode.

**Commutators.** Imposing $[\phi(x), \pi(y)] = i\delta(x - y)$ and using completeness,
$\sum_n u_n(x)u_n(y) = \delta(x - y)$, is equivalent to $[q_n, p_m] = i\delta_{nm}$. Define
$a_n = (\omega_n q_n + ip_n)/\sqrt{2\omega_n}$. Then $[a_n, a_m^\dagger] = \delta_{nm}$ and
$$\phi(t, x) = \sum_n \frac{u_n(x)}{\sqrt{2\omega_n}}\left(a_n e^{-i\omega_n t} + a_n^\dagger e^{i\omega_n t}\right),\qquad
H = \sum_n \omega_n\left(a_n^\dagger a_n + \tfrac12\right). \tag{3.2}$$
(For periodic modes the complex $u_n$ pair $n$ with $-n$; the result is the same with $\omega_{-n} = \omega_n$.)
The $\tfrac12$ comes from $q_n^2$ and $p_n^2$ not commuting: $\omega^2q^2 + p^2 = 2\omega a^\dagger a + \omega$.

**Vacuum energy.**
$$E_0(a) = \langle 0|H|0\rangle = \tfrac12\sum_n\omega_n. \tag{3.3}$$

## Divergence

For Dirichlet walls $E_0 = (\pi/2a)\sum_{n\ge1}n$. The partial sums
$$E_N = \frac{\pi}{2a}\sum_{n=1}^{N}n = \frac{\pi N(N+1)}{4a} \tag{4.1}$$
grow without bound; the run finds a log-log slope of 1.99988 over $N \le 10^5$ (`truncated_slope`). The divergence is
not a property of the walls. Free space of length $L$ has mode density $L/\pi$ per unit $k$ and energy
$\tfrac12(L/\pi)\int_0^\infty k\,dk$, which diverges in the same way. Physical predictions must come from
differences in which this extensive part cancels.

## Regulated sum and reference subtraction

**Regulator.** Multiply each mode energy by $g(\epsilon\omega)$ with $g(0) = 1$ and $g$ decaying fast enough. With
$g(u) = e^{-u}$ and $q = e^{-\epsilon\pi/a}$, the Dirichlet sum is a derivative of a geometric series:
$$E(\epsilon) = \frac{\pi}{2a}\sum_{n\ge1}n q^n = \frac{\pi}{2a}\,\frac{q}{(1-q)^2} = \frac{\pi}{8a\sinh^2(\epsilon\pi/2a)}. \tag{5.1}$$
**Expansion.** With $x = \epsilon\pi/(2a)$ and $1/\sinh^2x = 1/x^2 - 1/3 + x^2/15 - \dots$,
$$E(\epsilon) = \frac{a}{2\pi\epsilon^2} - \frac{\pi}{24a} + \frac{\pi^3\epsilon^2}{480a^3} + O(\epsilon^4). \tag{5.2}$$
**Reference.** The same length of free space with the same regulator:
$$E_{\rm ref}(\epsilon) = \frac{a}{\pi}\int_0^\infty dk\,\tfrac12 k\,g(\epsilon k) = \frac{a}{\pi\epsilon^2}J_g,\qquad
J_g = \int_0^\infty \tfrac12 u\,g(u)\,du , \tag{5.3}$$
with $J_g = \tfrac12$ for the exponential and $\tfrac14$ for the Gaussian regulator. The code evaluates $J_g$ by
quadrature. For the exponential, $E_{\rm ref} = a/(2\pi\epsilon^2)$, exactly the pole of (5.2). Therefore
$$\Delta E(a, \epsilon) = E - E_{\rm ref} = -\frac{\pi}{24a} + \frac{\pi^3\epsilon^2}{480a^3} + O(\epsilon^4). \tag{5.4}$$
**Interpretation.** The regulator-dependent term is extensive (proportional to $a$) and is removed by the reference;
the remainder converges like $\epsilon^2$. The code does not use (5.1): it sums the modes term by term until
$g(\epsilon\omega)$ is below $10^{-(d+5)}$ for $d$ significant digits, subtracts (5.3), and extrapolates in
$\epsilon^2$ (Richardson: $\epsilon$, $\epsilon/2$, $\epsilon/4$). (5.1) is used only in the tests and as the error
reference for the precision study.

The other boundary conditions give, by the same steps, $\Delta E = +\pi/(48a)$ (mixed; the sum is
$\tfrac{\pi}{2a}\cosh(y/2)/(4\sinh^2(y/2))$ with $y = \epsilon\pi/a$) and $-\pi/(6a)$ (periodic; $c_0 = 2\pi/a$
and multiplicity 2 give $4\times(-\pi/24a)$).

**Cancellation.** At $\epsilon/a = 10^{-6}$, $E$ and $E_{\rm ref}$ are both $1.6\times10^{11}/a$ while the difference
is $0.13/a$. A floating-point evaluation of $E$ carries an absolute rounding error of order $u\,E_{\rm ref}$
($u = 2^{-53}$ in float64, $2^{-24}$ in float32), which grows like $\epsilon^{-2}$. This is the line drawn in Fig.
`cancellation`.

## Force from the energy

At fixed $\epsilon$, $F = -\partial_a\Delta E$. Since $\omega_n = c_n/a$, $\partial_a\omega_n = -\omega_n/a$, and for
each mode
$$\partial_a\left[\tfrac12\omega g(\epsilon\omega)\right] = \tfrac12\left[g(\epsilon\omega) + \epsilon\omega\,g'(\epsilon\omega)\right]\partial_a\omega .$$
$E_{\rm ref}$ is proportional to $a$, so $\partial_a E_{\rm ref} = E_{\rm ref}/a$. Together,
$$F = \frac1a\left[\sum_n \tfrac12 m\,\omega_n\big(g(\epsilon\omega_n) + \epsilon\omega_n g'(\epsilon\omega_n)\big) + E_{\rm ref}\right]. \tag{6.1}$$
For the exponential, $\sum\tfrac12\omega(1 - \epsilon\omega)e^{-\epsilon\omega} = -E_{\rm ref} + O(1)$, so the two
terms in the bracket cancel at order $\epsilon^{-2}$. Physically $E_{\rm ref}/a$ is the outward pressure of the
unconfined vacuum on the far side of the wall. In the limit, $F = -\partial_a(-\pi/24a) = -\pi/(24a^2)$.

The code evaluates (6.1) directly (`casimir.force`) and, independently, a fourth-order central difference of
$\Delta E$ (`casimir.force_fd`); they agree to $1.9\times10^{-12}$ at $\epsilon = 0.05a$ over all 27 separations
(`energy_force_relation`).

## Euler-Maclaurin form

For a smooth $F$ decaying at infinity, with Bernoulli polynomials $B_k(\theta)$,
$$\sum_{n\ge0}F(n+\theta) - \int_0^\infty F(x)\,dx = -\sum_{k\ge1}\frac{B_k(\theta)}{k!}F^{(k-1)}(0) , \tag{7.1}$$
as an asymptotic series. With (2.1), the integral is exactly $E_{\rm ref}$ (substitute $k = c_0 x$; the factor
$m/c_0 = a/\pi$ in every case). So the left side is $\Delta E$.

For $\theta = 0$: $B_1(0) = -\tfrac12$ multiplies $F(0) = 0$; $B_{\rm odd \ge 3}(0) = 0$. With
$F(x) = \tfrac12 m c_0 x\,g(\epsilon c_0 x)$,
$$F'(0) = \tfrac12 m c_0,\qquad F'''(0) = \tfrac32 m c_0 (\epsilon c_0)^2 g''(0),\ \dots$$
so
$$\Delta E = -\frac{B_2}{2!}F'(0) + O(\epsilon^2) = -\frac{1}{12}\cdot\frac{m c_0}{2} + O(\epsilon^2). \tag{7.2}$$
For Dirichlet $m c_0/2 = \pi/2a$, giving $-\pi/(24a)$. **The surviving term depends only on $g(0) = 1$**, not on
the shape of $g$: this is the regulator independence the run tests by comparing exponential and Gaussian cutoffs.
For $\theta = \tfrac12$, $B_2(\tfrac12) = -\tfrac1{12}$, which flips the sign and halves the size: $+\pi/(48a)$.

The code evaluates (7.1) to order $k = 8$ with numerically differentiated $F$ (`casimir.euler_maclaurin`) and
compares it with the direct sum at finite $\epsilon$ (`euler_maclaurin_vs_sum`, $2.1\times10^{-10}$).

## Zeta-function continuation

$\zeta(s, \theta) = \sum_{n\ge0}(n + \theta)^{-s}$ converges for $\mathrm{Re}\,s > 1$ and continues analytically
to all $s \ne 1$, with $\zeta(-1, \theta) = -B_2(\theta)/2$. Assigning
$$\tfrac12 m c_0\sum_{n\ge0}(n+\theta) \;\mapsto\; \tfrac12 m c_0\,\zeta(-1, \theta) = -\frac{m c_0}{4}B_2(\theta) \tag{8.1}$$
reproduces (7.2) exactly. The agreement is not a coincidence. The regulated sum is
$\sum F(n + \theta) = E_{\rm ref} + (\text{finite part}) + O(\epsilon^2)$, and the finite part is what analytic
continuation extracts: a regulator $(n + \theta)^{-s}$ instead of $g(\epsilon\omega)$ produces poles in $s$ in place
of poles in $\epsilon$, and continuation discards them. This works here because the discarded term is a pure power
of $\epsilon$ with no $\epsilon^0$ piece. In geometries where the regulated energy contains a $\log\epsilon$ term,
the zeta value and the cutoff result can differ, and the difference has to be resolved physically.

**What this is not.** $\sum_{n\ge1} n$ does not converge, and $-1/12$ is not its sum in any ordinary sense. Every
partial sum is positive and growing (4.1).

## Why a sharp cutoff fails

With $g(u) = \Theta(1 - u)$ and Dirichlet modes, let $x = a/(\pi\epsilon)$ and $N = \lfloor x\rfloor$. Then
$$\Delta E = \frac{\pi}{2a}\frac{N(N+1)}{2} - \frac{a}{\pi}\frac{1}{4\epsilon^2} = \frac{\pi}{4a}\left[N(N+1) - x^2\right].$$
Writing $x = N + \delta$, $0 \le \delta < 1$: $\Delta E = (\pi/4a)[N(1 - 2\delta) - \delta^2]$. The bracket swings
between about $+N$ and $-N$ as $\delta$ runs over $[0, 1)$: the amplitude grows like $1/\epsilon$ and there is no
limit. In (7.1) the step function has no derivatives at the cutoff, so the expansion that produces the
regulator-independent term does not exist. The run measures a spread of 185 (in units of $1/a$) over
$\epsilon/a \in [0.002, 0.01]$.

## Electromagnetic modes between ideal plates

Plates at $z = 0, a$, infinite in $x, y$; perfect conductors: $\mathbf E_\parallel = 0$ and $B_z = 0$ on the plates.
Fields $\propto e^{i\mathbf k_\parallel\cdot\mathbf x_\parallel - i\omega t}$:

* TM modes: $E_z \propto \cos(n\pi z/a)$, $n = 0, 1, 2, \dots$ (then $E_\parallel \propto \sin(n\pi z/a)$ vanishes on the
  plates);
* TE modes: $E_\parallel \propto \sin(n\pi z/a)$ with $E_z = 0$, $n = 1, 2, \dots$ ($n = 0$ would vanish identically).

So $n \ge 1$ has two polarizations and $n = 0$ one, with $\omega = \sqrt{k_\parallel^2 + (n\pi/a)^2}$. With plate area
$A$ and $\int d^2k_\parallel\,A/(2\pi)^2$ replacing the transverse sum,
$$\frac{E}{A} = \sideset{}{'}\sum_{n\ge0}\, 2\int\frac{d^2k_\parallel}{(2\pi)^2}\,\tfrac12\omega\,g(\epsilon\omega),$$
where $\sum'$ gives $n = 0$ the weight $\tfrac12$. Using $k_\parallel dk_\parallel = \omega\,d\omega$ and
$\kappa_n = n\pi/a$:
$$\frac{E}{A} = \sideset{}{'}\sum_{n\ge0}\frac{1}{2\pi}I(\kappa_n),\qquad I(\kappa) = \int_\kappa^\infty\omega^2 e^{-\epsilon\omega}d\omega
= e^{-\epsilon\kappa}\left(\frac{\kappa^2}{\epsilon} + \frac{2\kappa}{\epsilon^2} + \frac{2}{\epsilon^3}\right). \tag{10.1}$$
The inner integral is elementary and is checked against quadrature in the tests; the sum over $n$ is evaluated
term by term. The reference is the continuum in $k_z$ with two polarizations:
$$\frac{E_{\rm ref}}{A} = \frac a\pi\int_0^\infty d\kappa\,\frac{1}{2\pi}I(\kappa) = \frac{3a}{\pi^2\epsilon^4}. \tag{10.2}$$
The divergence is now $\epsilon^{-4}$, so the cancellation is far more severe than in 1+1D.

## Ideal-plate energy and pressure

Apply (7.1) with $\theta = 0$ to $F(x) = I(\pi x/a)/(2\pi)$. Since $\sum' = \sum - F(0)/2$ and $B_1(0) = -\tfrac12$,
the $F(0)$ terms cancel and
$$\frac{\Delta E}{A} = -\sum_{k\ge1}\frac{B_{2k}}{(2k)!}F^{(2k-1)}(0).$$
From $I'(\kappa) = -\kappa^2e^{-\epsilon\kappa}$: $I'(0) = 0$, $I'''(0) = -2$, $I^{(5)}(0) = -12\epsilon^2$. With
$F^{(j)}(0) = (\pi/a)^j I^{(j)}(0)/(2\pi)$:
$$\frac{\Delta E}{A} = -\frac{B_4}{4!}\left(\frac\pi a\right)^3\frac{-2}{2\pi} + O(\epsilon^2) = -\frac{1}{720}\cdot\frac{\pi^2}{a^3} + O(\epsilon^2)\quad\Rightarrow\quad
\frac{\Delta E}{A} = -\frac{\pi^2\hbar c}{720a^3}. \tag{11.1}$$
**Pressure.** At fixed $\epsilon$, $\partial_a I(\kappa_n) = I'(\kappa_n)(-\kappa_n/a) = \kappa_n^3e^{-\epsilon\kappa_n}/a$, so
$$P = -\frac{1}{a}\left[\frac{1}{2\pi}\sum_{n\ge1}\kappa_n^3e^{-\epsilon\kappa_n} - \frac{E_{\rm ref}}{A}\right]
\;\xrightarrow{\epsilon\to0}\; -\frac{\pi^2\hbar c}{240a^4}. \tag{11.2}$$
This is (6.1) for the plates. The code evaluates both brackets term by term in 30- and 40-digit arithmetic
(`em_energy_difference`, `em_pressure`) and extrapolates in $\epsilon^2$.

**Check by Abel-Plana.** The validation script uses the Abel-Plana formula,
$\sum_{n\ge0}f(n) - \int_0^\infty f = \tfrac12 f(0) + i\int_0^\infty[f(it) - f(-it)]/(e^{2\pi t} - 1)\,dt$, which needs no
regulator for polynomial $f$: for the plates $f(it) - f(-it) \propto t^3$ and $\int_0^\infty t^3/(e^{2\pi t}-1)dt = 1/240$.

## Dimensions

Restoring units: $\omega$ has units 1/s, $\hbar\omega$ J, and $\Delta E \propto \hbar c/a$ (J), $F \propto \hbar c/a^2$
(N), $\Delta E/A \propto \hbar c/a^3$ (J/m²), $P \propto \hbar c/a^4$ (Pa). Numerically, $\hbar c = 3.1615\times10^{-26}$ J m, so at $a = 1\,\mu$m,
$P = -\pi^2\times3.1615\times10^{-26}/(240\times10^{-24})$ Pa $= -1.300\times10^{-3}$ Pa.


# Casimir effect: methods, results and development record

This file collects the methods, the results and the development record of the project. The physics is in
`theory.md` and the derivations in `derivation.md`.

## Methods

### Units, parameters and arithmetic

$\hbar = c = 1$ in the code; lengths are in an arbitrary unit and energies in its inverse. SI pressures use
$\hbar c$ from `scipy.constants` (CODATA 2018). All parameters are in `configs/default.json`, and every number in
this file is read from `results/experiment_results/`.

Three kinds of arithmetic are used deliberately:
- float64 with NumPy pairwise summation in blocks of $2^{20}$ terms;
- float32, only in the precision study;
- mpmath with 30 or 40 significant digits and `mp.fsum`.

The number of terms is chosen so that $g(\epsilon\omega)$ falls below $10^{-(d+5)}$ for $d$ working digits. For the
exponential regulator this is about $(d+5)\ln10/(\epsilon c_0)$ terms, for example 2950 at $\epsilon/a = 0.01$ with
30 digits.

### Numerical methods

* **Mode sums.** $E(a, \epsilon) = \sum_n \tfrac12 m\,\omega_n g(\epsilon\omega_n)$, summed term by term
  (`casimir.mode_sum`). Regulators: exponential, Gaussian, sharp.
* **Reference.** $E_{\rm ref} = (a/\pi)J_g/\epsilon^2$ with $J_g = \int_0^\infty\tfrac12 u g(u)du$ evaluated by
  quadrature (`scipy.integrate.quad` or `mpmath.quad`).
* **Removing the regulator.** Richardson extrapolation in $\epsilon^2$ from $\epsilon_0, \epsilon_0/2, \epsilon_0/4$
  (`casimir.richardson`). It is justified for the exponential and Gaussian regulators, whose $\Delta E$ expands in
  even powers of $\epsilon$ (derivation.md, Sections 5 and 7). It is not used for the sharp cutoff.
* **Force.**
  - mode-by-mode derivative (6.1) (`casimir.force`);
  - independently, a fourth-order central difference of $\Delta E$ with relative step $10^{-4}$ (`casimir.force_fd`).
* **Euler-Maclaurin** to order $B_8$ with derivatives by `mpmath.diff`; **zeta continuation** with the Hurwitz zeta
  function `mpmath.zeta(-1, theta)`.
* **Spectrum check.** Second-order finite-difference Laplacian with the matching boundary conditions, on 400 to
  3200 points (`experiments.fd_laplacian_modes`).
* **EM plates.** Elementary inner integral (10.1), sum over $n$ term by term, reference (10.2) by quadrature,
  pressure by the mode derivative (11.2). The separation sweep and the EM sweep call `src/interface.py`, the
  public functions used by the tests.

### Experiments

| ID | Question | Method | Output |
|---|---|---|---|
| E1 | Spectra, mode shapes, mode counting; spectrum check | four bcs, $a = 0.5, 1, 2$; FD Laplacian | `modes.json` |
| E2 | Divergence and subtraction | truncated sums to $N = 10^5$; $E$, $E_{\rm ref}$, $\Delta E$ for $\epsilon/a = 0.3 \dots 10^{-3}$ (40 digits) | `divergence.json` |
| E3 | Cutoff convergence, sharp cutoff, number of modes | exp and Gauss, 3 bcs, 12 values of $\epsilon$; sharp cutoff at 400 values; truncated sums at $\epsilon/a = 0.01$ | `cutoff.json` |
| E4 | Energy and force vs separation | 9 separations $0.3 \dots 10$, 3 bcs, Richardson from $\epsilon_0 = 0.05a$ | `separation.json` |
| E5 | Method comparison | exp, Gauss, Euler-Maclaurin, zeta for 4 bcs at $\epsilon = 0.05a$ | `methods.json` |
| E6 | Precision and cancellation | float32, float64, 40-digit sums for $\epsilon/a = 0.3 \dots 10^{-6}$ (40 digits only down to $3\times10^{-4}$, run time) | `precision.json` |
| E7 | EM plates | $\epsilon/a = 0.3 \dots 0.003$; Richardson; SI sweep 10 nm to 10 µm | `electromagnetic.json` |
| E8 | Regulator independence | exp vs Gauss, Richardson with 4 levels from $\epsilon = 0.05a$ | `regulator_independence.json` |

The precision study needs an error reference at $\epsilon/a$ down to $10^{-6}$, where a 40-digit term-by-term sum
would take hours. There the reference is the summation identity (5.1), evaluated at 60 digits and labelled as such
in the data and the figure. It is not used anywhere else as a result.

### Choices made after inspecting data

A dry run before the recorded run led to these changes. They are listed so that no result depends on an undisclosed
choice. No threshold was changed.

1. **Finite-difference spectrum.** The first FD check removed zero modes with an absolute tolerance of $10^{-9}/a$.
   For the periodic and Neumann Laplacians, round-off makes the zero eigenvalue about $10^{-4}/a$ in $k$. The zero
   mode then passed the filter and was compared with the first nonzero frequency (relative error 1). The fix drops
   the lowest eigenvalue by index. With the threshold of $10^{-5}$ kept, the periodic fifth mode (predicted FD error
   $(kh)^2/24$) needs $N \gtrsim 2000$, so the grids were raised from $200 \dots 1600$ to $400 \dots 3200$.
2. **Regulator-independence start value.** With Richardson from $\epsilon_0 = 0.1a$, exponential and Gaussian agreed
   to $1.2\times10^{-11}$ for Dirichlet but only $1.7\times10^{-8}$ for periodic, against the $10^{-9}$ threshold.
   The periodic spectrum has twice the spacing, so the effective expansion parameter $\epsilon c_0$ is twice as
   large and the Gaussian's residual $O(\epsilon^8)$ term is not yet negligible. The start value was lowered to
   $0.05a$. The threshold was kept.
3. **Error of the extended-precision sums.** The first version converted the 40-digit result to float64 before
   comparing it with the identity, so the measured error was exactly 0, which says nothing. The error is now taken
   at 60 digits before rounding.

### Validation layers

1. `tests/test_casimir.py`: 27 unit tests, including mode shapes against the boundary conditions, the regulated
   sums against the closed-form identity, the force against finite differences, scaling, Euler-Maclaurin, zeta values,
   the EM inner integral against quadrature and the EM sum against its polylogarithm closed form.
2. `results/checks.json`: 20 project checks from the run.
3. `validation/check_independent.py` (validation role, imports nothing from `src/`): the Abel-Plana formula, which
   needs no regulator, for all 27 separation points and for the EM energy and pressure; SI conversion with
   independently typed constants; the energy-force relation from the recorded data; a finite-regulator signature.
4. `validation/js_core_check.js`: the numerical core of the interactive page against Python.

## Results

Numbers are from `experiment_results/` (full run, 49 s). Lengths are in units of $a$ unless stated, and
$\hbar = c = 1$. "Computed" means a term-by-term mode sum; "analytic" means a closed-form value used for comparison.

### Modes and mode counting

![normal modes](figures/normal_modes.png)

The four boundary conditions give the expected standing waves: nodes at both walls for Dirichlet, antinodes for
Neumann, one of each for the mixed case. The finite-difference Laplacian, which knows nothing about the closed-form
spectra, reproduces the lowest five frequencies of every case with second-order convergence. The observed orders are
1.99999 to 2.0005, and the relative error at 3200 points is $8\times10^{-7}$ to $4\times10^{-6}$, in line with
$(kh)^2/24$.

![mode density](figures/mode_density.png)

Confinement shifts the whole spectrum up as $1/a$ and makes the mode count a staircase. All four staircases follow
the continuum line $a\omega/\pi$ on average. The mixed staircase sits half a step to the right and the periodic one
has steps of two modes, twice as far apart. The Casimir energy is the small, regulator-independent remainder of the
difference between staircase and line. This is why the four cases give different signs and sizes while sharing the
same divergent part.

### Divergence and the reference subtraction

![divergence](figures/divergence_and_subtraction.png)

Without a regulator the truncated sum grows as $\pi N^2/(4a)$: the fitted slope over $N \le 10^5$ is 1.99988, and the
partial sums reach $7.9\times10^9$ at $N = 10^5$ without any sign of a limit. With the exponential regulator, the
mode sum and the continuum are both of order $a/(2\pi\epsilon^2)$. At $\epsilon = 10^{-3}a$ they are
159154.81219 and 159154.94309; their difference, $-0.13089963$, is 6 parts in $10^7$ of either and agrees with
$-\pi/24 = -0.13089969$ to $6.5\times10^{-8}$. Over $\epsilon/a$ from 0.3 to $10^{-3}$ the difference stays between
$-0.1253$ and $-0.1309$ while the two energies change by five orders of magnitude.

### Removing the regulator

![cutoff convergence](figures/cutoff_convergence.png)

The deviation from the limit falls as $\epsilon^2$ for both regulators and all three tested boundary conditions.
Observed orders are 1.9998 to 2.0012. The coefficient matches derivation.md (5.4): at $\epsilon = 0.3a$ the
Dirichlet deviation is $5.6\times10^{-3}$, against $\pi^3(0.3)^2/480 = 5.8\times10^{-3}$ from the leading term. The
periodic curves lie about 16 times higher, as expected from the doubled $c_0$ ($2^4$ in the $\epsilon^2/a^3$
coefficient once the multiplicity and $c_0^3$ are included). The Gaussian regulator gives a larger deviation at the
same $\epsilon$ but the same order.

The right panel fixes $\epsilon = 0.01a$ and truncates the sum. Below $n \approx a/(\pi\epsilon) \approx 32$ the
truncated difference is wrong by $10^3$. Above it the error falls exponentially, as the
regulator factor $e^{-\pi\epsilon n/a}$ does. It reaches the 30-digit floor at about 1700 terms, of the 2950 the
code includes. The number of modes needed is set by the regulator, not by
the separation.

![sharp cutoff](figures/sharp_cutoff.png)

A sharp cutoff does not converge. As $\epsilon$ decreases, $\Delta E$ jumps each time a mode crosses $1/\epsilon$ and
the envelope grows like $1/\epsilon$, exactly as derivation.md, Section 9 predicts. The values run from
$+1.16$ at $\epsilon = 0.05a$ to $+86$ at $\epsilon = 0.002a$, with a spread of 185 over $\epsilon/a \in [0.002, 0.01]$.
Two smooth regulators agree with each other and with the limit; a non-smooth one does not. That is the content of
"regulator independence": it holds within a class of regulators, and the class is defined by smoothness.

### Energy and force versus separation

![energy vs separation](figures/casimir_energy_separation.png)
![force vs separation](figures/casimir_force_separation.png)

Richardson extrapolation from $\epsilon = 0.05a$, $0.025a$, $0.0125a$ removes the regulator. Over 9 separations
from 0.3 to 10 and three boundary conditions:
- the extrapolated energies agree with $-\pi/24a$, $+\pi/48a$ and $-\pi/6a$ to $1.0\times10^{-9}$ (relative);
- the forces from the mode-by-mode derivative agree to $7.3\times10^{-9}$;
- the log-log slopes are $-1$ and $-2$ to $4\times10^{-16}$.

The finite-difference force agrees with the mode-derivative force to $1.9\times10^{-12}$ at the unextrapolated
$\epsilon = 0.05a$. The energy-force relation therefore holds at finite regulator, not only in the limit. Dirichlet
and periodic walls attract; the mixed configuration repels. A sign change with boundary conditions alone is
possible because the energy is a difference of two infinities. Nothing forces it to be negative.

### Comparing methods

![method comparison](figures/method_comparison.png)

At $\epsilon = 0.05a$ (Dirichlet, analytic $-0.1308996939$):

| method | $\Delta E\,a$ | relative deviation |
|---|---|---|
| exponential, $\epsilon = 0.05a$ | $-0.1307383609$ | $1.2\times10^{-3}$ |
| Euler-Maclaurin to $B_8$, exponential, $\epsilon = 0.05a$ | $-0.1307383609$ | same as the sum to $8\times10^{-13}$ |
| exponential, Richardson | $-0.1308996939$ | $1.6\times10^{-11}$ |
| Gaussian, Richardson | $-0.1308996942$ | $2.0\times10^{-9}$ |
| zeta continuation | $-0.1308996939$ | 0 (closed form) |

Neumann gives the same numbers as Dirichlet (its extra mode has zero frequency). Mixed and periodic follow the same
pattern; the periodic Gaussian Richardson value deviates by $1.3\times10^{-7}$ because the effective $\epsilon c_0$
is twice as large.

![Euler-Maclaurin terms](figures/euler_maclaurin_terms.png)

The Euler-Maclaurin terms show why the methods agree. The $B_2$ term is $-0.1309$ at every $\epsilon$; it is the
Casimir energy and depends only on $g(0) = 1$. The $B_4$, $B_6$ and $B_8$ terms fall as $\epsilon^2$, $\epsilon^4$
and $\epsilon^6$: $5.8\times10^{-3}$, $2.0\times10^{-4}$ and $6.4\times10^{-6}$ at $\epsilon = 0.3a$, versus
$5.8\times10^{-7}$, $2.0\times10^{-12}$ and $6.4\times10^{-18}$ at $0.003a$. Zeta continuation keeps exactly the
$B_2$ term, which is why it gives the right answer here without a regulator.

### Numerical precision and cancellation

![cancellation](figures/cancellation.png)

The error in $\Delta E$ follows $u\,E_{\rm ref}$, the rounding unit times the size of the numbers being subtracted:

| $\epsilon/a$ | $E_{\rm ref}\,a$ | float32 error | float64 error | 40-digit error |
|---|---|---|---|---|
| 0.3 | 1.77 | $2.8\times10^{-7}$ | $2.8\times10^{-17}$ | $2.3\times10^{-41}$ |
| $1.0\times10^{-2}$ | $1.5\times10^{3}$ | $3.3\times10^{-5}$ | $3.0\times10^{-13}$ | $2.0\times10^{-38}$ |
| $3.6\times10^{-4}$ | $1.2\times10^{6}$ | $5.9\times10^{-3}$ | $1.1\times10^{-10}$ | $2.2\times10^{-35}$ |
| $1.6\times10^{-4}$ | $6.6\times10^{6}$ | $0.87$ | $3.9\times10^{-10}$ | not run |
| $1.0\times10^{-6}$ | $1.6\times10^{11}$ | $1.6\times10^{4}$ | $2.1\times10^{-5}$ | not run |

The float64 error grows with fitted slope $-2.09$ for $\epsilon/a < 10^{-3}$, close to the $\epsilon^{-2}$ of
$E_{\rm ref}$. In float32 the Casimir energy is lost entirely below $\epsilon \approx 2\times10^{-4}a$: the error
exceeds the answer. Extended precision removes the problem. The 40-digit error stays at about $10^{-40}E_{\rm ref}$
at all tested $\epsilon$. Precision only matters when the regulator is pushed far below what convergence requires:
float64 at $\epsilon = 0.01a$ already gives the limit to $10^{-5}$ through the $\epsilon^2$ term, and Richardson
extrapolation from there is more accurate than going to smaller $\epsilon$.

### Electromagnetic plates

![EM convergence](figures/em_convergence.png)

The regulated plate energy and pressure converge as $\epsilon^2$ (observed order of the pressure error 1.9998). At
$\epsilon = 0.003a$ the pressure differs from $-\pi^2/240$ by $8.7\times10^{-7}$, the regulator error.
Richardson extrapolation from $\epsilon = 0.05a$ gives:
- $P = -0.0411233517$, against $-\pi^2/240 = -0.0411233517$, relative deviation $3.0\times10^{-10}$;
- $\Delta E/A = -0.0137077839$, relative deviation $9.9\times10^{-11}$.

The $\epsilon^{-4}$ divergence makes the subtraction harsher than in 1+1D: at $\epsilon = 0.003a$,
$E_{\rm ref}/A = 1.1\times10^{10}$. Even so, the float64 pressure differs from the 30-digit one by at most
$1.8\times10^{-6}$ (relative) over the tested range. That is small next to the regulator error at the same
$\epsilon$.

![EM pressure](figures/em_pressure_si.png)

In SI units the computed pressure scales as $a^{-4}$ with fitted slope $-4.00000000004$ from 10 nm to 10 µm. At
$a = 1\,\mu$m it is $-1.3001258\times10^{-3}$ Pa, against $-\pi^2\hbar c/(240a^4) = -1.3001258\times10^{-3}$ Pa. At
10 nm the ideal formula gives $1.3\times10^5$ Pa, about one atmosphere. That separation is far below the plasma
wavelength of any metal, so the number illustrates the $a^{-4}$ law rather than a physical prediction.

### Independent validation

The Abel-Plana formula needs no regulator. It agrees with the extrapolated project energies at all 27 separation
points to $1.0\times10^{-9}$, and with the EM energy and pressure to $9.9\times10^{-11}$ and $3.0\times10^{-10}$. A separate test
with randomly drawn separations, regulators and scale factors compared the finite-$\epsilon$ energy, force, periodic
energy, EM energy and pressure with a 50-digit closed-form evaluation of the regulated sums; all agreed to double
precision.

### What the results show, and what they do not

The computations show three things for both systems:
- a divergent zero-point sum, regulated and compared with the same-regulated continuum, leaves a finite remainder;
- the remainder does not depend on which smooth regulator is used;
- it reproduces the closed-form Casimir energies and forces to the precision of the extrapolation.

They also show that this independence fails for a sharp cutoff, and that cancellation, not summation, limits
floating-point evaluations.

They do not show anything about real plates. The ideal-conductor, zero-temperature, infinite-plate assumptions are
built into the model (theory.md, Section 7). Below about 100 nm the plasma frequency of a real metal matters, and
above a few micrometres at room temperature thermal photons do. Neither is modelled. The discarded $a/\epsilon^2$
term, the vacuum energy density of free space, is not measured by any of this.

### Remaining questions

* The 1+1D model has no surface divergence ($\propto 1/\epsilon$, independent of $a$). In three dimensions with a
  Dirichlet scalar it does. How would such a term show up in the computed $\Delta E(\epsilon)$, and why does it not
  affect the force?
* A plasma-model plate (reflection only below $\omega_p$) is a physically motivated regulator. Running the same code
  with $g(\epsilon\omega)$ replaced by such a response would connect the ideal result to the Lifshitz formula. It
  would no longer be regulator independent, because the regulator is then physical.

## Development record

### Starting point and method choice

The physical question is how a divergent sum yields a finite force. A purely analytic treatment would answer it
in a few lines with (5.1) and would hide every numerical issue the prompt asked about. The code therefore never
evaluates a closed form for the regulated sum: it adds modes one by one, subtracts a reference whose integral is
obtained by quadrature, and removes the regulator by Richardson extrapolation. Closed forms appear only in the
tests and the precision-study error reference (labelled).

A single uniform parameterization of the spectrum, $\omega = c_0(n + \theta)$ with multiplicity $m$, covered all four
boundary conditions. It also made the continuum, Euler-Maclaurin and zeta formulas use the same function $F(x)$.
This choice came early and kept the code short.

### Problems encountered during implementation

1. **Wrong sign in the mode-by-mode force.** The first version of `force` subtracted $E_{\rm ref}/a$ instead of
   adding it. The first sanity run returned $F = -3183$ at $\epsilon = 0.01$, against $-0.1309$ from the finite
   difference of $\Delta E$. Redoing the derivative showed that $\partial_a$ of the inside sum is
   $-(1/a)\sum\tfrac12\omega(g + \epsilon\omega g')$, whose leading part is $+E_{\rm ref}/a$, so the exterior term
   must enter with a plus sign (derivation.md, Section 6). After the fix the two force evaluations agree to
   $10^{-12}$. The sign is the piston picture: the outside vacuum pushes inward.
2. **SciPy tolerance.** `quad` refuses `epsrel = 1e-14` with `epsabs = 0`; it was set to `1e-13`.
3. **Zero modes in the finite-difference check** (Methods, "Choices made after inspecting data", item 1). Round-off makes the periodic zero
   eigenvalue about $10^{-4}/a$ in $k$, larger than the $10^{-9}/a$ filter. The filter was replaced by dropping
   the lowest eigenvalue. The grid was then raised to 3200 points because the predicted $(kh)^2/24$ error of the
   fifth periodic mode exceeded the threshold at 1600.
4. **Gaussian regulator, periodic case** (Methods, "Choices made after inspecting data", item 2). Exponential and Gaussian disagreed by
   $1.7\times10^{-8}$ after Richardson from $\epsilon = 0.1a$, only for periodic walls. Lowering $\epsilon$ to $0.05a$
   brought the difference to $5\times10^{-11}$. The cause is the doubled $c_0$, which doubles the effective expansion
   parameter.
5. **A precision measurement that measured nothing** (Methods, "Choices made after inspecting data", item 3). The 40-digit error was first computed
   after rounding to float64 and came out as exactly zero. It is now computed at 60 digits.
6. **Two code paths.** The experiments first bypassed `interface.py`, the functions the tests call. The separation
   and EM sweeps were changed to use it, so that the tested functions are the ones that produce the results, and the
   run was repeated.
7. **A mislabelled metric found while writing the analysis.** `worst_float64_rel_err` compared the float64 EM
   pressure with the $\epsilon \to 0$ analytic value, so its value of 0.196 was the regulator error at $\epsilon = 0.3a$,
   not a precision problem. Reporting it as cancellation would have been wrong. It was replaced by the float64 vs
   30-digit difference, $1.8\times10^{-6}$, and the run repeated.
8. **Interactive page speed.** The first version of the browser page took about 2 s per control change, because the
   EM reference integral was recomputed by Simpson's rule on 40000 points at each call. With $u = \epsilon k$ the
   integral is a pure number times $a/\epsilon^4$, so it is now computed once. The control sweep went from 3.5 to
   2.4 minutes for 107 states.
9. **Bibliography.** Crossref lists only the first author for Plunien, Müller and Greiner (1986), and dates the
   Peskin-Schroeder DOI to the 2018 reissue. Both are recorded as Crossref returns them. Casimir (1948) has no DOI and
   is entered by hand with a note.

### Unexpected numerical behaviour

* The float64 cancellation error follows $2^{-53}E_{\rm ref}$ closely. The fitted slope is $-2.09$ rather than
  $-2$, because the summation error of $\sim10^7$ terms adds to the rounding of the final numbers at the smallest
  $\epsilon$.
* In float32 the error is not monotonic in $\epsilon$; the 0.04 at $\epsilon = 8\times10^{-4}a$ is larger than the
  0.006 at $3.6\times10^{-4}a$. Rounding errors of two large numbers partly cancel by chance. The trend still follows
  $2^{-24}E_{\rm ref}$.
* The EM calculation was expected to be limited by cancellation. Over the range where the regulator error is
  acceptable ($\epsilon \ge 0.003a$), float64 is good to $2\times10^{-6}$ and the regulator error dominates. The
  cancellation only becomes the limiting factor if one tries to remove the regulator by brute force instead of
  extrapolating.
* The comparisons with the 50-digit closed form gave exactly 0. This is not a degenerate test: a 30-digit sum and a
  50-digit closed form rounded to float64 are identical numbers.


# Figures

Each figure answers the question in its caption; the discussion is in the write-up.

![What do the lowest normal modes look like under each boundary condition?](figures/normal_modes.png)

![How does confinement change the spectrum and the number of modes below a frequency, compared with the continuum?](figures/mode_density.png)

![Does the bare zero-point sum have a limit, and what survives when a regulated continuum with the same regulator is subtracted?](figures/divergence_and_subtraction.png)

![How fast does the regulated energy difference approach its limit as the cutoff is removed, and how many modes must be summed at fixed cutoff?](figures/cutoff_convergence.png)

![Does the subtraction work with a sharp frequency cutoff, or does the result depend on where the last mode falls relative to the cutoff?](figures/sharp_cutoff.png)

![How does the extrapolated Casimir energy scale with the separation a?](figures/casimir_energy_separation.png)

![How does the Casimir force, computed from the mode-by-mode derivative, scale with a, and is it attractive or repulsive?](figures/casimir_force_separation.png)

![Do exponential and Gaussian regulators, Euler-Maclaurin and zeta continuation give the same finite energy for each boundary condition?](figures/method_comparison.png)

![Which Euler-Maclaurin terms survive as the regulator is removed?](figures/euler_maclaurin_terms.png)

![How large is the round-off error from subtracting two numbers of size 1/eps^2, and does extended precision remove it?](figures/cancellation.png)

![How does the regulated electromagnetic energy and pressure between ideal plates converge, and where does float64 fail?](figures/em_convergence.png)

![What pressure do ideal parallel plates feel between 10 nm and 10 um?](figures/em_pressure_si.png)

# References

1. Bordag, M., Mohideen, U., Mostepanenko, V.M. (2001). *New developments in the Casimir effect*. doi:10.1016/S0370-1573(01)00015-1.
2. Bordag, Michael, Klimchitskaya, Galina Leonidovna, Mohideen, Umar, Mostepanenko, Vladimir Mikhaylovich (2009). *Advances in the Casimir Effect*. doi:10.1093/acprof:oso/9780199238743.001.0001.
3. Plunien, G (1986). *The Casimir effect*. doi:10.1016/0370-1573(86)90020-7.
4. Brown, Lowell S., Maclay, G. Jordan (1969). *Vacuum Stress between Conducting Plates: An Image Solution*. doi:10.1103/PhysRev.184.1272.
5. Lamoreaux, S. K. (1997). *Demonstration of the Casimir Force in the 0.6 to
                    <mml:math xmlns:mml="http://www.w3.org/1998/Math/MathML" display="inline">
                      <mml:mn>6</mml:mn>
                      <mml:mi/>
                      <mml:mi>μ</mml:mi>
                      <mml:mi>m</mml:mi>
                    </mml:math>
                    Range*. doi:10.1103/PhysRevLett.78.5.
6. Mohideen, U., Roy, Anushree (1998). *Precision Measurement of the Casimir Force from 0.1 to
                    <mml:math xmlns:mml="http://www.w3.org/1998/Math/MathML" display="inline">
                      <mml:mn>0.9</mml:mn>
                      <mml:mi/>
                      <mml:mi mathvariant="italic">μ</mml:mi>
                      <mml:mi>m</mml:mi>
                    </mml:math>*. doi:10.1103/PhysRevLett.81.4549.
7. Bressi, G., Carugno, G., Onofrio, R., Ruoso, G. (2002). *Measurement of the Casimir Force between Parallel Metallic Surfaces*. doi:10.1103/PhysRevLett.88.041804.
8. Jaffe, R. L. (2005). *Casimir effect and the quantum vacuum*. doi:10.1103/PhysRevD.72.021301.
9. Milton, K A (2001). *The Casimir Effect*. doi:10.1142/4505.
10. Elizalde, Emilio (2012). *Ten Physical Applications of Spectral Zeta Functions*. doi:10.1007/978-3-642-29405-1.
11. Peskin, Michael E. (2018). *An Introduction To Quantum Field Theory*. doi:10.1201/9780429503559.