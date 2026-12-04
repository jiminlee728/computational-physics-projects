# Theory: vacuum energy, boundaries and regularization

## 1. The question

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

## 2. A field as a set of oscillators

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

## 3. Why the sum diverges and what is subtracted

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

## 4. Force

The force on a wall is $F = -\partial\Delta E/\partial a$ at fixed regulator. In the 1+1D model this is
$-\pi\hbar c/(24a^2)$ for Dirichlet walls, an attraction. The reference term contributes $+E_{\rm ref}/a$ to the
force, which is the pressure of the unconfined vacuum pushing on the outside of the wall; it cancels the leading
divergence of the inside sum (derivation.md, Section 6). This "piston" reading is why the subtraction is more than
a bookkeeping device: a force needs both sides of the wall.

## 5. Regularization, analytic continuation, renormalization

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

## 6. Electromagnetic field between ideal plates

Between perfectly conducting plates at $z = 0$ and $z = a$ the tangential electric field vanishes at the plates, so
$k_z = n\pi/a$. For $n \ge 1$ there are two polarizations (TE and TM); for $n = 0$ only the TM mode with a uniform
$E_z$ survives. Each $(n, \mathbf k_\parallel)$ mode has $\omega = c\sqrt{k_\parallel^2 + (n\pi/a)^2}$, and the
energy per unit area is a sum over $n$ of an integral over $\mathbf k_\parallel$. The same regulator-and-subtract
procedure, with the continuum in $k_z$ as reference, gives (derivation.md, Sections 10-11)
$$\frac{\Delta E}{A} = -\frac{\pi^2\hbar c}{720a^3},\qquad P = -\frac{\partial}{\partial a}\frac{\Delta E}{A} = -\frac{\pi^2\hbar c}{240a^4}.$$
At $a = 1\,\mu$m this is $-1.30$ mPa.

## 7. What the ideal result assumes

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

## 8. What the Casimir effect does not determine

The calculation only ever uses energy differences. The term proportional to $a/\epsilon^2$, the energy density of
empty space, is discarded because it does not depend on the positions of the plates. The Casimir force therefore
says nothing about the absolute value of the vacuum energy density, or about its gravitational effect. The force
can also be derived without zero-point energies, as the retarded van der Waals interaction between the charges in
the plates, which vanishes as the fine-structure constant goes to zero [jaffe2005]. The mode-sum picture used here
is a convenient and correct way to compute the idealized limit, not evidence that zero-point energy is physical in
an absolute sense.
