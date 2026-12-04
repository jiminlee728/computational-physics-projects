# Derivations

Units: $\hbar = c = 1$ unless written out. Energies are then inverse lengths; $\hbar c$ restores SI. The numbered
results are the ones the code in `src/casimir.py` evaluates or tests.

## 1. Action and field equation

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

## 2. Normal modes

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

## 3. Canonical quantization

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

## 4. Divergence

For Dirichlet walls $E_0 = (\pi/2a)\sum_{n\ge1}n$. The partial sums
$$E_N = \frac{\pi}{2a}\sum_{n=1}^{N}n = \frac{\pi N(N+1)}{4a} \tag{4.1}$$
grow without bound; the run finds a log-log slope of 1.99988 over $N \le 10^5$ (`truncated_slope`). The divergence is
not a property of the walls. Free space of length $L$ has mode density $L/\pi$ per unit $k$ and energy
$\tfrac12(L/\pi)\int_0^\infty k\,dk$, which diverges in the same way. Physical predictions must come from
differences in which this extensive part cancels.

## 5. Regulated sum and reference subtraction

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

## 6. Force from the energy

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

## 7. Euler-Maclaurin form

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

## 8. Zeta-function continuation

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

## 9. Why a sharp cutoff fails

With $g(u) = \Theta(1 - u)$ and Dirichlet modes, let $x = a/(\pi\epsilon)$ and $N = \lfloor x\rfloor$. Then
$$\Delta E = \frac{\pi}{2a}\frac{N(N+1)}{2} - \frac{a}{\pi}\frac{1}{4\epsilon^2} = \frac{\pi}{4a}\left[N(N+1) - x^2\right].$$
Writing $x = N + \delta$, $0 \le \delta < 1$: $\Delta E = (\pi/4a)[N(1 - 2\delta) - \delta^2]$. The bracket swings
between about $+N$ and $-N$ as $\delta$ runs over $[0, 1)$: the amplitude grows like $1/\epsilon$ and there is no
limit. In (7.1) the step function has no derivatives at the cutoff, so the expansion that produces the
regulator-independent term does not exist. The run measures a spread of 185 (in units of $1/a$) over
$\epsilon/a \in [0.002, 0.01]$.

## 10. Electromagnetic modes between ideal plates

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

## 11. Ideal-plate energy and pressure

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

## 12. Dimensions

Restoring units: $\omega$ has units 1/s, $\hbar\omega$ J, and $\Delta E \propto \hbar c/a$ (J), $F \propto \hbar c/a^2$
(N), $\Delta E/A \propto \hbar c/a^3$ (J/m²), $P \propto \hbar c/a^4$ (Pa). Numerically, $\hbar c = 3.1615\times10^{-26}$ J m, so at $a = 1\,\mu$m,
$P = -\pi^2\times3.1615\times10^{-26}/(240\times10^{-24})$ Pa $= -1.300\times10^{-3}$ Pa.
