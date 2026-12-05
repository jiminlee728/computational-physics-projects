# Practice questions and my solutions

While working on this I wrote down questions to make sure I actually understood each step. The questions come
first, then my answers.

## Questions

### Conceptual questions

1. The reference subtraction removes a term proportional to $a/\epsilon^2$. Why can a term proportional to $a$ never
   produce a force on a plate, once the space outside the plate is included?
2. Neumann walls have one more mode than Dirichlet walls (the $n = 0$ mode), yet the Casimir energy is the same.
   Why? Would the same be true for a massive field?
3. The mixed configuration repels. Using the mode-counting staircase, explain without calculation why moving the
   staircase half a step to the right changes the sign of the remainder.
4. The zeta-function method and the exponential cutoff agree. Give a property of the regulated energy
   $E(\epsilon)$ that guarantees this, and describe a situation where it could fail.
5. A sharp cutoff fails to converge. Does this mean a sharp cutoff is "wrong", or that the question it answers is
   different? What physical feature of a real metal makes smooth regulators more appropriate?
6. Why does float64 lose the Casimir energy at $\epsilon \approx 10^{-6}a$ in 1+1D, while the EM calculation
   already has comparable trouble at much larger $\epsilon$?
7. The measured Casimir force agrees with the ideal formula to within the corrections for real materials. Explain
   why this does not measure the energy density of the vacuum.

### Derivation exercises

1. Derive the mixed-boundary result $+\pi/(48a)$ from the exponentially regulated sum, using
   $\sum_{n\ge0}(n + \tfrac12)q^{n+1/2}$ written as a derivative of a geometric series.
2. Show that $\zeta(-1, \theta) = -B_2(\theta)/2$ reproduces all four 1+1D results, and that
   $\zeta(-1, \tfrac12) = -\tfrac12\zeta(-1)$.
3. For a massless scalar in 1+1D at temperature $T$, write the free energy as a sum over modes of
   $k_BT\ln(1 - e^{-\hbar\omega_n/k_BT})$ plus the zero-point part. Show that the thermal part is finite without a
   regulator and find its leading behaviour for $a \gg \hbar c/k_BT$.
4. Derive the TE and TM mode structure between ideal plates (derivation.md, Section 10). Show explicitly that the
   $n = 0$ TE mode vanishes.
5. Using the Abel-Plana formula, compute the EM energy per area without a regulator and confirm
   $\int_0^\infty t^3/(e^{2\pi t} - 1)\,dt = 1/240$.

### Computational exercises

1. Add a third smooth regulator, $g(u) = 1/(1 + u^2)^2$, to `casimir.regulator`. Does Richardson extrapolation in
   $\epsilon^2$ still work? Check the Euler-Maclaurin expansion: are all corrections even in $\epsilon$?
2. Replace the reference continuum by $E_{\rm ref}$ computed with a different regulator from the mode sum. Plot
   $\Delta E(\epsilon)$ and explain what you see.
3. Implement compensated (Kahan) summation in `mode_sum` and repeat the precision study. Does it help? Why not?
4. Compute the 1+1D Casimir energy for a massive field, $\omega_n = \sqrt{(n\pi/a)^2 + m^2}$, with the
   exponential regulator. How does $\Delta E$ behave for $ma \gg 1$? (The reference continuum must use the massive
   dispersion relation.)
5. In the interactive lab, set the arithmetic to float32 and find the smallest $\epsilon/a$ at which the
   Dirichlet result is still correct to 1%. Compare with the estimate $2^{-24}a/(2\pi\epsilon^2) = 0.01\pi/24$.


## Solutions

### Conceptual questions

**1.** Let the plate sit at $a$ inside a large box of length $L$. The inside region has length $a$ and the outside
region $L - a$. A term $\rho\cdot(\text{length})$ contributes $\rho a + \rho(L - a) = \rho L$ to the total energy,
independent of $a$, so its derivative, the force, vanishes. The reference subtraction does the same bookkeeping
without the outer box. In the force formula (derivation.md, (6.1)) it appears as the exterior pressure $E_{\rm ref}/a$.

**2.** The extra Neumann mode has $\omega = 0$ and carries zero-point energy $\tfrac12\hbar\cdot0 = 0$. The nonzero
frequencies of the two cases coincide. For a massive field the $n = 0$ Neumann mode has $\omega = m$ and contributes
$\tfrac12 m$, so the two cases differ. The difference is independent of $a$, however, and gives no force.

**3.** The Casimir energy is the remainder of $\sum F(n + \theta) - \int F$, and by Euler-Maclaurin the leading
remainder is $-B_2(\theta)F'(0)/2$. Shifting the staircase from $\theta = 0$ to $\theta = \tfrac12$ moves every step
half a unit to the right. This changes $B_2(\theta) = \theta^2 - \theta + \tfrac16$ from $+\tfrac16$ to
$-\tfrac1{12}$. Geometrically, the staircase now lies below the continuum line on average instead of above it, so
the sign changes.

**4.** The regulated energy must have the form $E(\epsilon) = (\text{pole terms in }\epsilon) + C + O(\epsilon)$, with
no $\epsilon^0\log\epsilon$ term and pole terms that are independent of the boundary data the force depends on.
Analytic continuation in $s$ then drops the poles and keeps $C$. It can fail when the heat-kernel expansion of the
problem has a coefficient that produces $\log\epsilon$. Examples are curved boundaries in odd dimensions or massive
fields in some geometries. There the zeta value depends on an arbitrary scale, and the finite part must be fixed by
a physical renormalization condition.

**5.** The sharp cutoff is a legitimate regulator for a different question: what is the energy of exactly the modes
below $\Lambda$? The answer depends on where the last mode falls relative to $\Lambda$, which is set by the cutoff,
not by the physics of the plates. A real metal does not stop reflecting at a sharp frequency. Its reflectivity falls
off smoothly around the plasma frequency, so a smooth regulator is the better model of the physical boundary.

**6.** The cancellation error is about $u\,E_{\rm ref}$. In 1+1D $E_{\rm ref} \propto \epsilon^{-2}$. Between plates
in 3+1D, $E_{\rm ref}/A = 3a/(\pi^2\epsilon^4)$, which grows twice as fast in the exponent, while the result
$\pi^2/(720a^3)$ is smaller. At $\epsilon = 0.003a$, $E_{\rm ref}/A \approx 10^{10}$, comparable to the 1+1D value at
$\epsilon \approx 4\times10^{-6}a$.

**7.** Only differences of energies between plate configurations enter the force. The $a/\epsilon^2$ (or
$a/\epsilon^4$) term, which is where an absolute vacuum energy density would appear, is subtracted because it does
not depend on the plate positions. The same force follows from the retarded van der Waals interaction between the
plates' charges, which vanishes as $\alpha \to 0$ (Jaffe 2005). The agreement with experiment therefore tests the
response of the plates to field fluctuations, not the value of the vacuum energy density.

### Derivation exercises

**1.** With $y = \epsilon\pi/a$, $\sum_{n\ge0}(n+\tfrac12)e^{-(n+1/2)y} = -\frac{d}{dy}\sum e^{-(n+1/2)y}
= -\frac{d}{dy}\frac{1}{2\sinh(y/2)} = \frac{\cosh(y/2)}{4\sinh^2(y/2)}$. Multiply by $\pi/(2a)$ and expand,
using $\cosh z/\sinh^2 z = 1/z^2 + 1/6 + O(z^2)$ with $z = y/2$:
$E = \frac{\pi}{8a}\left[\frac{4}{y^2} + \frac16 + O(y^2)\right] = \frac{a}{2\pi\epsilon^2} + \frac{\pi}{48a} + O(\epsilon^2)$.
The reference is $a/(2\pi\epsilon^2)$ as before, leaving $+\pi/(48a)$.

**2.** $B_2(\theta) = \theta^2 - \theta + \tfrac16$, so $\zeta(-1, 1) = -\tfrac1{12}$ and $\zeta(-1, \tfrac12) = +\tfrac1{24}$.
Then $\tfrac12 m c_0\,\zeta(-1, \theta)$ gives $-\pi/(24a)$ (Dirichlet, Neumann), $+\pi/(48a)$ (mixed), and
$\tfrac12\cdot2\cdot\tfrac{2\pi}{a}\cdot(-\tfrac1{12}) = -\pi/(6a)$ (periodic). Finally
$\zeta(-1, \tfrac12) = \tfrac1{24} = -\tfrac12\zeta(-1)$, which also follows from $\zeta(s, \tfrac12) = (2^s - 1)\zeta(s)$ at $s = -1$.

**3.** The thermal part $F_T = k_BT\sum_n\ln(1 - e^{-\hbar\omega_n/k_BT})$ converges because the terms decay
exponentially; no regulator is needed. For $a \gg \hbar c/k_BT$ the sum is close to its integral,
$-(a/\pi)(k_BT)^2\pi^2/(6\hbar c)$, which is extensive and is removed by the reference. A 30-digit evaluation (units
$\hbar = c = k_B = T = 1$, Dirichlet) gives for the remainder

| $a$ | 2 | 10 | 40 |
|---|---|---|---|
| $F_T - F_{T,\rm ref}$ | 0.75860 | 1.51096 | 2.19429 |
| $\tfrac12\ln(2a) + \pi/(24a)$ | 0.75860 | 1.51096 | 2.19429 |

So $F_T - F_{T,\rm ref} = \tfrac{k_BT}{2}\ln(2ak_BT/\hbar c) + \pi\hbar c/(24a)$ up to exponentially small terms. The
second term cancels the zero-point Casimir energy exactly. At high temperature the total is
$\tfrac{k_BT}{2}\ln(2ak_BT/\hbar c)$ and the force is $-k_BT/(2a)$, independent of $\hbar$. This is the classical
(equipartition) limit.

**4.** With $\mathbf E \propto e^{i\mathbf k_\parallel\cdot\mathbf x - i\omega t}$ and $\nabla\cdot\mathbf E = 0$, take
the TE polarization $\mathbf E = \hat{\mathbf e}\,f(z)$ with $\hat{\mathbf e}\perp\mathbf k_\parallel$ in the plane
and $E_z = 0$. $\mathbf E_\parallel = 0$ at $z = 0, a$ requires $f = \sin(n\pi z/a)$, $n \ge 1$. For $n = 0$, $f = 0$:
no mode. TM: $E_z = \cos(n\pi z/a)$ and $\mathbf E_\parallel \propto \partial_z E_z \propto \sin(n\pi z/a)$, which
vanishes on the plates for all $n \ge 0$. The $n = 0$ TM mode has uniform $E_z$ and $\mathbf E_\parallel = 0$.

**5.** With $F(x) = (1/2\pi)\int_{\pi x/a}^\Lambda\omega^2d\omega = (\Lambda^3 - (\pi x/a)^3)/(6\pi)$,
$F(it) - F(-it) = -(\pi/a)^3[(it)^3 - (-it)^3]/(6\pi) = 2i(\pi/a)^3t^3/(6\pi)$. Then
$i\int_0^\infty[F(it) - F(-it)]/(e^{2\pi t} - 1)dt = -\frac{\pi^2}{3a^3}\int_0^\infty\frac{t^3dt}{e^{2\pi t} - 1}$.
With $\int_0^\infty t^3/(e^{2\pi t}-1)dt = \Gamma(4)\zeta(4)/(2\pi)^4 = 6\cdot(\pi^4/90)/(16\pi^4) = 1/240$, this is
$-\pi^2/(720a^3)$. The $\tfrac12F(0)$ term of Abel-Plana cancels against the half weight of the $n = 0$ mode.
`validation/check_independent.py` evaluates the same integral by quadrature.

### Computational exercises

**1.** $g(u) = (1 + u^2)^{-2}$ is even in $u$, so $F(x) = \tfrac12 m c_0 x\,g(\epsilon c_0 x)$ is odd in $x$ and all
its even derivatives at 0 vanish. The Euler-Maclaurin corrections are again even in $\epsilon$, and Richardson in
$\epsilon^2$ works. The continuum integral $J_g = \tfrac12\int_0^\infty u(1+u^2)^{-2}du = \tfrac14$ is finite. A
regulator decaying only like $u^{-2}$, for example $(1+u^2)^{-1}$, would make $J_g$ diverge logarithmically.

**2.** With $E_{\rm ref}$ from a different regulator the $1/\epsilon^2$ terms have different coefficients ($J_g =
\tfrac12$ vs $\tfrac14$), so $\Delta E \approx (J_{g_1} - J_{g_2})a/(\pi\epsilon^2)$ diverges.

**3.** Kahan summation reduces the summation error from about $\sqrt n\,u\,E$ to about $u\,E$. The dominant error is
already $u\,E_{\rm ref}$, from rounding $E$ itself before the subtraction, so the improvement is at most a small
factor. The only remedies are more digits or an analytic treatment of the leading term.

**4.** The reference must be $(a/\pi)\int_0^\infty dk\,\tfrac12\sqrt{k^2 + m^2}\,g(\epsilon\sqrt{k^2+m^2})$. The finite
remainder is exponentially suppressed for $ma \gg 1$, falling roughly as $e^{-2ma}$. A gapped field has a finite
correlation length $1/m$, and the walls only feel each other within it.

**5.** $2^{-24}a/(2\pi\epsilon^2) = 0.01\pi/24$ gives $\epsilon \approx 2.7\times10^{-3}a$. In the recorded data the
float32 error is $5.3\times10^{-4}$ (0.4%) at $\epsilon = 4.5\times10^{-3}a$ and $2.0\times10^{-3}$ (1.5%) at
$1.9\times10^{-3}a$, consistent with this estimate. The browser computes with Math.fround at every operation and
gives similar numbers.
