---
title: "Orbits and light around a Schwarzschild black hole"
subtitle: "Project write-up"
date: "2026-11-29"
---


# Theory: geodesics and light bending in Schwarzschild spacetime

## The Schwarzschild metric

Outside a spherically symmetric, non-rotating, uncharged mass $M$, the vacuum Einstein equations have the unique
solution (Birkhoff's theorem)

$$ds^2 = -\left(1 - \frac{2M}{r}\right)dt^2 + \left(1 - \frac{2M}{r}\right)^{-1}dr^2 + r^2(d\theta^2 + \sin^2\theta\,d\phi^2)$$

in units $G = c = 1$ (Carroll 2019, Chapter 5). Lengths and times are measured in units of $M$; restoring units,
$M \to GM/c^2$ for lengths ($1476.6$ m for the Sun) and $GM/c^3$ for times. The coordinate $r$ is the areal radius:
a sphere of constant $r$ and $t$ has area $4\pi r^2$. The coordinate $t$ is the proper time of a static observer at
infinity.

Two radii are special. At $r = 2M$ (the Schwarzschild radius) $g_{tt}$ vanishes and $g_{rr}$ diverges, but this is a
property of the coordinates, not of the geometry: curvature invariants such as the Kretschmann scalar
$R_{abcd}R^{abcd} = 48M^2/r^6$ are finite there. At $r = 0$ the curvature diverges; this is a true singularity.

## Geodesics and conserved quantities

Free particles follow timelike geodesics, $\frac{d^2x^a}{d\tau^2} + \Gamma^a_{bc}\frac{dx^b}{d\tau}\frac{dx^c}{d\tau} = 0$,
parametrized by proper time; light follows null geodesics with an affine parameter. Spherical symmetry confines
every geodesic to a plane through the centre, which can be taken as the equator $\theta = \pi/2$.

The metric does not depend on $t$ or $\phi$. The corresponding Killing vectors give two conserved quantities per
unit mass along every geodesic,

$$E = \left(1 - \frac{2M}{r}\right)\frac{dt}{d\tau}, \qquad L = r^2\frac{d\phi}{d\tau}.$$

$E$ is the energy per unit rest mass measured at infinity; $L$ is the angular momentum per unit mass. With the
normalization $g_{ab}u^au^b = -1$ (timelike) or $0$ (null), the radial motion decouples:

$$\left(\frac{dr}{d\tau}\right)^2 + V(r) = E^2, \qquad V(r) = \left(1 - \frac{2M}{r}\right)\left(1 + \frac{L^2}{r^2}\right) \quad\text{(timelike)},$$

$$\frac{1}{L^2}\left(\frac{dr}{d\lambda}\right)^2 + W(r) = \frac{1}{b^2}, \qquad W(r) = \frac{1}{r^2}\left(1 - \frac{2M}{r}\right) \quad\text{(null)},$$

where $b = L/E$ is the impact parameter of a light ray. Compared with Newtonian gravity, $V$ contains the additional
attractive term $-2ML^2/r^3$, which dominates at small $r$. This term is responsible for every qualitatively new
effect below.

## Circular orbits, ISCO and the photon sphere

Circular orbits sit at extrema of $V$. Solving $V'(r) = 0$ gives $Mr^2 - L^2r + 3ML^2 = 0$. Real solutions exist only
for $L^2 \geq 12M^2$; at $L = 2\sqrt3M$ the minimum and the maximum merge at $r = 6M$. This is the innermost stable
circular orbit (ISCO). Circular orbits exist for all $r > 3M$, but those with $3M < r < 6M$ sit at maxima of $V$ and
are unstable. A particle on the ISCO has $E = \sqrt{8/9}$: matter spiralling in through a sequence of circular orbits
radiates $1 - \sqrt{8/9} \approx 5.7\%$ of its rest mass before plunging.

Small radial perturbations of a circular orbit oscillate at the epicyclic frequency (per unit proper time)

$$\omega_r^2 = \frac{M(r - 6M)}{r^3(r - 3M)},$$

which vanishes at the ISCO and becomes imaginary inside it: perturbations then grow as $e^{\lambda\tau}$ with
$\lambda^2 = -\omega_r^2$.

For light, $W(r)$ has a single maximum at $r = 3M$, the photon sphere, where light can orbit on unstable circles.
The height of the maximum, $W(3M) = 1/(27M^2)$, defines the critical impact parameter $b_c = 3\sqrt3M \approx 5.196M$. Rays
with $b < b_c$ are captured; rays with $b > b_c$ reach a closest approach $r_0 > 3M$ and escape.

The marginally bound circular orbit, the unstable circular orbit with $E = 1$, lies at $r = 4M$ with $L = 4M$.

## Periapsis precession

For a bound orbit oscillating between $r_p$ and $r_a$, the angle swept between successive periapses exceeds $2\pi$.
In Newtonian gravity the orbit is a closed ellipse; in Schwarzschild spacetime the extra $-2ML^2/r^3$ term makes the
radial oscillation slower than the angular motion. To leading order in $M/p$, with $p = 2r_pr_a/(r_p + r_a)$ the
semi-latus rectum, the advance per orbit is

$$\Delta\phi \simeq \frac{6\pi M}{p}.$$

For Mercury this gives 43 arcseconds per century, the residual that Newtonian perturbation theory could not explain
before 1915 (Will 2014). The project computes $\Delta\phi$ exactly as a complete elliptic integral (derivation.md,
Section 5) and compares it with direct orbit integration and with the leading-order formula, whose relative error
is of order $M/p$.

## Light deflection

A ray with impact parameter $b > b_c$ coming from infinity is bent by the total angle

$$\alpha(b) = 2\int_0^{u_0}\frac{du}{\sqrt{1/b^2 - u^2 + 2Mu^3}} - \pi, \qquad u = 1/r,$$

where $u_0 = 1/r_0$ is the inverse closest approach (Darwin 1959). For $b \gg M$,

$$\alpha = \frac{4M}{b} + \frac{15\pi}{4}\frac{M^2}{b^2} + \frac{128}{3}\frac{M^3}{b^3} + \dots$$

The leading term is twice the value $2M/b$ obtained by treating light as a Newtonian particle moving at speed $c$.
At the solar limb it gives 1.75 arcseconds, confirmed by the 1919 eclipse expedition (Dyson, Eddington and Davidson
1920) and, much more precisely, by radio interferometry (Will 2014).

As $b \to b_c$ the ray spends more and more time near the photon sphere and the deflection diverges logarithmically
(Bozza 2002):

$$\alpha \simeq -\ln\left(\frac{b}{b_c} - 1\right) + \bar b, \qquad \bar b = \ln[216(7 - 4\sqrt3)] - \pi \approx -0.4002.$$

Rays with $\alpha$ close to $2\pi n$ wind $n$ times around the black hole before escaping.

## Gravitational lensing by a point mass

When an observer, the lens and a background source are almost aligned, light reaches the observer along two paths,
one on each side of the lens. In the weak-field, small-angle limit the lens equation

$$\beta = \theta - \frac{\theta_E^2}{\theta}, \qquad \theta_E = \sqrt{\frac{4MD_{LS}}{D_LD_S}},$$

relates the source position $\beta$ to the image positions $\theta$ (Einstein 1936). A source exactly behind the lens
appears as a ring of angular radius $\theta_E$, the Einstein ring. Exact ray tracing in the Schwarzschild metric adds
two effects: the weak-field images shift at relative order $M/b$, and further images appear from rays that circle
the black hole once, twice, and so on (relativistic rings, Virbhadra and Ellis 2000), all crowding towards the
angular size of the photon sphere.

## Radial infall and the horizon

A particle released from rest at $r_0$ reaches $r = 2M$ after a finite proper time and $r = 0$ after
$\tau = \pi\sqrt{r_0^3/(8M)}$. The coordinate time $t$, however, diverges logarithmically as $r \to 2M$: a static
observer far away never sees the particle cross. Both statements are correct; they refer to different clocks.
Ingoing Eddington-Finkelstein coordinates, $v = t + r + 2M\ln|r/2M - 1|$ (Finkelstein 1958), are regular at
$r = 2M$, and in them the infall continues smoothly through the horizon to $r = 0$, where the curvature diverges.

## What I wanted to find out

1. Where are circular orbits possible, which are stable, and what are the ISCO, photon sphere, marginally bound
   orbit and critical impact parameter?
2. Do perturbed circular orbits oscillate or grow at the predicted rates?
3. How large is the periapsis advance, how accurate is $6\pi M/p$, and does the calculation reproduce Mercury?
4. How does the deflection angle depend on $b$ from the weak to the strong field, and where is light captured?
5. What does a point-mass lens do to a background image, and how accurate is the weak-field lens equation?
6. What happens at $r = 2M$ for a falling particle in different coordinates?
7. Do the integrators converge at their design order and conserve the invariants?


# Derivations

$G = c = 1$, $f(r) = 1 - 2M/r$, equatorial plane $\theta = \pi/2$, $u = 1/r$. Dots denote derivatives with respect to
proper time $\tau$ (timelike) or an affine parameter $\lambda$ (null).

## Christoffel symbols

For $g = \mathrm{diag}(-f, 1/f, r^2, r^2\sin^2\theta)$ and $\Gamma^a_{bc} = \frac12g^{ad}(\partial_bg_{dc} + \partial_cg_{db} -
\partial_dg_{bc})$, the only metric components depending on $r$ are $g_{tt} = -f$, $g_{rr} = 1/f$, $g_{\phi\phi} = r^2$
(at $\theta = \pi/2$), with $f' = 2M/r^2$. The nonzero symbols needed in the equatorial plane are

$$\Gamma^t_{tr} = \frac{f'}{2f} = \frac{M}{r^2f}, \quad \Gamma^r_{tt} = \frac{ff'}{2} = \frac{Mf}{r^2}, \quad
\Gamma^r_{rr} = -\frac{f'}{2f} = -\frac{M}{r^2f}, \quad \Gamma^r_{\phi\phi} = -rf, \quad \Gamma^\phi_{r\phi} = \frac1r.$$

($\Gamma^\theta_{\phi\phi}$ and $\Gamma^\phi_{\theta\phi}$ also exist, but they multiply $\dot\theta$ or vanish at
$\theta = \pi/2$, so $\theta = \pi/2$, $\dot\theta = 0$ is a consistent solution.) The geodesic equations are

$$\ddot t = -\frac{2M}{r^2f}\dot t\dot r, \qquad \ddot r = -\frac{Mf}{r^2}\dot t^2 + \frac{M}{r^2f}\dot r^2 + rf\dot\phi^2,
\qquad \ddot\phi = -\frac2r\dot r\dot\phi.$$

These are integrated in `geodesics.geodesic_rhs` with $\Gamma^r_{\phi\phi} = -(r - 2M)$. `tests/test_geodesics.py`
checks every symbol against finite differences of the metric functions.

## Conserved quantities and effective potentials

The $t$ and $\phi$ equations are total derivatives:
$\frac{d}{d\tau}(f\dot t) = f'\dot r\dot t + f\ddot t = \frac{2M}{r^2}\dot r\dot t - \frac{2M}{r^2}\dot t\dot r = 0$ and
$\frac{d}{d\tau}(r^2\dot\phi) = 2r\dot r\dot\phi + r^2\ddot\phi = 0$. Hence

$$E = f\dot t, \qquad L = r^2\dot\phi$$

are constant. Inserting them into $g_{ab}\dot x^a\dot x^b = -\kappa$ ($\kappa = 1$ timelike, $0$ null):

$$-\frac{E^2}{f} + \frac{\dot r^2}{f} + \frac{L^2}{r^2} = -\kappa \quad\Longrightarrow\quad \dot r^2 = E^2 - f\left(\kappa + \frac{L^2}{r^2}\right).$$

For $\kappa = 1$ this is $\dot r^2 + V = E^2$ with $V = f(1 + L^2/r^2)$. For $\kappa = 0$, dividing by $L^2$ gives
$\dot r^2/L^2 + W = 1/b^2$ with $W = f/r^2$ and $b = L/E$.

**Orbit equation.** With $u = 1/r$ and $dr/d\tau = -L\,du/d\phi$,

$$\left(\frac{du}{d\phi}\right)^2 = \frac{E^2 - \kappa}{L^2} + \frac{2M\kappa}{L^2}u - u^2 + 2Mu^3,$$

and differentiating, $u'' + u = M\kappa/L^2 + 3Mu^2$. The Newtonian orbit equation lacks the $3Mu^2$ term.

## Circular orbits and special radii

$V'(r) = \frac{2M}{r^2}\left(1 + \frac{L^2}{r^2}\right) - \frac{2L^2}{r^3}f = \frac{2}{r^4}(Mr^2 - L^2r + 3ML^2)$. The roots
$r_\pm = \frac{L^2 \pm \sqrt{L^4 - 12M^2L^2}}{2M}$ exist for $L^2 \geq 12M^2$. They merge at $L = 2\sqrt3M$, $r = 6M$
(ISCO). Solving $V' = 0$ for $L^2$ and inserting into $E^2 = V$ gives, for a circular orbit of radius $r$,

$$L^2 = \frac{Mr^2}{r - 3M}, \qquad E = \frac{1 - 2M/r}{\sqrt{1 - 3M/r}},$$

real only for $r > 3M$. At $r = 6M$: $E = \sqrt{8/9}$, $L = 2\sqrt3M$. $E = 1$ requires
$(1 - 2M/r)^2 = 1 - 3M/r$, i.e. $r(r - 4M) = 0$: the marginally bound orbit is at $r = 4M$, with
$L^2 = M(4M)^2/(4M - 3M) = 16M^2$, so $L = 4M$. Also, $\dot\phi/\dot t = L f/(r^2E) = \sqrt{M/r^3}$: Kepler's third law holds exactly in coordinate time.

For light, $W'(r) = -\frac{2}{r^3} + \frac{6M}{r^4} = 0$ gives $r = 3M$, and $W(3M) = \frac{1}{9M^2}\cdot\frac13 = \frac{1}{27M^2}$,
so $b_c = 3\sqrt3M$.

E1 locates the ISCO without these formulas: it bisects on the smallest $L$ for which $V(r)$, tabulated on a fine
grid, has a local minimum, and then minimizes $|V'|$ at that $L$. Because $V' \propto (r - 6M)^2$ at the merging point,
the position is determined only to roughly the square root of the precision of $V'$. The check on $r_\text{ISCO}$
uses $10^{-3}M$, the check on $L_\text{ISCO}$ uses $10^{-8}$.

## Epicyclic frequency

Write $\dot r^2 = E^2 - V(r)$ and differentiate: $\ddot r = -V'(r)/2$. For $r = r_0 + \delta$ with $V'(r_0) = 0$ at
fixed $L$, $\ddot\delta = -\frac12V''(r_0)\delta$, so $\omega_r^2 = V''(r_0)/2$. Differentiating
$V' = \frac{2}{r^4}(Mr^2 - L^2r + 3ML^2)$ and using $Mr_0^2 - L^2r_0 + 3ML^2 = 0$,

$$\frac{V''(r_0)}{2} = \frac{1}{r_0^4}(2Mr_0 - L^2) = \frac{1}{r_0^4}\left(2Mr_0 - \frac{Mr_0^2}{r_0 - 3M}\right) =
\frac{M(r_0 - 6M)}{r_0^3(r_0 - 3M)}.$$

E2 measures $\omega_r$ from zero crossings of $r(\tau) - \langle r\rangle$ (linearly interpolated), and the growth
rate $\sqrt{-\omega_r^2}$ from a fit of $\ln|r - r_0|$ between $3\times10^{-6}r_0$ and $0.05r_0$.

## Periapsis precession

For a bound orbit ($\kappa = 1$), $(du/d\phi)^2 = 2M(u - u_a)(u - u_p)(u - u_3)$ is a cubic in $u$ with leading
coefficient $2M$ and roots $u_a = 1/r_a < u_p = 1/r_p < u_3$. Comparing the $u^2$ coefficients,
$-2M(u_a + u_p + u_3) = -1$, so

$$u_3 = \frac{1}{2M} - u_a - u_p.$$

(Comparing the $u$ coefficients gives $u_au_p + u_au_3 + u_pu_3 = 1/L^2$; the validation script uses this.) Between
the turning points the cubic is $2M(u - u_a)(u_p - u)(u_3 - u) > 0$. The angle from apoapsis to periapsis is

$$\Phi = \int_{u_a}^{u_p}\frac{du}{\sqrt{2M(u - u_a)(u_p - u)(u_3 - u)}}.$$

Substitute $u = u_a + (u_p - u_a)\sin^2\chi$: $du = 2(u_p - u_a)\sin\chi\cos\chi\,d\chi$ and
$(u - u_a)(u_p - u) = (u_p - u_a)^2\sin^2\chi\cos^2\chi$, so

$$\Phi = \int_0^{\pi/2}\frac{2\,d\chi}{\sqrt{2M(u_3 - u_a - (u_p - u_a)\sin^2\chi)}} = \frac{2}{\sqrt{2M(u_3 - u_a)}}K(k),
\qquad k^2 = \frac{u_p - u_a}{u_3 - u_a},$$

with $K(k) = \int_0^{\pi/2}(1 - k^2\sin^2\chi)^{-1/2}d\chi$ the complete elliptic integral of the first kind (evaluated by
`scipy.special.ellipk`, whose argument is $m = k^2$). The periapsis advance per radial period is

$$\Delta\phi = 2\Phi - 2\pi = \frac{4K(k)}{\sqrt{2M(u_3 - u_a)}} - 2\pi.$$

**Weak-field limit.** For $Mu \ll 1$: $u_3 \approx 1/(2M)$, $2M(u_3 - u_a) = 1 - 2M(2u_a + u_p)$ and $k^2 \approx 2M(u_p - u_a)$.
With $K \approx \frac\pi2(1 + k^2/4)$,
$\Delta\phi \approx 2\pi\left[(1 + \frac{k^2}{4})(1 + M(2u_a + u_p)) - 1\right] \approx 2\pi\cdot\frac{3M}{2}(u_a + u_p) =
\frac{6\pi M}{p}$, using $u_a + u_p = 2/p$. The next term is of relative order $M/p$; E3 finds the relative correction
$\approx 4.6M/p$ for $e = 0.5$.

**Mercury.** With $GM_\odot/c^2 = 1476.625$ m, $a = 5.79091\times10^{10}$ m, $e = 0.20563$ and a period of 87.9691 days, the
closed form gives $5.0187\times10^{-7}$ rad per orbit, i.e. $42.98''$ per Julian century.

## Light deflection

For $\kappa = 0$: $(du/d\phi)^2 = 1/b^2 - u^2 + 2Mu^3 = 2M(u - u_1)(u - u_0)(u - u_2)$. For $b > b_c$ the three roots are
real with $u_1 < 0 < u_0 < u_2$ ($u_1 + u_0 + u_2 = 1/(2M)$ and $u_1u_0u_2 = -1/(2Mb^2) < 0$). The ray comes in from
$u = 0$ to the turning point $u_0 = 1/r_0$ and goes out again, so

$$\alpha = 2\int_0^{u_0}\frac{du}{\sqrt{2M(u - u_1)(u_0 - u)(u_2 - u)}} - \pi.$$

The incomplete integral reduces to Legendre's normal form (a standard reduction; the formula below was checked
against adaptive quadrature for 200 random root configurations, maximum relative difference $3\times10^{-9}$, limited by
the quadrature near the endpoint singularity):

$$\int_x^{u_0}\frac{du}{\sqrt{(u - u_1)(u_0 - u)(u_2 - u)}} = \frac{2}{\sqrt{u_2 - u_1}}F(\varphi, k), \quad
k^2 = \frac{u_0 - u_1}{u_2 - u_1}, \quad \sin^2\varphi = \frac{(u_2 - u_1)(u_0 - x)}{(u_0 - u_1)(u_2 - x)}.$$

`geodesics.phi_integral(b, M, x)` evaluates this with `scipy.special.ellipkinc`. For a ray between two finite radii
(lensing) the two legs use $x = 1/r_o$ and $x = 1/r_s$.

**Weak field.** The turning point satisfies $1/b^2 = u_0^2 - 2Mu_0^3$, so the radicand is
$u_0^2 - u^2 - 2M(u_0^3 - u^3) = (u_0^2 - u^2)\left[1 - 2M\frac{u_0^2 + u_0u + u^2}{u_0 + u}\right]$. With $u = u_0\sin\psi$,
$du/\sqrt{u_0^2 - u^2} = d\psi$, and to first order in $M$

$$\int_0^{u_0}\frac{du}{\sqrt{\dots}} = \int_0^{\pi/2}\left[1 + Mu_0\frac{1 + \sin\psi + \sin^2\psi}{1 + \sin\psi}\right]d\psi
= \frac\pi2 + Mu_0\int_0^{\pi/2}\left[\sin\psi + \frac{1}{1 + \sin\psi}\right]d\psi = \frac\pi2 + 2Mu_0,$$

using $\int_0^{\pi/2}\sin\psi\,d\psi = 1$ and $\int_0^{\pi/2}d\psi/(1 + \sin\psi) = [\tan\psi - \sec\psi]_0^{\pi/2} = 1$. Hence
$\alpha = 4Mu_0 = 4M/b + O(M^2/b^2)$. The next two terms, $\frac{15\pi}{4}\frac{M^2}{b^2} + \frac{128}{3}\frac{M^3}{b^3}$, follow from
the same expansion carried further. E4 tests the series only through the measured remainder: after subtracting the
first two terms, $\alpha b/(4M) - 1 - \frac{15\pi}{16}\frac{M}{b}$ must be below $20(M/b)^2$, which exceeds the expected
$\frac{32}{3}(M/b)^2$ by a margin chosen in advance.

## Strong-field limit

As $b \to b_c$, $u_0$ and $u_2$ approach the double root $1/(3M)$ and $u_1 \to 1/(2M) - 2/(3M) = -1/(6M)$, so
$2M(u_2 - u_1) \to 1$ and the prefactor $2/\sqrt{2M(u_2 - u_1)} \to 2$. The modulus satisfies
$1 - k^2 = (u_2 - u_0)/(u_2 - u_1)$, and the splitting of a double root of a cubic under a perturbation of size
$\delta(1/b^2) \propto b - b_c$ is proportional to $\sqrt{b - b_c}$. With $F(\varphi, k) \approx \frac12\ln\frac{16}{1 - k^2} +
O(1)$ as $k \to 1$ (and $\varphi \to \pi/2$),

$$\alpha \approx 2\cdot2\cdot\frac12\ln\frac{1}{1 - k^2} + \text{const} = -2\ln\sqrt{b - b_c} + \text{const} = -\ln\left(\frac{b}{b_c} - 1\right) + \bar b.$$

The coefficient $-1$ follows from this argument. The constant $\bar b = \ln[216(7 - 4\sqrt3)] - \pi$ is taken from Bozza
(2002); E5 fits both from exact values at $b/b_c - 1 \in [10^{-6}, 10^{-4}]$.

## Lensing geometry

**Angle seen by an observer.** A static observer at $r_o$ uses the orthonormal frame
$e_{\hat t} = f^{-1/2}\partial_t$, $e_{\hat r} = f^{1/2}\partial_r$, $e_{\hat\phi} = r^{-1}\partial_\phi$. A photon with $E$, $L$ has
$p^{\hat t} = E/\sqrt f$ and $p^{\hat\phi} = L/r$, so the angle between the ray and the radial direction is

$$\sin\theta = \frac{p^{\hat\phi}}{p^{\hat t}} = \frac{b\sqrt{f(r_o)}}{r_o}.$$

**Exact image condition.** With the observer at $\phi = 0$ and the optical axis pointing through the lens, a ray with
impact parameter $b$ reaches the source sphere $r = r_s$ after sweeping
$\Phi(b) = I(b, 1/r_o) + I(b, 1/r_s)$, where $I$ is the one-leg integral of Section 6. The landing point lies at angle
$\beta = \pi - \Phi(b)$ from the axis behind the lens, measured at the lens. An Einstein ring requires $\beta = 0$:
$\Phi = \pi$, or $\Phi = 3\pi, 5\pi, \dots$ for rays that first circle the lens (relativistic rings). A point source at
$\beta_c$ produces images where $\beta(\theta) = \pm\beta_c$.

**Weak-field limit.** For small angles, $\Phi(b) \approx \pi - b/r_o - b/r_s + 4M/b$, and with $b \approx r_o\theta$ the
condition $\beta = 0$ gives $\theta^2 = 4M(r_s)/(r_o(r_o + r_s))$: the Einstein angle with $D_L = r_o$, $D_{LS} = r_s$,
$D_S = r_o + r_s$. The source angle seen from the observer is $\beta_\text{obs} = \beta\,r_s/(r_o + r_s)$, which gives the lens
equation of theory.md, Section 6. Including the $\frac{15\pi}{4}M^2/b^2$ term raises the ring angle by the factor
$1 + \frac{15\pi}{32}M/b_E$ to first order; E6 tests the measured ratio against a bound of $3M/b_E$, fixed in advance.

**Image rendering.** For every pixel, $\theta = |\boldsymbol\theta|$ gives $b = r_o\sin\theta/\sqrt{f(r_o)}$ and $\beta(\theta)$; the
azimuth is preserved. Pixels with $b < b_c$ are captured (black). $\beta$ is tabulated on 4000 radii and interpolated.

## Radial infall

With $L = 0$ and release from rest at $r_0$, $E^2 = f(r_0)$ and $\dot r^2 = 2M/r - 2M/r_0$. The parametrization
$r = \frac{r_0}{2}(1 + \cos\eta)$ gives $\dot r = -\frac{r_0}{2}\sin\eta\,\dot\eta$ and
$2M/r - 2M/r_0 = \frac{2M}{r_0}\frac{1 - \cos\eta}{1 + \cos\eta}$; solving for $\dot\eta$ and integrating,

$$\tau(\eta) = \sqrt{\frac{r_0^3}{8M}}(\eta + \sin\eta),$$

which reaches $r = 0$ at $\eta = \pi$, $\tau = \pi\sqrt{r_0^3/(8M)}$: the Newtonian free-fall cycloid, exact here in
proper time. In Schwarzschild coordinates $dt/d\tau = E/f$ diverges as $f \to 0$. Near $r = 2M$,
$dt/dr = -E/(f\sqrt{E^2 - f}) \approx -2M/(r - 2M)$, so $t \approx -2M\ln(r - 2M) + \text{const}$.

**Eddington-Finkelstein.** Define $v = t + r_*$ with $dr_*/dr = 1/f$. Along the infall,

$$\frac{dv}{d\tau} = \frac{E}{f} + \frac{\dot r}{f} = \frac{E - \sqrt{E^2 - f}}{f} = \frac{E^2 - (E^2 - f)}{f(E + \sqrt{E^2 - f})} =
\frac{1}{E + \sqrt{E^2 - f}} = \frac{1}{E - \dot r},$$

which is regular at $f = 0$ (and inside, where $E - \dot r > 0$). The radial equation $\ddot r = -M/r^2$ (from
$\dot r^2 = E^2 - f$, differentiated) holds in any coordinates because $r$ is defined geometrically. E7 integrates
$(v, r, \dot r)$ through the horizon to $r \approx 0.18M$ and compares $\tau(r)$ with the cycloid.

## Numerical integration

Trajectories use `scipy`'s Dormand-Prince 5(4) pair (RK45) with $\text{rtol} = \text{atol} = 10^{-12}$, dense output for
sampling, and root finding on event functions for turning points, periapsis passages ($\dot r = 0$ with
$\ddot r > 0$), returns to the starting radius, and capture ($r = 2.0001M$). My independent reference integration uses a different
scheme (DOP853), so the comparison is not between identical computations. E8 checks the classical RK4 method at fixed
step (expected order 4, error measured against a DOP853 solution at $\text{rtol} = 10^{-13}$), the error of RK45 against
its tolerance, and the drift of $g(u, u)$, $E$ and $L$ over 20 radial periods. $E$ and $L$ are not built into the
integrated equations, so their conservation is a real test of accuracy.


# Schwarzschild project: what I did and what I found

Working notes for the project, written after the final run. The numbers come from `results/`, written by
`src/run_all.py` (the whole run takes about 30 seconds). Units are $G = c = M = 1$, so lengths are in $GM/c^2$ and times in
$GM/c^3$. For the Sun I used $GM_\odot/c^2 = 1476.625$ m and the IAU nominal radius $6.957\times10^8$ m, and for Mercury the
JPL mean orbital elements.

## How I set things up

I integrate the geodesic equation directly in Christoffel form (derivation.md, Section 1) with RK45 at
$\text{rtol} = \text{atol} = 10^{-12}$, using event functions to find periapses, returns to the starting radius and capture.
I deliberately didn't build the conserved quantities $E$, $L$ and $g(u, u) = -1$ into the equations, so I can use them
to see how accurate the integration is. For comparison I evaluated the exact precession and deflection angles from
elliptic integrals (derivation.md, Sections 5 and 6) with `scipy.special.ellipk` and `ellipkinc`. The special radii
(ISCO, photon sphere, marginally bound orbit) I found with numerical searches on the effective potentials instead of
plugging in their formulas, so that they are a test and not an input. For lensing I computed the exact sweep angle of
rays between observer and source (both at $10^4M$) and also rendered a 401 by 401 image of a background pattern. For
infall I used Schwarzschild coordinates down to $r = 2M(1 + 10^{-6})$ and ingoing Eddington-Finkelstein coordinates
through the horizon. All parameters are in `configs/default.json`.

Some things I changed after a dry run. My first version used DOP853 at the same tolerance as the reference I was
cross-checking against, and they agreed bit for bit, which doesn't really test anything, so I switched to RK45. The
epicyclic frequency first came out exact to the last digit, which was suspicious; it turned out half-periods were
landing exactly on output grid points, so now I interpolate zero crossings. The Eddington-Finkelstein infall started at
a turning point of a first-order equation and lagged by $3\times10^{-4}$ in $\tau$, so I switched to the second-order form
(derivation.md, Section 9). My RK4 errors were hitting the $10^{-12}$ floor of the reference, so I used larger steps.
And for the ISCO radius I set the threshold to $10^{-3}M$ (angular momentum $10^{-8}$) from the argument in derivation.md,
Section 3 that locating an inflection point only gets about the square root of the precision of $V'$.

## Special radii and stability

The searches give $L_\text{ISCO} = 3.4641016155$ (exact $2\sqrt3 = 3.4641016151$), $r_\text{ISCO} = 5.99992$, binding energy
$1 - E = 0.0572$ ($E = \sqrt{8/9}$), photon sphere at 2.9999999996, $b_c = 5.196152422707$ ($3\sqrt3$), and the marginally
bound orbit at $r = 4$, $L = 4$ to ten digits. The ISCO radius is the least precise ($8\times10^{-5}$), which is expected
because $|V'| \propto (r - 6M)^2$ there, so finding its zero is badly conditioned. Below $L = 2\sqrt3M$ the potential has no
minimum at all and there are no stable circular orbits.

![effective potentials](figures/effective_potentials.png)

To check stability I kicked circular orbits a little in the radial direction. Outside $6M$ they oscillate, at
measured frequencies 0.0269974, 0.0239044 and 0.0101459 for $r = 7, 10, 20$, against the predicted
$\sqrt{M(r - 6M)/(r^3(r - 3M))}$ = 0.0269975, 0.0239046, 0.0101460, so within $10^{-6}$ to $10^{-5}$ relative. I didn't separate
the sources of that small difference (finite amplitude, estimating the mean radius, interpolating zero crossings).
Inside $6M$ a displacement of $10^{-7}r$ grows exponentially. At $r = 4.5$, 5 and 5.5 the fitted growth rates are 0.104582,
0.063125 and 0.034577 against predicted 0.104757, 0.063246 and 0.034671, about 0.2% low, probably because my fit window
(up to 5% of $r$) is already a bit nonlinear. I didn't test that separately.

![orbit stability](figures/orbit_stability.png)

## Precession

I integrated eight bound orbits from periapsis/apoapsis $(6.5, 8)M$ out to $(1000, 3000)M$. For all of them the angle
between successive periapses agrees with the elliptic-integral formula to $10^{-10}$ rad, and the independent script gets
the same thing two more ways (Gauss-Chebyshev quadrature, $2\times10^{-15}$, and integrating the Binet equation in $\phi$,
$2\times10^{-12}$).

![relativistic orbit vs Newtonian ellipse](figures/precessing_orbit.png)

Far away, $6\pi M/p$ works well: at $(1000, 3000)M$ the exact advance is 0.012605 rad against 0.012566. For the $e = 0.5$
orbits the relative correction goes like $4.58M/p$, which fits the next term of the expansion. Close to the ISCO it's
completely wrong though. The $(6.5, 8)M$ orbit advances by 9.35 rad per radial period, almost one and a half extra turns,
against 2.63 from the formula. This is the "zoom-whirl" behaviour.

![precession vs p](figures/precession.png)

For Mercury I get $5.0187\times10^{-7}$ rad per orbit, which is $42.981''$ per century. The exact result is bigger than
$6\pi M/p$ by only $1.2\times10^{-7}$ relative, way below anything observable.

## Light bending

For twelve impact parameters from $5.25M$ to $10^4M$ I traced rays from $r = 50b$ in and back out, and they agree with the
elliptic-integral angle (for the same finite radius) to $6\times10^{-10}$ or better. The null condition holds to
$3\times10^{-12}$ along the rays. A few values: at $b = 6M$ the exact bending is 1.7194 rad against $4M/b = 0.667$; at
$b = 100M$ it's 0.041223 against 0.040000; at $b = 10^4M$ it's $4.00118\times10^{-4}$. After subtracting $4M/b$ and the
second-order term $\frac{15\pi}{4}M^2/b^2$, the remainder for $b \geq 100M$ is below $20(M/b)^2$, and at $b = 1000M$ it is
$10.7(M/b)^2$, matching the next coefficient $128/3 \div 4 = 10.67$. At the solar limb the deflection is $1.7512''$, the
number that was first tested in 1919 (Dyson, Eddington and Davidson 1920; Will 2014).

![deflection vs b](figures/deflection.png)

Near the critical impact parameter the bending blows up logarithmically. Fitting $\alpha = -a\ln(b/b_c - 1) + \bar b$ for
$b/b_c - 1$ between $10^{-6}$ and $10^{-4}$ gives $a = 0.99993$ and $\bar b = -0.3993$, against the predicted 1 and $-0.4002$
(Bozza 2002); the small differences are the next terms of the expansion. At $b/b_c - 1 = 10^{-6}$ the ray bends by 13.4
rad, so it goes around the hole about twice before escaping. Of eight rays with $b/b_c$ between 0.5 and 2, the ones with
$b/b_c \leq 0.999$ were captured and the ones with $b/b_c \geq 1.001$ escaped, with no exceptions.

![rays near the photon sphere](figures/ray_paths.png)

## Lensing

With observer and source both $10^4M$ from the lens, the exact Einstein ring is at $\theta = 1.42897\times10^{-2}$ rad
($b_E = 142.906M$), 1.043% bigger than the weak-field $1.41421\times10^{-2}$. The first-order correction
$\frac{15\pi}{32}M/b_E = 1.030\%$ explains almost all of it, and the leftover 0.013% is second order. Rays that loop around once
or twice ($\Phi = 3\pi, 5\pi$) form relativistic rings at $b = 5.20267M$ and $5.19616M$, converging to $b_c$, with angular
radii about 27 times smaller than the Einstein ring. For a source at $\beta = 0.3\theta_E$ the two images are at
$1.6547\times10^{-2}$ and $1.2349\times10^{-2}$ rad on opposite sides, 0.8% and 1.4% further out than the weak-field lens equation
gives, consistent with the exact bending being stronger.

![lensed image](figures/lensing_image.png)

## Falling in

A particle dropped from rest at $r_0 = 10M$ reaches $r = 0$ after $\tau = 35.1241$, which equals $\pi\sqrt{r_0^3/8}$ to
round-off. In Schwarzschild coordinates the integration agrees with the cycloid to $5\times10^{-11}$ but has to stop at
$r = 2M(1 + 10^{-6})$, where $t = 69.0$ while $\tau$ is only 33.70, and $t$ keeps growing like $-2M\ln(r - 2M)$. In
Eddington-Finkelstein coordinates the particle crosses the horizon at $\tau = 33.697$ with finite $v = 30.55$ and I could
follow it down to $r = 0.18M$, agreeing with the cycloid to $1.5\times10^{-11}$ the whole way. The Kretschmann scalar at the
horizon is just $0.75/M^4$; it only diverges at $r = 0$. (In the plot the Schwarzschild curve ends at the last stored
sample, $r \approx 2.015M$, so it looks lower than 69.)

![infall](figures/infall.png)

## Numerical accuracy

RK4 with fixed steps gives errors after one radial period of $7.8\times10^{-7}$, $4.6\times10^{-8}$, $2.9\times10^{-9}$ and
$1.8\times10^{-10}$ for 200 to 1600 steps, so order 4.03. For RK45 the error scales roughly with the requested tolerance
($2.4\times10^{-4}$ at $10^{-6}$, $3.0\times10^{-10}$ at $10^{-12}$), so my production setting gives trajectories accurate to
about $10^{-10}$. Over 20 radial periods $|g(u,u) + 1|$ stays below $3.1\times10^{-12}$ and $E$ and $L$ drift by $7.7\times10^{-12}$ and
$1.3\times10^{-11}$, even though nothing forces them to be conserved.

## Cross-checks

All 26 checks in `results/checks.json` passed on the first full run, and so do the unit tests in
`tests/test_geodesics.py` (Christoffel symbols against metric derivatives, flat-space limit, circular orbits, limits of
the angle formulas, null constraint, cycloid). `validation/check_independent.py` doesn't import `src/` and redoes the
precession with Gauss-Chebyshev quadrature, and the precession, deflection and Einstein ring by integrating the Binet
equation $u'' + u = M/L^2 + 3Mu^2$.

I also wrote a separate reference implementation with different algorithms (DOP853 trajectories and adaptive
quadrature with the turning-point singularities taken out analytically) and tested `src/interface.py` against it with
random parameters ($M = 0.859$, a circular orbit at 12.57, a bound orbit between 7.64 and 20.31, impact parameters 11.57
and 2127, and a scale factor of 3.53). That harness isn't in this repo. The circular orbit held its radius to
$4\times10^{-12}$ and its frequency to $5\times10^{-13}$, the eccentric orbit agreed to $5\times10^{-10}$, the strong-field deflection to
$10^{-14}$, the precession to $2\times10^{-15}$, the precession was exactly scale invariant, and the weak-field remainder was
$1.74\times10^{-6}$, which is the predicted next term $\frac{32}{3}(M/b)^2$. To make sure the reference could actually catch
mistakes, I ran it on four deliberately broken versions of the code (a wrong Christoffel symbol, Newtonian light
bending, the weak-field precession formula, and a loose integrator tolerance), and it rejected all four. I should say
that I wrote this reference myself alongside the project, so its independence comes from using different algorithms
and from the broken-version test, not from someone else writing it.

## Limitations

These are test particles in a fixed background, so there's no radiation reaction (no inspiral), no spin and no
self-force. The lensing setup has a static observer and source, and I didn't compute magnifications, time delays or
finite source sizes beyond the rendered picture. The Mercury number is only the relativistic part from the Sun; the
roughly 530 arcseconds per century from the other planets and the solar quadrupole aren't in the model.


# Additional figures

![How does the bending diverge as b approaches the critical impact parameter?](figures/strong_deflection.png)

![Are the integrators converging at their design order, and are the invariants conserved?](figures/convergence.png)

# References

1. Carroll, Sean M. (2019). *Spacetime and Geometry*. doi:10.1017/9781108770385.
2. Darwin, Charles Galton (1959). *The gravity field of a particle*. doi:10.1098/rspa.1959.0015.
3. Bozza, V. (2002). *Gravitational lensing in the strong field limit*. doi:10.1103/PhysRevD.66.103001.
4. Virbhadra, K. S., Ellis, George F. R. (2000). *Schwarzschild black hole lensing*. doi:10.1103/PhysRevD.62.084003.
5. Dyson, Frank Watson, Eddington, Arthur Stanley, Davidson, C. (1920). *IX. A determination of the deflection of light by the sun's gravitational field, from observations made at the total eclipse of May 29, 1919*. doi:10.1098/rsta.1920.0009.
6. Einstein, Albert (1936). *Lens-Like Action of a Star by the Deviation of Light in the Gravitational Field*. doi:10.1126/science.84.2188.506.
7. Finkelstein, David (1958). *Past-Future Asymmetry of the Gravitational Field of a Point Particle*. doi:10.1103/PhysRev.110.965.
8. Will, Clifford M. (2014). *The Confrontation between General Relativity and Experiment*. doi:10.12942/lrr-2014-4.
9. Hairer, Ernst, Nørsett, Syvert P., Wanner, Gerhard (1993). *Solving Ordinary Differential Equations I*. doi:10.1007/978-3-540-78862-1.
10. Carlson, B. C. (1995). *Numerical computation of real or complex elliptic integrals*. doi:10.1007/BF02198293.