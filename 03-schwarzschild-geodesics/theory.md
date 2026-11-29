# Theory: geodesics and light bending in Schwarzschild spacetime

## 1. The Schwarzschild metric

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

## 2. Geodesics and conserved quantities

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

## 3. Circular orbits, ISCO and the photon sphere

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

## 4. Periapsis precession

For a bound orbit oscillating between $r_p$ and $r_a$, the angle swept between successive periapses exceeds $2\pi$.
In Newtonian gravity the orbit is a closed ellipse; in Schwarzschild spacetime the extra $-2ML^2/r^3$ term makes the
radial oscillation slower than the angular motion. To leading order in $M/p$, with $p = 2r_pr_a/(r_p + r_a)$ the
semi-latus rectum, the advance per orbit is

$$\Delta\phi \simeq \frac{6\pi M}{p}.$$

For Mercury this gives 43 arcseconds per century, the residual that Newtonian perturbation theory could not explain
before 1915 (Will 2014). The project computes $\Delta\phi$ exactly as a complete elliptic integral (derivation.md,
Section 5) and compares it with direct orbit integration and with the leading-order formula, whose relative error
is of order $M/p$.

## 5. Light deflection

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

## 6. Gravitational lensing by a point mass

When an observer, the lens and a background source are almost aligned, light reaches the observer along two paths,
one on each side of the lens. In the weak-field, small-angle limit the lens equation

$$\beta = \theta - \frac{\theta_E^2}{\theta}, \qquad \theta_E = \sqrt{\frac{4MD_{LS}}{D_LD_S}},$$

relates the source position $\beta$ to the image positions $\theta$ (Einstein 1936). A source exactly behind the lens
appears as a ring of angular radius $\theta_E$, the Einstein ring. Exact ray tracing in the Schwarzschild metric adds
two effects: the weak-field images shift at relative order $M/b$, and further images appear from rays that circle
the black hole once, twice, and so on (relativistic rings, Virbhadra and Ellis 2000), all crowding towards the
angular size of the photon sphere.

## 7. Radial infall and the horizon

A particle released from rest at $r_0$ reaches $r = 2M$ after a finite proper time and $r = 0$ after
$\tau = \pi\sqrt{r_0^3/(8M)}$. The coordinate time $t$, however, diverges logarithmically as $r \to 2M$: a static
observer far away never sees the particle cross. Both statements are correct; they refer to different clocks.
Ingoing Eddington-Finkelstein coordinates, $v = t + r + 2M\ln|r/2M - 1|$ (Finkelstein 1958), are regular at
$r = 2M$, and in them the infall continues smoothly through the horizon to $r = 0$, where the curvature diverges.

## 8. What I wanted to find out

1. Where are circular orbits possible, which are stable, and what are the ISCO, photon sphere, marginally bound
   orbit and critical impact parameter?
2. Do perturbed circular orbits oscillate or grow at the predicted rates?
3. How large is the periapsis advance, how accurate is $6\pi M/p$, and does the calculation reproduce Mercury?
4. How does the deflection angle depend on $b$ from the weak to the strong field, and where is light captured?
5. What does a point-mass lens do to a background image, and how accurate is the weak-field lens equation?
6. What happens at $r = 2M$ for a falling particle in different coordinates?
7. Do the integrators converge at their design order and conserve the invariants?
