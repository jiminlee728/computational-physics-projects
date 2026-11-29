# Derivations

$G = c = 1$, $f(r) = 1 - 2M/r$, equatorial plane $\theta = \pi/2$, $u = 1/r$. Dots denote derivatives with respect to
proper time $\tau$ (timelike) or an affine parameter $\lambda$ (null).

## 1. Christoffel symbols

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

## 2. Conserved quantities and effective potentials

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

## 3. Circular orbits and special radii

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

## 4. Epicyclic frequency

Write $\dot r^2 = E^2 - V(r)$ and differentiate: $\ddot r = -V'(r)/2$. For $r = r_0 + \delta$ with $V'(r_0) = 0$ at
fixed $L$, $\ddot\delta = -\frac12V''(r_0)\delta$, so $\omega_r^2 = V''(r_0)/2$. Differentiating
$V' = \frac{2}{r^4}(Mr^2 - L^2r + 3ML^2)$ and using $Mr_0^2 - L^2r_0 + 3ML^2 = 0$,

$$\frac{V''(r_0)}{2} = \frac{1}{r_0^4}(2Mr_0 - L^2) = \frac{1}{r_0^4}\left(2Mr_0 - \frac{Mr_0^2}{r_0 - 3M}\right) =
\frac{M(r_0 - 6M)}{r_0^3(r_0 - 3M)}.$$

E2 measures $\omega_r$ from zero crossings of $r(\tau) - \langle r\rangle$ (linearly interpolated), and the growth
rate $\sqrt{-\omega_r^2}$ from a fit of $\ln|r - r_0|$ between $3\times10^{-6}r_0$ and $0.05r_0$.

## 5. Periapsis precession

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

## 6. Light deflection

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

## 7. Strong-field limit

As $b \to b_c$, $u_0$ and $u_2$ approach the double root $1/(3M)$ and $u_1 \to 1/(2M) - 2/(3M) = -1/(6M)$, so
$2M(u_2 - u_1) \to 1$ and the prefactor $2/\sqrt{2M(u_2 - u_1)} \to 2$. The modulus satisfies
$1 - k^2 = (u_2 - u_0)/(u_2 - u_1)$, and the splitting of a double root of a cubic under a perturbation of size
$\delta(1/b^2) \propto b - b_c$ is proportional to $\sqrt{b - b_c}$. With $F(\varphi, k) \approx \frac12\ln\frac{16}{1 - k^2} +
O(1)$ as $k \to 1$ (and $\varphi \to \pi/2$),

$$\alpha \approx 2\cdot2\cdot\frac12\ln\frac{1}{1 - k^2} + \text{const} = -2\ln\sqrt{b - b_c} + \text{const} = -\ln\left(\frac{b}{b_c} - 1\right) + \bar b.$$

The coefficient $-1$ follows from this argument. The constant $\bar b = \ln[216(7 - 4\sqrt3)] - \pi$ is taken from Bozza
(2002); E5 fits both from exact values at $b/b_c - 1 \in [10^{-6}, 10^{-4}]$.

## 8. Lensing geometry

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

## 9. Radial infall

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

## 10. Numerical integration

Trajectories use `scipy`'s Dormand-Prince 5(4) pair (RK45) with $\text{rtol} = \text{atol} = 10^{-12}$, dense output for
sampling, and root finding on event functions for turning points, periapsis passages ($\dot r = 0$ with
$\ddot r > 0$), returns to the starting radius, and capture ($r = 2.0001M$). My independent reference integration uses a different
scheme (DOP853), so the comparison is not between identical computations. E8 checks the classical RK4 method at fixed
step (expected order 4, error measured against a DOP853 solution at $\text{rtol} = 10^{-13}$), the error of RK45 against
its tolerance, and the drift of $g(u, u)$, $E$ and $L$ over 20 radial periods. $E$ and $L$ are not built into the
integrated equations, so their conservation is a real test of accuracy.
