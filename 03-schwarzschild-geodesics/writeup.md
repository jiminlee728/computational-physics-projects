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
