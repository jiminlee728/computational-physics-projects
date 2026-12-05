# Orbits and light around a Schwarzschild black hole

The two classic tests of general relativity, Mercury's perihelion advance and the bending of starlight by the Sun, are
usually given as weak-field formulas, $6\pi M/p$ per orbit and $4M/b$. I had seen these derived, but I wanted
to see where they come from in the full geodesic equations and what happens when you move closer to the black hole
where those approximations stop working: the innermost stable orbit, the photon sphere, light going around the hole
before escaping, and the horizon.

So I integrated the geodesic equation of the Schwarzschild metric numerically (Christoffel symbols and RK45, in units
$G = c = M = 1$) and compared everything with exact results from elliptic integrals.

![relativistic orbit vs Newtonian ellipse](figures/precessing_orbit.png)

First I found the special radii by numerical searches on the effective potentials instead of using their formulas.
They come out right: the ISCO at $6M$ with $L = 2\sqrt3M$, the photon sphere at $3M$, the critical impact parameter
$3\sqrt3M$ and the marginally bound orbit at $4M$. Kicking circular orbits a little, the ones outside $6M$ oscillate at the
predicted epicyclic frequency and the ones inside grow exponentially at the predicted rate.

![effective potentials](figures/effective_potentials.png)

For precession the integrated orbits agree with the exact formula to $10^{-10}$ rad, and Mercury comes out at $42.98''$
per century, the famous number. Far from the hole $6\pi M/p$ is fine, but near the ISCO it fails badly: an orbit with
periapsis at $6.5M$ advances by 9.35 rad per radial period, almost one and a half extra turns ("zoom-whirl").

![precession](figures/precession.png)

For light, the deflection at the solar limb is $1.7512''$, the value tested in 1919. Near the critical impact parameter
the bending diverges logarithmically, and my fit gives a slope of $-0.99993$ and an intercept of $-0.399$, against the
predicted $-1$ and $-0.400$. A ray with $b$ just $10^{-6}$ above critical goes around the hole about twice before it
escapes. For lensing with observer and source at $10^4M$, the exact Einstein ring is 1.04% larger than the weak-field
one, and rays that loop around once or twice make much smaller relativistic rings just outside $b_c$.

![lensed image of a background pattern](figures/lensing_image.png)

The last thing was the horizon. A particle falling from $10M$ hits $r = 0$ after a proper time of $35.124M$, exactly the
cycloid result. In Schwarzschild coordinates I can't integrate past $r = 2M$ because $t$ diverges, but in
Eddington-Finkelstein coordinates the particle crosses the horizon at finite time without anything special happening,
and the curvature there is finite. Seeing this numerically made the "coordinate singularity" idea a lot more concrete
for me than the textbook argument did.

![infall](figures/infall.png)

Physically, the difference from Newtonian gravity comes from the extra $1/r^3$ term in the effective potential. Far
away it only adds a slow precession and a little extra bending, which is why the numbers for Mercury and the Sun are so
small ($M/r$ is about $10^{-8}$ and $10^{-6}$ there). Near $6M$ and $3M$ that term takes over: stable orbits stop existing,
light can orbit, and the nice weak-field formulas all diverge or break down.

All 26 of my checks passed on the first full run. I did change a few things after a dry run (for example, my first
integrator was identical to the reference I was checking against, so the comparison meant nothing), and those are
described in `writeup.md` together with all the numbers, the convergence tests and the limitations.

`theory.md` covers the metric, conserved quantities, circular orbits, precession, light bending, lensing and infall,
and `derivation.md` has the derivations the code uses (Christoffel symbols, effective potentials, special radii,
epicyclic frequency, the precession and deflection integrals, the strong-field limit, the lensing geometry, infall and
the numerics). `report/technical_report.pdf` combines everything. The code is in `src/` (`geodesics.py` is the core),
tests in `tests/`, independent cross-checks in `validation/`, a notebook in `notebooks/`, and
`interactive/interactive_lab.html` is a small browser demo.

To rerun everything (about 30 seconds):

```bash
pip install -r requirements.txt
python src/run_all.py
pytest -q tests
python validation/check_independent.py
```
