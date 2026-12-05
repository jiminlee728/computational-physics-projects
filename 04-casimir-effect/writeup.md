# Casimir project: what I did and what I found

These are my notes for the project, written after the final run. The physics is in `theory.md` and the derivations
in `derivation.md`. Every number below is read from `results/experiment_results/` (full run, 49 s).

## Setup

### Units, parameters and arithmetic

I use $\hbar = c = 1$ in the code. Lengths are in an arbitrary unit and energies in its inverse. For SI pressures I
take $\hbar c$ from `scipy.constants` (CODATA 2018). All parameters are in `configs/default.json`.

I ended up using three kinds of arithmetic on purpose:
- float64 with NumPy pairwise summation in blocks of $2^{20}$ terms;
- float32, only for the precision study;
- mpmath with 30 or 40 significant digits and `mp.fsum`.

I pick the number of terms so that $g(\epsilon\omega)$ drops below $10^{-(d+5)}$ for $d$ working digits. For the
exponential regulator that's about $(d+5)\ln10/(\epsilon c_0)$ terms, e.g. 2950 at $\epsilon/a = 0.01$ with 30 digits.

### Numerical methods

* **Mode sums.** $E(a, \epsilon) = \sum_n \tfrac12 m\,\omega_n g(\epsilon\omega_n)$, added up term by term
  (`casimir.mode_sum`). Regulators: exponential, Gaussian, sharp.
* **Reference.** $E_{\rm ref} = (a/\pi)J_g/\epsilon^2$, with $J_g = \int_0^\infty\tfrac12 u g(u)du$ done by
  quadrature (`scipy.integrate.quad` or `mpmath.quad`).
* **Removing the regulator.** Richardson extrapolation in $\epsilon^2$ from $\epsilon_0, \epsilon_0/2, \epsilon_0/4$
  (`casimir.richardson`). This is fine for the exponential and Gaussian regulators because their $\Delta E$ expands in
  even powers of $\epsilon$ (derivation.md, Sections 5 and 7). I don't use it for the sharp cutoff.
* **Force.**
  - mode-by-mode derivative (6.1) (`casimir.force`);
  - separately, a fourth-order central difference of $\Delta E$ with relative step $10^{-4}$ (`casimir.force_fd`).
* **Euler-Maclaurin** up to $B_8$ with derivatives from `mpmath.diff`, and **zeta continuation** with the Hurwitz zeta
  function `mpmath.zeta(-1, theta)`.
* **Spectrum check.** A second-order finite-difference Laplacian with the matching boundary conditions, on 400 to
  3200 points (`experiments.fd_laplacian_modes`).
* **EM plates.** Elementary inner integral (10.1), sum over $n$ term by term, reference (10.2) by quadrature,
  pressure from the mode derivative (11.2). The separation sweep and the EM sweep go through `src/interface.py`, which
  is what the tests call too.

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

For the precision study I need an error reference down to $\epsilon/a = 10^{-6}$, where a 40-digit term-by-term sum
would take hours. So there (and only there) the reference is the summation identity (5.1) at 60 digits. It's labelled
that way in the data and the figure.

### Things I changed after a test run

I did a dry run before the real one and it made me change three things. I kept all the pass/fail thresholds the same.

1. **Finite-difference spectrum.** My first FD check threw out zero modes with an absolute tolerance of $10^{-9}/a$.
   But for the periodic and Neumann Laplacians, round-off puts the zero eigenvalue at about $10^{-4}/a$ in $k$, so the
   zero mode slipped through and got compared with the first nonzero frequency (relative error 1). Now I just drop the
   lowest eigenvalue by index. Keeping the $10^{-5}$ threshold, the fifth periodic mode (predicted FD error
   $(kh)^2/24$) needs $N \gtrsim 2000$, so I raised the grids from $200 \dots 1600$ to $400 \dots 3200$.
2. **Where to start Richardson.** Starting from $\epsilon_0 = 0.1a$, exponential and Gaussian agreed to
   $1.2\times10^{-11}$ for Dirichlet but only $1.7\times10^{-8}$ for periodic, which misses the $10^{-9}$ threshold.
   The periodic spectrum has twice the spacing, so the effective expansion parameter $\epsilon c_0$ is twice as big and
   the Gaussian's leftover $O(\epsilon^8)$ term still matters. I lowered the start to $0.05a$.
3. **Error of the extended-precision sums.** At first I converted the 40-digit result to float64 before comparing it
   with the identity, so the error came out as exactly 0, which obviously tells you nothing. Now I take the error at 60
   digits before rounding.

### How I checked things

1. `tests/test_casimir.py`: 27 unit tests. Mode shapes against the boundary conditions, regulated sums against the
   closed-form identity, force against finite differences, scaling, Euler-Maclaurin, zeta values, the EM inner
   integral against quadrature, and the EM sum against its polylogarithm closed form.
2. `results/checks.json`: 20 checks written by the run.
3. `validation/check_independent.py`, which doesn't import anything from `src/`: the Abel-Plana formula (no regulator
   needed) for all 27 separation points and for the EM energy and pressure; the SI conversion with constants I typed in
   separately; the energy-force relation from the recorded data; and a finite-regulator signature.
4. `validation/js_core_check.js`: the numerical core of the interactive page against Python.

## Results

Lengths are in units of $a$ unless I say otherwise, and $\hbar = c = 1$. "Computed" means a term-by-term mode sum;
"analytic" means a closed-form value I compare to.

### Modes and mode counting

![normal modes](figures/normal_modes.png)

The four boundary conditions give the standing waves you'd expect: nodes at both walls for Dirichlet, antinodes for
Neumann, one of each for the mixed case. The finite-difference Laplacian, which knows nothing about the closed-form
spectra, gets the lowest five frequencies of every case with second-order convergence. The observed orders are
1.99999 to 2.0005, and the relative error at 3200 points is $8\times10^{-7}$ to $4\times10^{-6}$, in line with
$(kh)^2/24$.

![mode density](figures/mode_density.png)

Confinement pushes the whole spectrum up as $1/a$ and turns the mode count into a staircase. All four staircases follow
the continuum line $a\omega/\pi$ on average. The mixed one sits half a step to the right, and the periodic one has
steps of two modes, twice as far apart. The Casimir energy is the small, regulator-independent leftover of the
difference between staircase and line. That's why the four cases have different signs and sizes even though they
share the same divergent part.

### Divergence and the reference subtraction

![divergence](figures/divergence_and_subtraction.png)

Without a regulator the truncated sum grows as $\pi N^2/(4a)$: the fitted slope over $N \le 10^5$ is 1.99988, and the
partial sums hit $7.9\times10^9$ at $N = 10^5$ with no sign of stopping. With the exponential regulator, the mode sum
and the continuum are both of order $a/(2\pi\epsilon^2)$. At $\epsilon = 10^{-3}a$ they're 159154.81219 and
159154.94309. Their difference, $-0.13089963$, is 6 parts in $10^7$ of either one and agrees with
$-\pi/24 = -0.13089969$ to $6.5\times10^{-8}$. Going from $\epsilon/a = 0.3$ to $10^{-3}$, the difference stays between
$-0.1253$ and $-0.1309$ while the two energies themselves change by five orders of magnitude. This was the plot that
made the whole "finite difference of two infinities" thing feel real to me.

### Removing the regulator

![cutoff convergence](figures/cutoff_convergence.png)

The deviation from the limit falls as $\epsilon^2$ for both regulators and all three boundary conditions I tested.
Observed orders are 1.9998 to 2.0012. The coefficient matches derivation.md (5.4): at $\epsilon = 0.3a$ the Dirichlet
deviation is $5.6\times10^{-3}$, against $\pi^3(0.3)^2/480 = 5.8\times10^{-3}$ from the leading term. The periodic
curves are about 16 times higher, which is what the doubled $c_0$ predicts ($2^4$ in the $\epsilon^2/a^3$ coefficient
once you include the multiplicity and $c_0^3$). The Gaussian regulator gives a bigger deviation at the same $\epsilon$
but the same order.

In the right panel I fix $\epsilon = 0.01a$ and truncate the sum. Below $n \approx a/(\pi\epsilon) \approx 32$ the
truncated difference is off by $10^3$. Above that the error drops exponentially, just like the regulator factor
$e^{-\pi\epsilon n/a}$, and it reaches the 30-digit floor at about 1700 terms (the code uses 2950). So the number of
modes you need is set by the regulator, not by the separation.

![sharp cutoff](figures/sharp_cutoff.png)

A sharp cutoff doesn't converge. As $\epsilon$ gets smaller, $\Delta E$ jumps every time a mode crosses $1/\epsilon$
and the envelope grows like $1/\epsilon$, exactly like derivation.md, Section 9 says. The values go from $+1.16$ at
$\epsilon = 0.05a$ to $+86$ at $\epsilon = 0.002a$, with a spread of 185 over $\epsilon/a \in [0.002, 0.01]$. Two
smooth regulators agree with each other and with the limit; a non-smooth one doesn't. So "regulator independence"
only holds within a class of regulators, and the class is defined by smoothness. I hadn't really appreciated that
from the textbook version.

### Energy and force versus separation

![energy vs separation](figures/casimir_energy_separation.png)
![force vs separation](figures/casimir_force_separation.png)

I remove the regulator by Richardson extrapolation from $\epsilon = 0.05a$, $0.025a$, $0.0125a$. Over 9 separations
from 0.3 to 10 and three boundary conditions:
- the extrapolated energies agree with $-\pi/24a$, $+\pi/48a$ and $-\pi/6a$ to $1.0\times10^{-9}$ (relative);
- the forces from the mode-by-mode derivative agree to $7.3\times10^{-9}$;
- the log-log slopes are $-1$ and $-2$ to $4\times10^{-16}$.

The finite-difference force agrees with the mode-derivative force to $1.9\times10^{-12}$ already at the
unextrapolated $\epsilon = 0.05a$, so the energy-force relation holds at finite regulator and not just in the limit.
Dirichlet and periodic walls attract; the mixed configuration repels. You can flip the sign just by changing boundary
conditions because the energy is a difference of two infinities, and nothing forces that difference to be negative.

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
pattern; the periodic Gaussian Richardson value is off by $1.3\times10^{-7}$ because the effective $\epsilon c_0$ is
twice as big.

![Euler-Maclaurin terms](figures/euler_maclaurin_terms.png)

The Euler-Maclaurin terms show why all the methods agree. The $B_2$ term is $-0.1309$ at every $\epsilon$; it *is*
the Casimir energy and only depends on $g(0) = 1$. The $B_4$, $B_6$ and $B_8$ terms fall as $\epsilon^2$,
$\epsilon^4$ and $\epsilon^6$: $5.8\times10^{-3}$, $2.0\times10^{-4}$ and $6.4\times10^{-6}$ at $\epsilon = 0.3a$,
versus $5.8\times10^{-7}$, $2.0\times10^{-12}$ and $6.4\times10^{-18}$ at $0.003a$. Zeta continuation keeps exactly
the $B_2$ term, which is why it gets the right answer here without any regulator.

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
$E_{\rm ref}$. In float32 the Casimir energy is completely gone below $\epsilon \approx 2\times10^{-4}a$: the error is
bigger than the answer. Extended precision fixes this, and the 40-digit error stays around $10^{-40}E_{\rm ref}$ at
every $\epsilon$ I tried. But precision only matters if you push the regulator way below what convergence needs.
float64 at $\epsilon = 0.01a$ already gives the limit to $10^{-5}$ through the $\epsilon^2$ term, and Richardson from
there beats going to smaller $\epsilon$.

### Electromagnetic plates

![EM convergence](figures/em_convergence.png)

The regulated plate energy and pressure converge as $\epsilon^2$ (observed order of the pressure error 1.9998). At
$\epsilon = 0.003a$ the pressure differs from $-\pi^2/240$ by $8.7\times10^{-7}$, which is the regulator error.
Richardson from $\epsilon = 0.05a$ gives:
- $P = -0.0411233517$, against $-\pi^2/240 = -0.0411233517$, relative deviation $3.0\times10^{-10}$;
- $\Delta E/A = -0.0137077839$, relative deviation $9.9\times10^{-11}$.

The $\epsilon^{-4}$ divergence makes the subtraction much harsher than in 1+1D: at $\epsilon = 0.003a$,
$E_{\rm ref}/A = 1.1\times10^{10}$. Even so, the float64 pressure differs from the 30-digit one by at most
$1.8\times10^{-6}$ (relative) over the range I used, which is small compared with the regulator error at the same
$\epsilon$.

![EM pressure](figures/em_pressure_si.png)

In SI units the pressure scales as $a^{-4}$ with fitted slope $-4.00000000004$ from 10 nm to 10 µm. At
$a = 1\,\mu$m I get $-1.3001258\times10^{-3}$ Pa, against $-\pi^2\hbar c/(240a^4) = -1.3001258\times10^{-3}$ Pa. At
10 nm the ideal formula gives $1.3\times10^5$ Pa, about one atmosphere. That's way below the plasma wavelength of any
metal though, so take it as an illustration of the $a^{-4}$ law, not a real prediction.

### Independent cross-check

The Abel-Plana formula needs no regulator at all. It agrees with my extrapolated energies at all 27 separation points
to $1.0\times10^{-9}$, and with the EM energy and pressure to $9.9\times10^{-11}$ and $3.0\times10^{-10}$. I also
tested random separations, regulators and scale factors, comparing the finite-$\epsilon$ energy, force, periodic
energy, EM energy and pressure with a 50-digit closed-form evaluation of the regulated sums. Everything agreed to
double precision.

### What this shows, and what it doesn't

For both systems the computations show that:
- a divergent zero-point sum, regulated and compared with the same-regulated continuum, leaves a finite remainder;
- the remainder doesn't depend on which smooth regulator you use;
- it reproduces the closed-form Casimir energies and forces to the precision of the extrapolation.

They also show that this independence breaks for a sharp cutoff, and that in floating point it's the cancellation,
not the summation, that limits you.

They don't say anything about real plates. Ideal conductors, zero temperature and infinite plates are built into the
model (theory.md, Section 7). Below about 100 nm the plasma frequency of a real metal matters, and above a few
micrometres at room temperature thermal photons do. I didn't model either. The $a/\epsilon^2$ term I throw away, the
vacuum energy density of free space, isn't measured by any of this.

### Open questions

* The 1+1D model has no surface divergence ($\propto 1/\epsilon$, independent of $a$), but a 3D Dirichlet scalar does.
  How would that term show up in $\Delta E(\epsilon)$, and why doesn't it affect the force?
* A plasma-model plate (reflecting only below $\omega_p$) is a physically motivated regulator. Swapping
  $g(\epsilon\omega)$ for that kind of response in the same code would connect the ideal result to the Lifshitz
  formula. It wouldn't be regulator independent anymore though, because then the regulator is physical.

## Things that went wrong

### How I approached it

The question I cared about is how a divergent sum gives a finite force. You can answer that analytically in a few
lines with (5.1), but then you never see any of the numerical problems, which was the part I actually wanted to
understand. So the code never evaluates a closed form for the regulated sum: it adds modes one by one, subtracts a
reference whose integral comes from quadrature, and removes the regulator by Richardson extrapolation. Closed forms
only show up in the tests and in the (labelled) error reference for the precision study.

Writing every spectrum as $\omega = c_0(n + \theta)$ with multiplicity $m$ covered all four boundary conditions at once,
and it meant the continuum, Euler-Maclaurin and zeta formulas all use the same function $F(x)$. I settled on that
early and it kept the code short.

### Bugs and fixes

1. **Wrong sign in the mode-by-mode force.** My first `force` subtracted $E_{\rm ref}/a$ instead of adding it. The
   first sanity run gave $F = -3183$ at $\epsilon = 0.01$, against $-0.1309$ from the finite difference of $\Delta E$.
   Redoing the derivative, $\partial_a$ of the inside sum is $-(1/a)\sum\tfrac12\omega(g + \epsilon\omega g')$, whose
   leading part is $+E_{\rm ref}/a$, so the outside term has to come in with a plus sign (derivation.md, Section 6).
   After the fix the two force calculations agree to $10^{-12}$. The sign is just the piston picture: the outside
   vacuum pushes inward.
2. **SciPy tolerance.** `quad` won't take `epsrel = 1e-14` with `epsabs = 0`, so I used `1e-13`.
3. **Zero modes in the finite-difference check** (item 1 in "Things I changed after a test run").
4. **Gaussian regulator, periodic case** (item 2 there). Lowering the start to $0.05a$ brought the difference from
   $1.7\times10^{-8}$ down to $5\times10^{-11}$.
5. **A precision measurement that measured nothing** (item 3 there).
6. **Two code paths.** At first the experiments didn't go through `interface.py`, which is what the tests call. I
   switched the separation and EM sweeps over so the tested functions are the ones producing the results, and reran.
7. **A mislabelled metric I caught while writing this up.** `worst_float64_rel_err` was comparing the float64 EM
   pressure with the $\epsilon \to 0$ analytic value, so its 0.196 was really the regulator error at
   $\epsilon = 0.3a$, not a precision problem. Calling that cancellation would have been wrong. I replaced it with the
   float64 vs 30-digit difference, $1.8\times10^{-6}$, and reran.
8. **Slow interactive page.** The first version took about 2 s per slider change because it redid the EM reference
   integral with Simpson's rule on 40000 points every time. With $u = \epsilon k$ the integral is a pure number times
   $a/\epsilon^4$, so now it's computed once. Clicking through all 107 control states went from 3.5 to 2.4 minutes.
9. **Bibliography.** Crossref lists only the first author for Plunien, Müller and Greiner (1986) and dates the
   Peskin-Schroeder DOI to the 2018 reissue; I left both as Crossref has them. Casimir (1948) has no DOI, so I entered
   it by hand.

### Numerical surprises

* The float64 cancellation error follows $2^{-53}E_{\rm ref}$ closely, but the fitted slope is $-2.09$ rather than
  $-2$. At the smallest $\epsilon$ the summation error of $\sim10^7$ terms adds on top of the rounding of the final
  numbers.
* In float32 the error isn't monotonic in $\epsilon$: 0.04 at $\epsilon = 8\times10^{-4}a$ is bigger than 0.006 at
  $3.6\times10^{-4}a$. The rounding errors of the two big numbers partly cancel by luck. The trend still follows
  $2^{-24}E_{\rm ref}$.
* I expected the EM calculation to be limited by cancellation, but it isn't. Where the regulator error is acceptable
  ($\epsilon \ge 0.003a$), float64 is good to $2\times10^{-6}$ and the regulator error dominates. Cancellation only
  becomes the problem if you try to brute-force the regulator away instead of extrapolating.
* The comparisons with the 50-digit closed form came out as exactly 0. That's not a broken test: a 30-digit sum and a
  50-digit closed form rounded to float64 really are the same number.
