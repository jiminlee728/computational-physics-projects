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
