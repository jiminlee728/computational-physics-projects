# SSH project: what I did and what I found

Working notes for the project, written after the final run. The numbers are from `results/`, written by
`src/run_all.py` (the final run took 583 s). I use the intercell hopping as the energy unit, $w = 1$, except where I
vary both hoppings.

## How I set things up

Everything is exact diagonalization. For open, periodic and disordered chains I just used dense `numpy.linalg.eigh` up to
1920 sites. I didn't bother exploiting the tridiagonal structure since dense diagonalization was fast enough and gives
the eigenvectors directly. I computed the winding number in two ways: by accumulating the phase of $h^*(k)$ on 2001
points, and as a contour integral on a periodic grid of 4096 points using the analytic derivative. The Zak phase is a
discrete Wilson loop over 400 $k$ points (derivation.md, Section 3), and to test gauge invariance I also ran it with a
random phase on every eigenvector. The real-space winding uses the flat-band operator $Q$ built from all eigenvectors,
traced over the middle half of the chain. For edge states I projected the two eigenvectors closest to zero onto the
$A$ sublattice, because when the splitting is below machine precision `eigh` returns some arbitrary combination of the
two edge states and you have to separate them yourself. The localization length is a linear fit of $\ln|\psi_{A,n}|$ on
an 800-cell chain, from cell 2 out to about $25\xi$. Every parameter is in `configs/default.json`.

A few choices I made only after a dry run, and I want to be upfront about them. When counting zero modes I only use
$|v - w| > 0.35$, because at $N = 40$ and $v = 0.75$ the edge splitting is already $4\times10^{-6}$, larger than my counting
tolerance of $10^{-6}$. That's a finite-size effect, not a failure of the correspondence. My first check for the Zak
phase with $B$ shifted inside the cell used $-\pi d$, but the dry run gave $+\pi d$; I redid the derivation (Section 3.3)
and it really is $+\pi d$, so the sign mistake was mine. For strong disorder, the dry run gave $\langle\nu\rangle = 0.915$ at
$W = 3$, $N = 480$. Instead of picking which disorder strengths to test after seeing that, I derived a crossover length
$N^*$ (derivation.md, Section 7), only applied the test where $N \geq 10N^*$, kept the threshold, and added $N = 960$ so
the $W = 3$ series actually gets there. I had also drafted a check comparing on-site edge shifts with perturbation
theory, but I dropped it because I would have had to choose its threshold from the dry-run data. Lastly, my first
version of the Sturm bisection comparison in the validation script failed, because below about $10^{-12}$ the dense
eigenvalues are just round-off ($\varepsilon\|H\| \approx 4\times10^{-16}$ absolute error), while Sturm bisection stays
relatively accurate even at $10^{-30}$. Now that comparison only uses $E > 10^{-9}$, plus a separate check of the closed
form against Sturm bisection for all $N \geq 24$.

## Bands and the winding number

The minimum gap is $2|v - w|$ to $2.4\times10^{-16}$ for 201 values of $v$, always at $k = \pi$, and the periodic 40-cell
chain reproduces the Bloch bands at $k = 2\pi m/N$ to $2.3\times10^{-15}$. Since the bands for $v/w$ and $w/v$ are identical,
the bulk spectrum can't tell the two phases apart.

![bands](figures/bands.png)

What does tell them apart is the loop $d(k)$ draws in the plane, a circle of radius $w$ around $(v, 0)$ that only
encloses the origin when $w > v$. On a $40\times40$ grid of $(v, w)$ both of my winding number formulas give exactly
$\nu = \Theta(w - v)$ (to $1.6\times10^{-15}$) away from $v = w$, and the independent script confirms all 1560 points with
the argument principle.

![d(k) loops](figures/winding_loops.png)

## The Zak phase

This is where I learned the most. For four parameter pairs I computed the Zak phase in the periodic gauge, with
random gauge phases, with $B$ placed at $d = 1/2$ inside the cell, and with the other choice of unit cell. For example
at $(v, w) = (0.5, 1)$ I get $\pi$, $\pi$, $-\pi/2$ and 0, and at $(1.5, 1)$ I get 0, 0, $+\pi/2$ and $\pi$. All of these agree
with $\gamma = \pi\nu + \pi d \pmod{2\pi}$ to $2.4\times10^{-15}$. So the random gauge changes nothing, which is good, but
the absolute value depends on both the unit cell (shift by $\pi$) and where you put $B$ (shift by $\pi d$). Only the
difference of $\pi$ between the phases, and the quantization, are physical. I went in thinking of the Zak phase as
"the" invariant of this model, and this corrected that.

![Zak phase conventions](figures/zak_conventions.png)

Another small surprise: in the periodic gauge the Wilson loop is quantized to $4\times10^{-16}$ already with 4 $k$ points.
That's because chiral symmetry fixes $|u_A| = |u_B|$, so each overlap phase is exactly half the phase increment
(derivation.md, Section 3.2). It also holds for $d = 0.25$, where I get $-3\pi/4$ on every grid, so a convergence study
of the Wilson loop doesn't make sense here.

## Edge states

For $N = 40$ and 201 values of $v$ the open chain has exactly two states with $|E| < 10^{-6}$ when $w - v > 0.35$ and
none when $v - w > 0.35$, with no exceptions, and the periodic chain never has any. Close to the transition you can see
the two edge states leaving zero energy before $v$ reaches $w$, because the splitting $(w^2 - v^2)/w\,(v/w)^N$ becomes
visible when $\xi$ is comparable to $N$.

![open vs periodic spectra](figures/spectrum_flow.png)

The left edge state sits entirely on the $A$ sublattice (to $2\times10^{-16}$) and has exactly the form $(-v/w)^n$ of the
semi-infinite chain. At $v/w = 0.2$, 0.5 and 0.8 (30 cells) the edge energies are $\pm2.3\times10^{-18}$, $\pm7.0\times10^{-10}$ and
$\pm4.46\times10^{-4}$, and the overlap with $(-v/w)^n$ is 1, 1 and 0.9999995; the last one is slightly off because the chain
is only 6.7 decay lengths long. On an 800-cell chain the fitted localization length agrees with $1/\ln(w/v)$ to
$3.8\times10^{-9}$ from $v/w = 0.1$ ($\xi = 0.43$) all the way to 0.98 ($\xi = 49.5$), growing like $1/(1 - v/w)$ near the
transition.

![edge states](figures/edge_states.png)

The splitting follows $(w^2 - v^2)/w\,(v/w)^N$ to within $2.4\times10^{-3}$ relative for $N \geq 24$. The worst point is
$v/w = 0.85$ at $N = 24$ ($N/\xi = 3.9$), and at $N = 60$ the same $v$ agrees to $5\times10^{-8}$. For small $v$ and long
chains the dense eigensolver bottoms out at about $10^{-17}$ while the true splitting is $10^{-21}$ to $10^{-32}$. Sturm
bisection doesn't have that floor and matches the formula to $10^{-14}$ relative even there.

![edge splitting](figures/edge_splitting.png)

## Disorder

I used a 60-cell chain with $v = 0.5$, $w = 1$ and uniform disorder of width $W$, 200 realizations per $W$, either on the
hoppings (keeps chiral symmetry) or on the on-site energies (breaks it).

With random hoppings the spectrum stays symmetric to $4\times10^{-14}$ at every $W$, and up to $W = 1.4$ the edge modes stay
at zero to round-off. For $W \geq 2.2$ the smallest $|E|$ starts growing (median $4\times10^{-13}$ at $W = 2.2$, $5\times10^{-9}$ at
$W = 3$). At first I thought this meant the protection was failing, but it's the same thing as in the clean chain near
$v = w$: the zero-energy localization length $\xi_0 = 1/(\langle\ln|w|\rangle - \langle\ln|v|\rangle)$ grows (5.4 cells at
$W = 3$) and the two edge modes on a 60-cell chain start to overlap.

On-site disorder of the same width is completely different. Already at $W = 0.2$ the median $\min|E|$ is 0.021, about
half the median edge-site energy (0.045), and the spectrum loses its symmetry at order $W$. I could roughly explain the
factor of one half with first-order perturbation theory: each edge state shifts by
$\delta E = (1 - r^2)\sum_n\epsilon_{A,n}r^{2n}$ with 75% of the weight on the edge site (derivation.md, Section 8), and since
$\min|E|$ is the smaller of two independent shifts its median is near the 0.29 quantile of one shift, giving about
$0.75 \times 0.6 \approx 0.45$. At strong on-site disorder the smallest $|E|$ goes down again (0.014 at $W = 3$), but that's
only because the gap fills up with bulk states near zero.

![two kinds of disorder](figures/disorder_spectra.png)

The question I spent the most time on was whether strong hopping disorder destroys the topological phase. At $N = 60$
the average real-space winding drops to 0.46 at $W = 3$, so it looks like it does. But when I made the chains longer it
went back up. For $W = 2.2$ ($N^* = 16.1$) I got 0.654, 0.732, 0.947, 0.981, 0.999, 0.998 for $N = 30$ to 960, and for
$W = 3$ ($N^* = 71.3$) I got 0.365, 0.431, 0.577, 0.835, 0.928, 0.960. Plotted against $N/N^*$ the two curves nearly
collapse, which fits the random-walk picture in derivation.md, Section 7: what matters is how long the chain is
compared with the length over which the drift of $\sum\ln|w_n/v_n|$ beats its fluctuations. In the infinite chain
$\xi_0^{-1}$ stays positive for every $W$ (0.186 at $W = 3$), so with these distributions there is a crossover, not a
transition.

![real-space winding vs N/N*](figures/disorder_winding.png)

My Gaussian estimate for the crossover is only qualitatively right, though. At $W = 3$ and $N = 960$ ($13.5N^*$) 2.0% of
the realizations come out trivial, while I estimated 0.5%. There's a second effect: near-zero hoppings cut the chain
into nearly separate pieces, and zero modes at those cuts shift the local winding marker if they are near the edge of
the trace window. So individual realizations scatter by about 0.1 even when they're topological (sixteen samples at
$N = 960$, $W = 3$ ranged from 0.64 to 1.07).

I also checked that all 31 Hamiltonians the code builds are exactly Hermitian, and that for a clean chain
($v/w = 0.8$) the real-space winding converges exponentially, $|\nu - 1| = 0.62, 0.21, 0.020, 2.2\times10^{-4}, 4.0\times10^{-9}$ for
$N = 10$ to 160.

## What went wrong

My first full run failed one check, $|\langle\nu\rangle - 1| = 0.0526$ at $W = 3$, $N = 960$, against the 0.05 I had set
beforehand. That run used 40 realizations, and with the scatter of about 0.1 per realization mentioned above, the
standard error of the mean (0.02 to 0.03) was about the size of the tolerance itself. So the check just didn't have
enough samples. I raised it to 200 realizations (standard error about 0.007), choosing that number before rerunning,
and left $N$, the method and the threshold alone. The rerun gave 0.040. I also tried building $Q$ by polar
decomposition, in case sign ambiguities of near-zero eigenvalues were the problem, but it didn't change anything, so I
kept the original method. At the same time I changed the experiments to call everything through `src/interface.py`, so
the code that gets tested from outside is the same code that produced the results.

## Cross-checks

Besides the unit tests in `tests/test_ssh.py` and the 23 checks in `results/checks.json`, `validation/check_independent.py`
redoes things with different methods and without importing `src/`: the argument principle for the winding number, Sturm
bisection for the splitting, the analytic Berry connection for every Zak convention, a transfer-matrix localization
length, and a Monte Carlo Lyapunov exponent. Everything agrees. I also tested `src/interface.py` against a separate
reference implementation with random parameters the code hadn't seen ($v = 0.937$, $w = 1.337$ and $v = 1.144$,
$w = 0.744$, 23 cells). That harness isn't in this repo, but bands, open-chain spectra, winding numbers and the
bulk-boundary correspondence all agreed exactly.

## Limitations

It's one orbital per site with nearest-neighbour hopping and no interactions, so only class BDI. My disorder has the
same width on $v$ and $w$; with unequal widths there can be a real disorder-driven transition (Mondragon-Shem et al.
2014, Meier et al. 2018), which I didn't look at. The real-space winding converges slowly at strong disorder, and my
crossover estimate underestimates the misclassified fraction by about a factor of four at $W = 3$. Dense
diagonalization limits the chains to 1920 sites and the eigenvalues to about $10^{-16}$ absolute precision.
