---
title: "Topology in the SSH chain"
subtitle: "Project write-up"
date: "2026-11-29"
---


# Theory: topology of the Su-Schrieffer-Heeger chain

## The model

The Su-Schrieffer-Heeger (SSH) model (Su, Schrieffer and Heeger 1979) describes a single particle hopping on a
one-dimensional chain whose bonds alternate between two strengths. Each unit cell $n$ contains two sites, $A_n$ and
$B_n$. The hopping inside a cell is $v$ and the hopping between neighbouring cells is $w$:

$$H = \sum_{n} \left( v\, c^\dagger_{A,n} c_{B,n} + w\, c^\dagger_{B,n} c_{A,n+1} + \text{h.c.} \right).$$

The model was introduced for polyacetylene, where the alternation comes from a dimerization of the carbon
backbone. Here it is treated as a lattice model in its own right: the simplest system in which a bulk
topological invariant predicts protected states at the boundary. Comprehensive treatments are given by Asbóth,
Oroszlány and Pályi (2016), Chapter 1, and in the review by Hasan and Kane (2010).

Throughout, $v, w \geq 0$ are real, energies are measured in units of $w$ unless stated, the lattice constant is
one, and open chains contain $N$ complete cells $A_0 B_0 A_1 \dots B_{N-1}$, so they start and end on a weak or
strong bond depending on $v/w$.

## Bloch Hamiltonian and bands

With periodic boundary conditions, translation by one cell is a symmetry, and Bloch's theorem reduces $H$ to a
$2\times2$ matrix for each crystal momentum $k \in [-\pi, \pi)$:

$$H(k) = \begin{pmatrix} 0 & h(k) \\ h^*(k) & 0 \end{pmatrix}, \qquad h(k) = v + w e^{-ik}.$$

Writing $H(k) = d_x(k)\sigma_x + d_y(k)\sigma_y$ with $d_x = v + w\cos k$ and $d_y = w\sin k$, the energies are

$$E_\pm(k) = \pm|d(k)| = \pm\sqrt{v^2 + w^2 + 2vw\cos k}.$$

The two bands are mirror images about $E = 0$. The direct gap is smallest at $k = \pi$, where $|d| = |v - w|$, so
the gap is $\Delta = 2|v - w|$. It closes only at $v = w$, where the chain is uniform and the spectrum is that of
a monatomic chain folded into a two-site cell.

## Chiral symmetry

The Hamiltonian has no on-site terms and connects only $A$ to $B$. With $\Gamma = \mathrm{diag}(1, -1)$ on each
cell (the sublattice operator), this means

$$\Gamma H \Gamma = -H.$$

Chiral symmetry has two consequences used throughout this project. First, if $H\psi = E\psi$ then
$H(\Gamma\psi) = -E(\Gamma\psi)$, so the spectrum is symmetric about zero. Second, an eigenstate with $E \neq 0$ has
equal weight on the two sublattices (since $\psi$ and $\Gamma\psi$ are orthogonal), while zero-energy states can be
chosen to live on one sublattice only. In momentum space chiral symmetry confines $d(k)$ to the $d_x$-$d_y$ plane:
there is no $\sigma_z$ term.

The SSH chain also has time-reversal symmetry (real hoppings) and therefore particle-hole symmetry; it belongs to
class BDI in the classification of Ryu, Schnyder, Furusaki and Ludwig (2010). The topological invariant discussed
below is protected by chiral symmetry alone.

## Winding number

As $k$ runs once around the Brillouin zone, $d(k)$ traces a circle of radius $w$ centred at $(v, 0)$. If $w > v$
the circle encloses the origin; if $w < v$ it does not. The number of times $d(k)$ winds around the origin,

$$\nu = \frac{1}{2\pi}\oint d\phi(k), \qquad \phi = \arg(d_x + i d_y),$$

is an integer that cannot change unless $d(k)$ passes through the origin, which is exactly the gap closing. For
the SSH chain $\nu = 1$ for $w > v$ (topological phase) and $\nu = 0$ for $w < v$ (trivial phase). The two phases
have identical bulk spectra when $v$ and $w$ are exchanged, so no measurement of the bulk energies alone can tell
them apart.

The statement that $\nu$ is a topological invariant requires chiral symmetry. A $\sigma_z$ term (for example a
staggered on-site potential) lets $d(k)$ leave the plane and the loop can be contracted without closing the gap.

## Zak phase

The Berry phase (Berry 1984) acquired by a Bloch state carried once across the Brillouin zone is the Zak phase
(Zak 1989):

$$\gamma = i\oint \langle u_-(k)|\partial_k u_-(k)\rangle\, dk.$$

It is defined modulo $2\pi$ and is related to the position of the Wannier centre of the band, and hence to the
electric polarization (King-Smith and Vanderbilt 1993). For the SSH chain in the gauge where $H(k + 2\pi) = H(k)$,
$\gamma = \pi\nu$. However, the Zak phase is not a property of the band alone:

* Exchanging the roles of $v$ and $w$, by choosing the unit cell $B_n A_{n+1}$ instead of $A_n B_n$, changes
  $\gamma$ by $\pi$. The same chain has $\gamma = 0$ in one description and $\gamma = \pi$ in the other.
* Taking into account that $B$ sits at a distance $d$ from $A$ inside the cell adds $\pi d$ to $\gamma$.

What is convention-independent is the difference of Zak phases between the two phases of the same chain, and the
quantization: chiral symmetry pins $\gamma$ to $0$ or $\pi$ in the periodic gauge. This project computes the Zak
phase as a discrete Wilson loop, demonstrates its invariance under arbitrary $k$-dependent phase changes of the
eigenvectors, and quantifies its dependence on the two conventions above. Atala et al. (2013) measured the Zak
phase difference of the two dimerizations with cold atoms in an optical superlattice.

## Bulk-boundary correspondence and edge states

On an open chain with $w > v$, the end cells are coupled to the bulk by the weak bond $v$ and to nothing on the
outside. In the limit $v = 0$ the sites $A_0$ and $B_{N-1}$ are decoupled and form two exact zero-energy states.
For $0 < v < w$ these states survive as exponentially localized edge states. The zero-energy Schrödinger equation
on the $B$ sites, $v a_n + w a_{n+1} = 0$, gives

$$a_n \propto \left(-\frac{v}{w}\right)^n, \qquad \xi = \frac{1}{\ln(w/v)},$$

with all weight on the $A$ sublattice for the left edge state and on $B$ for the right one. The decay length
$\xi$ (in cells) diverges as $\xi \approx 1/(1 - v/w)$ when the gap closes. The number of zero modes per edge
equals $|\nu|$: this is the bulk-boundary correspondence. With periodic boundary conditions there are no edges and
no zero modes in either phase.

In a finite chain the two edge states overlap through the bulk and hybridize. The splitting is exponentially
small, $|E| = (w^2 - v^2)/w\,(v/w)^N$ (derivation.md, Section 5), and is the only reason the zero modes are not
exactly at zero in a clean chain.

## Disorder

Disorder separates the role of the symmetry from the role of translation invariance.

**Chiral-preserving disorder.** Random hoppings $v_n$, $w_n$ preserve $\Gamma H\Gamma = -H$. The zero-mode
recursion becomes $a_{n+1} = -(v_n/w_n)a_n$, so a semi-infinite chain still has an exact zero mode whenever
$\prod_n |v_n/w_n|$ decays. Its inverse localization length is the Lyapunov exponent

$$\xi_0^{-1} = \langle\ln|w_n|\rangle - \langle\ln|v_n|\rangle.$$

Without translation symmetry the momentum-space winding number does not exist; the real-space formula of
Mondragon-Shem, Hughes, Song and Prodan (2014),

$$\nu = \frac{1}{L'}\,\mathrm{Tr}'\left(Q_{BA}[X, Q_{AB}]\right), \qquad Q = P_+ - P_-,$$

with the trace taken over a central region of $L'$ cells, reduces to $\nu$ for a clean chain and remains quantized
for localized disorder. The topological phase is predicted to persist as long as $\xi_0^{-1} > 0$. For a finite
chain, the random fluctuations of $\sum_n \ln|w_n/v_n|$ can exceed its mean, which leads to a finite-size crossover
studied in E8. An observation of a disorder-induced topological phase in atomic wires is reported by Meier et al.
(2018).

**Chiral-breaking disorder.** Random on-site energies $\epsilon_j$ add a $\sigma_z$-like term. The spectrum is no
longer symmetric and the edge states move away from zero energy by an amount of order the on-site energy at the
edge, $\delta E \approx \sum_j \epsilon_j|\psi_j|^2$ to first order. The edge states may still be present, but they
are no longer pinned to $E = 0$ by any symmetry.

## What I wanted to find out

1. How do the bands and the gap depend on $v/w$, and where does the gap close?
2. Do two independent formulas give the same winding number across the $(v, w)$ plane?
3. Which properties of the Zak phase are physical and which are conventions?
4. How do open and periodic spectra differ through the transition, and do zero modes appear exactly when $\nu = 1$?
5. Do the edge states have the predicted shape, sublattice polarization and localization length?
6. How large is the finite-size splitting, and is the closed-form prediction accurate?
7. Which kind of disorder removes the zero-energy edge modes, and does strong chiral disorder destroy the
   topological phase or only cause a finite-size effect?
8. Are the Hamiltonians Hermitian, and does the real-space invariant converge with chain length?


# Derivations

Conventions as in theory.md: cell $n$ contains $A_n$, $B_n$; intracell hopping $v$, intercell hopping $w$;
$r = v/w$; open chains have $N$ cells.

## Bloch Hamiltonian

Write the single-particle state as $|\psi\rangle = \sum_n (a_n|A_n\rangle + b_n|B_n\rangle)$. The Schrödinger
equation $H\psi = E\psi$ gives, for every $n$,

$$E a_n = v b_n + w b_{n-1}, \qquad E b_n = v a_n + w a_{n+1}.$$

For a periodic chain insert the Bloch ansatz $a_n = e^{ikn}u_A$, $b_n = e^{ikn}u_B$ (both sublattices assigned the
cell coordinate $n$, the "basis" or periodic gauge):

$$E u_A = (v + w e^{-ik})u_B, \qquad E u_B = (v + w e^{ik})u_A.$$

This is $H(k)u = Eu$ with $H(k) = \begin{pmatrix}0 & h \\ h^* & 0\end{pmatrix}$, $h(k) = v + w e^{-ik}$, and
$H(k + 2\pi) = H(k)$. Eliminating $u_B$ gives $E^2 = |h|^2$:

$$E_\pm = \pm|v + w e^{-ik}| = \pm\sqrt{v^2 + w^2 + 2vw\cos k}.$$

**Gap.** $|h|^2 = (v - w)^2 + 2vw(1 + \cos k) \geq (v - w)^2$, with equality only at $k = \pi$. The gap between the
bands is $2|v - w|$.

**Eigenvectors.** With $h = |h|e^{i\phi}$, the normalized lower-band state is
$u_-(k) = \frac{1}{\sqrt{2}}(1, -e^{-i\phi(k)})^T$ up to a phase. Both components have modulus $1/\sqrt{2}$ for every
$k$, as required by chiral symmetry for $E \neq 0$.

**Periodic chain of N cells.** The allowed momenta are $k_m = 2\pi m/N$, and the $2N$ real-space eigenvalues are
$\{E_\pm(k_m)\}$. Experiment E1 checks this to round-off.

## Winding number

Let $d(k) = (\mathrm{Re}\,h, -\mathrm{Im}\,h) = (v + w\cos k, w\sin k)$. Then $d_x + i d_y = h^*(k) = v + w e^{ik}$.
With $z = e^{ik}$, as $k$ runs from $-\pi$ to $\pi$ the point $z$ runs once counter-clockwise around the unit circle,
and

$$\nu = \frac{1}{2\pi i}\oint_{|z|=1}\frac{f'(z)}{f(z)}dz, \qquad f(z) = v + wz.$$

By the argument principle, $\nu$ is the number of zeros of $f$ inside the unit disk (there are no poles). The only
zero is $z_0 = -v/w$, so

$$\nu = \begin{cases}1, & v < w,\\ 0, & v > w,\end{cases}$$

and $\nu$ is undefined at $v = w$ where the zero lies on the contour (the gap closes). The project evaluates $\nu$
in three ways: by accumulating the phase of $h^*$ along a fine $k$ grid (`winding_phase`), by the contour integral
$\nu = \frac{1}{2\pi i}\int_{-\pi}^{\pi} \frac{\partial_k h^*}{h^*}dk$ with the analytic derivative
$\partial_k h^* = iwe^{ik}$ on a periodic grid (`winding_integral`), and, in `validation/check_independent.py`, by counting zeros of
$f(z)$ inside the unit disk.

## Zak phase in a discretized Brillouin zone

### Wilson loop

On a grid $k_j = -\pi + 2\pi j/M$, let $|u_j\rangle$ be numerically computed lower-band states with arbitrary phases.
Define

$$\gamma = -\arg\prod_{j=0}^{M-1}\langle u_j|u_{j+1}\rangle, \qquad |u_M\rangle = e^{-i2\pi X}|u_0\rangle,$$

where $X$ is the intracell position operator (zero in the periodic gauge). Each $|u_j\rangle$ appears once as a ket
and once as a bra, so a change $|u_j\rangle \to e^{i\alpha_j}|u_j\rangle$ cancels in the product: $\gamma$ is gauge
invariant for every $M$. For smooth gauges, $\langle u_j|u_{j+1}\rangle = 1 + \langle u|\partial_k u\rangle\delta k +
O(\delta k^2)$ and since $\langle u|\partial_k u\rangle$ is imaginary, $-\arg\prod \to -\oint \mathrm{Im}\langle u|\partial_k
u\rangle dk = i\oint\langle u|\partial_k u\rangle dk$, the continuum Berry phase.

### Value in the periodic gauge

Write $h = |h|e^{i\phi}$. The lower-band state is $u_- = \frac{1}{\sqrt2}(1, -e^{-i\phi})^T$; indeed
$H(k)u_- = \frac{1}{\sqrt2}(-he^{-i\phi}, h^*)^T = -|h|\,u_-$. Then

$$\partial_k u_- = \frac{1}{\sqrt2}(0,\ i\phi'e^{-i\phi})^T, \qquad
\langle u_-|\partial_k u_-\rangle = \frac12(-e^{i\phi})(i\phi'e^{-i\phi}) = -\frac{i}{2}\phi',$$

so the Berry connection is $\mathcal{A} = i\langle u_-|\partial_k u_-\rangle = \phi'/2$ and

$$\gamma = \oint\mathcal{A}\,dk = \frac12\left[\phi(\pi) - \phi(-\pi)\right].$$

Since $h = v + we^{-ik}$ winds clockwise, $\phi$ changes by $-2\pi\nu$ and $\gamma = -\pi\nu \equiv \pi\nu \pmod{2\pi}$.

**Why the discrete loop is exact here.** For neighbouring grid points with phase increment
$\Delta_j = \phi_{j+1} - \phi_j$ (taking $|\Delta_j| < \pi$),

$$\langle u_j|u_{j+1}\rangle = \frac12\left(1 + e^{i\phi_j}e^{-i\phi_{j+1}}\right) = \cos(\Delta_j/2)\,e^{-i\Delta_j/2}.$$

The phase of every overlap is exactly $-\Delta_j/2$, so $-\arg\prod_j\langle u_j|u_{j+1}\rangle = \frac12\sum_j\Delta_j$,
which equals the continuum result for any $M$ that resolves the winding. This relies on $|u_A| = |u_B|$, i.e. on
chiral symmetry. E3 confirms quantization to round-off already for $M = 4$.

### Dependence on the position of B

If the $B$ site is assigned the position $n + d$ instead of $n$, the Bloch ansatz $b_n = e^{ik(n + d)}u_B$ gives
$H_d(k) = U(k)H_0(k)U(k)^\dagger$ with $U = \mathrm{diag}(1, e^{-ikd})$, i.e. $h_d = e^{ikd}h$. Then
$u_d = (u_A, e^{-ikd}u_B)$ and

$$i\langle u_d|\partial_k u_d\rangle = i\langle u_0|\partial_k u_0\rangle + d|u_B|^2 = i\langle u_0|\partial_k u_0\rangle +
\frac{d}{2}.$$

Integrating over the zone adds $2\pi\cdot d/2$:

$$\gamma_d = \pi\nu + \pi d \pmod{2\pi}.$$

The boundary condition $u_d(k + 2\pi) = e^{-i2\pi X}u_d(k)$ with $X = \mathrm{diag}(0, d)$ is what the Wilson loop
in Section 3.1 uses. For $d = 1/2$ (sites equally spaced) the two phases have $\gamma = \pm\pi/2$; they still differ
by $\pi$.

### Dependence on the choice of unit cell

Grouping the sites as $(B_n, A_{n+1})$ instead of $(A_n, B_n)$ exchanges $v$ and $w$. In the periodic gauge,
$\gamma(v, w) - \gamma(w, v) = \pi(\nu(v, w) - \nu(w, v)) = \pm\pi$. The same chain has Zak phase 0 or $\pi$ depending
on this choice; only the difference between the two dimerizations of a given description is meaningful, together
with the quantization.

## Zero modes of the semi-infinite chain

At $E = 0$ the equations of Section 1 decouple into one equation for each sublattice:

$$0 = v a_n + w a_{n+1}\quad(\text{from } E b_n), \qquad 0 = v b_n + w b_{n-1}\quad(\text{from } E a_n).$$

For a chain starting with $A_0$ the second equation at $n = 0$ reads $0 = v b_0$ (no $b_{-1}$), so $b_n = 0$ for all
$n$. The first gives $a_{n+1} = -r\,a_n$, so

$$a_n = a_0(-r)^n.$$

The state is normalizable if and only if $r < 1$, i.e. $\nu = 1$. Its probability on cell $n$ is
$|a_n|^2 \propto r^{2n} = e^{-2n/\xi}$ with $\xi = 1/\ln(1/r)$. Near the transition, $r = 1 - \epsilon$ gives
$\ln(1/r) = \epsilon + O(\epsilon^2)$ and $\xi \approx 1/\epsilon$.

The same argument at the right end of a chain ending with $B_{N-1}$ gives a zero mode on the $B$ sublattice,
$b_{N-1-n} = b_{N-1}(-r)^n$.

**Disordered hoppings.** With cell-dependent $v_n$, $w_n$ the recursion becomes $a_{n+1} = -(v_n/w_n)a_n$, so
$\ln|a_n/a_0| = -\sum_{m<n}\ln|w_m/v_m|$. By the law of large numbers this decreases linearly with slope
$\xi_0^{-1} = \langle\ln|w|\rangle - \langle\ln|v|\rangle$. For $x$ uniform on $[-\frac12, \frac12]$ and
$F(y) = y\ln|y| - y$ (an antiderivative of $\ln|y|$),

$$\langle\ln|a + Wx|\rangle = \frac{F(a + W/2) - F(a - W/2)}{W}.$$

## Finite-size splitting of the edge modes

For a chain of $N$ cells, let $|L\rangle$ be the left zero mode truncated to the chain and $|R\rangle$ its mirror
image. With $N_0^2 = (1 - r^2)/(1 - r^{2N})$,

$$|L\rangle = N_0\sum_{n=0}^{N-1}(-r)^n|A_n\rangle, \qquad |R\rangle = N_0\sum_{n=0}^{N-1}(-r)^n|B_{N-1-n}\rangle.$$

$|L\rangle$ satisfies every zero-energy equation except the one at the far end: $(H|L\rangle)$ has a single nonzero
component, on $B_{N-1}$, equal to $v\,a_{N-1}$ (the term $w\,a_N$ that would cancel it is missing). Therefore

$$\langle R|H|L\rangle = b_{N-1}\cdot v\,a_{N-1} = N_0\cdot vN_0(-r)^{N-1}, \qquad \langle L|H|L\rangle = \langle R|H|R\rangle = 0$$

(the last by chiral symmetry, since $|L\rangle$ lives on $A$ only). In the two-dimensional subspace spanned by
$|L\rangle$, $|R\rangle$, which are orthogonal, the Hamiltonian is $\begin{pmatrix}0 & t\\ t & 0\end{pmatrix}$ with
$|t| = vN_0^2r^{N-1}$, giving $E = \pm|t|$:

$$|E| = v(1 - r^2)\frac{r^{N-1}}{1 - r^{2N}} \simeq \frac{w^2 - v^2}{w}\left(\frac{v}{w}\right)^N.$$

The second form drops $r^{2N}$, and the projection neglects the admixture of bulk states, which is of relative
order $r^{2N}$ and $(t/\Delta)^2$. The formula is therefore asymptotic: E6 measures the relative error as a function
of $N$ and finds it below $10^{-2}$ for $N \geq 24$ in all four cases.

## Real-space winding number

Let $Q = \sum_n \mathrm{sgn}(E_n)|n\rangle\langle n|$ (flat-band Hamiltonian) on the open chain. Chiral symmetry
implies $\Gamma Q\Gamma = -Q$, so $Q$ is off-diagonal in the sublattice basis with blocks $Q_{AB}$ and
$Q_{BA} = Q_{AB}^\dagger$. For a translation-invariant system, $Q_{AB}$ is the Fourier transform of
$q(k) = h(k)/|h(k)|$ and

$$\frac{1}{L'}\mathrm{Tr}'(Q_{BA}[X, Q_{AB}]) \to \frac{1}{2\pi}\int_{-\pi}^{\pi} q^*(k)\,i\partial_k q(k)\,dk
= -\frac{1}{2\pi}\oint d\arg q,$$

because $[X, \cdot]$ becomes $i\partial_k$ in momentum space and $q^*\partial_k q = i\,\partial_k\arg q$ for $|q| = 1$.
With $q = h/|h|$ winding clockwise, the right-hand side is $+\nu$. The trace is
restricted to the central half of the chain to avoid the edges. The clean chain gives $+1$ for $w > v$, as the
implementation confirms to $10^{-15}$ for $N = 200$. Corrections in a clean chain come from the
exponential tails of $Q$ (range of order $\xi$) reaching the trace region from the edges, so the error decreases
exponentially with $N$.

## Finite-size crossover with disorder

The real-space winding of a disordered chain measures whether the zero-energy log-amplitude
$S_n = \sum_{m<n}\ln|w_m/v_m|$ grows across the region that the trace samples. $S_n$ is a random walk with drift
$\mu = \xi_0^{-1}$ and variance $\sigma^2 = \mathrm{Var}\ln|w| + \mathrm{Var}\ln|v|$ per cell. The drift dominates
the spread after

$$N^* = \sigma^2/\mu^2$$

cells. For $N \lesssim N^*$ a sizeable fraction of realizations look locally trivial, even when the infinite chain
is topological. Using $G(y) = y(\ln^2|y| - 2\ln|y| + 2)$ (an antiderivative of $\ln^2|y|$),

$$\mathrm{Var}\ln|a + Wx| = \frac{G(a + W/2) - G(a - W/2)}{W} - \langle\ln|a + Wx|\rangle^2.$$

A Gaussian estimate for a trace region of $N/2$ cells puts the probability that $S$ decreases across it near
$\Phi(-\sqrt{N/2N^*})$, which is about one percent at $N = 10N^*$. This is used (before the runs, as a stated
criterion) to decide which runs test the large-$N$ limit: $|\langle\nu\rangle - 1| < 0.05$ for $N \geq 10N^*$. The
estimate is heuristic; E8 reports how well it describes the measured crossover.

## Effect of chiral-breaking disorder on the edge mode

With on-site energies $\epsilon_j$, first-order perturbation theory for the left edge state gives
$\delta E = \sum_n \epsilon_{A,n}|a_n|^2 = (1 - r^2)\sum_n \epsilon_{A,n} r^{2n}$. For $r = 1/2$ the edge site carries
75% of the weight, so the shift is of the order of $\epsilon_{A,0}$. The two edge states shift independently, and
the spectrum loses its $E \to -E$ symmetry.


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


# Additional figures

![Which region of the (v, w) plane is topological, and do two formulas for nu agree?](figures/phase_diagram.png)

![Does the edge-state decay length follow 1/ln(w/v) up to the critical point?](figures/localization_length.png)

# References

1. Su, W. P., Schrieffer, J. R., Heeger, A. J. (1979). *Solitons in Polyacetylene*. doi:10.1103/PhysRevLett.42.1698.
2. Zak, J. (1989). *Berry’s phase for energy bands in solids*. doi:10.1103/PhysRevLett.62.2747.
3. Asbóth, János K., Oroszlány, László, Pályi, András (2016). *A Short Course on Topological Insulators*. doi:10.1007/978-3-319-25607-8.
4. Mondragon-Shem, Ian, Hughes, Taylor L., Song, Juntao, Prodan, Emil (2014). *Topological Criticality in the Chiral-Symmetric AIII Class at Strong Disorder*. doi:10.1103/PhysRevLett.113.046802.
5. Ryu, Shinsei, Schnyder, Andreas P, Furusaki, Akira, Ludwig, Andreas W W (2010). *Topological insulators and superconductors: tenfold way and dimensional hierarchy*. doi:10.1088/1367-2630/12/6/065010.
6. Berry, Michael Victor (1984). *Quantal phase factors accompanying adiabatic changes*. doi:10.1098/rspa.1984.0023.
7. Hasan, M. Z., Kane, C. L. (2010). *Colloquium: Topological insulators*. doi:10.1103/RevModPhys.82.3045.
8. King-Smith, R. D., Vanderbilt, David (1993). *Theory of polarization of crystalline solids*. doi:10.1103/PhysRevB.47.1651.
9. Atala, Marcos, Aidelsburger, Monika, Barreiro, Julio T., Abanin, Dmitry, Kitagawa, Takuya, Demler, Eugene, Bloch, Immanuel (2013). *Direct measurement of the Zak phase in topological Bloch bands*. doi:10.1038/nphys2790.
10. Meier, Eric J., An, Fangzhao Alex, Dauphin, Alexandre, Maffei, Maria, Massignan, Pietro, Hughes, Taylor L., Gadway, Bryce (2018). *Observation of the topological Anderson insulator in disordered atomic wires*. doi:10.1126/science.aat3406.