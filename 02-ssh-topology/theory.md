# Theory: topology of the Su-Schrieffer-Heeger chain

## 1. The model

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

## 2. Bloch Hamiltonian and bands

With periodic boundary conditions, translation by one cell is a symmetry, and Bloch's theorem reduces $H$ to a
$2\times2$ matrix for each crystal momentum $k \in [-\pi, \pi)$:

$$H(k) = \begin{pmatrix} 0 & h(k) \\ h^*(k) & 0 \end{pmatrix}, \qquad h(k) = v + w e^{-ik}.$$

Writing $H(k) = d_x(k)\sigma_x + d_y(k)\sigma_y$ with $d_x = v + w\cos k$ and $d_y = w\sin k$, the energies are

$$E_\pm(k) = \pm|d(k)| = \pm\sqrt{v^2 + w^2 + 2vw\cos k}.$$

The two bands are mirror images about $E = 0$. The direct gap is smallest at $k = \pi$, where $|d| = |v - w|$, so
the gap is $\Delta = 2|v - w|$. It closes only at $v = w$, where the chain is uniform and the spectrum is that of
a monatomic chain folded into a two-site cell.

## 3. Chiral symmetry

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

## 4. Winding number

As $k$ runs once around the Brillouin zone, $d(k)$ traces a circle of radius $w$ centred at $(v, 0)$. If $w > v$
the circle encloses the origin; if $w < v$ it does not. The number of times $d(k)$ winds around the origin,

$$\nu = \frac{1}{2\pi}\oint d\phi(k), \qquad \phi = \arg(d_x + i d_y),$$

is an integer that cannot change unless $d(k)$ passes through the origin, which is exactly the gap closing. For
the SSH chain $\nu = 1$ for $w > v$ (topological phase) and $\nu = 0$ for $w < v$ (trivial phase). The two phases
have identical bulk spectra when $v$ and $w$ are exchanged, so no measurement of the bulk energies alone can tell
them apart.

The statement that $\nu$ is a topological invariant requires chiral symmetry. A $\sigma_z$ term (for example a
staggered on-site potential) lets $d(k)$ leave the plane and the loop can be contracted without closing the gap.

## 5. Zak phase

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

## 6. Bulk-boundary correspondence and edge states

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

## 7. Disorder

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

## 8. What I wanted to find out

1. How do the bands and the gap depend on $v/w$, and where does the gap close?
2. Do two independent formulas give the same winding number across the $(v, w)$ plane?
3. Which properties of the Zak phase are physical and which are conventions?
4. How do open and periodic spectra differ through the transition, and do zero modes appear exactly when $\nu = 1$?
5. Do the edge states have the predicted shape, sublattice polarization and localization length?
6. How large is the finite-size splitting, and is the closed-form prediction accurate?
7. Which kind of disorder removes the zero-energy edge modes, and does strong chiral disorder destroy the
   topological phase or only cause a finite-size effect?
8. Are the Hamiltonians Hermitian, and does the real-space invariant converge with chain length?
