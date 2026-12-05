# Topology in the SSH chain

The Su-Schrieffer-Heeger model is a 1D chain where the hopping alternates between $v$ inside a unit cell and $w$
between cells. It's usually the first example of a topological insulator, and the strange thing about it is that the
bulk bands for $v < w$ and $v > w$ are exactly the same, but only one of the two phases has zero-energy states at the
ends of an open chain. I had read about winding numbers and Zak phases but wanted to actually compute everything
myself and see which statements are exact, which depend on conventions, and what happens when the chain is
disordered.

![phase diagram](figures/phase_diagram.png)

Everything here is exact diagonalization of the Bloch Hamiltonian and of finite chains. I computed the winding
number in two different ways, and they agree with $\nu = \Theta(w - v)$ everywhere on the phase diagram. The
bulk-boundary correspondence came out exactly: open chains have two zero modes exactly when $\nu = 1$, with no
exceptions over 201 values of $v$. The edge state lives only on one sublattice, has exactly the form $(-v/w)^n$, and its
localization length matches $1/\ln(w/v)$ to $4\times10^{-9}$ up to $v/w = 0.98$.

![edge states](figures/edge_states.png)

What surprised me was the Zak phase. I had thought of it as the invariant of this model, but its absolute value
changes with the choice of unit cell (by $\pi$) and with where you put the second site inside the cell (by $\pi d$).
Only its quantization and the difference of $\pi$ between the two phases are physical. The winding number turned out to
be the cleaner quantity.

Then I added disorder of two kinds with the same strength. Random hoppings keep chiral symmetry, and the edge modes
stay at zero energy to round-off. Random on-site energies break chiral symmetry and push the edge modes away from zero
right away. So the protection really comes from the symmetry, not from the chain being periodic.

![hopping vs on-site disorder](figures/disorder_spectra.png)

The part that took me the longest was strong hopping disorder. In a 60-cell chain the average real-space winding drops
to 0.46, which looks like the topological phase is destroyed. But it climbs back towards one as the chain gets longer,
and the curves for two disorder strengths fall on top of each other when I plot them against $N/N^*$, where $N^*$ is a
crossover length I derived with a random-walk argument. So it's a finite-size crossover, not a phase transition, at
least for the kind of disorder I used.

![winding vs N/N*](figures/disorder_winding.png)

Physically, the edge states are fixed by a property of the bulk (how $h(k)$ winds around zero), not by what happens at
the edge, and anything that keeps chiral symmetry and doesn't close the gap can't remove them. The model isn't only a
toy either: the Zak phase of an SSH-type lattice has been measured with cold atoms (Atala et al. 2013), and a
disorder-driven topological transition has been seen in atomic wires (Meier et al. 2018).

My first full run failed one of my statistical checks by a little (0.0526 against a threshold of 0.05). The check simply
didn't have enough samples, so I increased them, deciding the number before rerunning, and kept the threshold the same.
That, the choices I made after a dry run, and all the other numbers are in `writeup.md`.

`theory.md` has the background (the model, chiral symmetry, winding number, Zak phase, edge states, disorder) and
`derivation.md` has the derivations the code uses, including the Wilson loop and its conventions, the edge-state
splitting, the real-space winding number and the disorder crossover. `report/technical_report.pdf` combines
everything. The code is in `src/` (`ssh.py` is the model), tests in `tests/`, independent cross-checks in `validation/`,
a notebook in `notebooks/`, and `interactive/interactive_lab.html` is a small browser demo.

To rerun everything (about 10 minutes on one core, with fixed random seeds):

```bash
pip install -r requirements.txt
python src/run_all.py
pytest -q tests
python validation/check_independent.py
```
