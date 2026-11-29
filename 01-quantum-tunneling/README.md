# Quantum tunneling with wavepackets

Whenever I learned about tunneling it was done with plane waves: you fix an energy, match boundary
conditions and get a transmission coefficient $T(E)$. But an actual particle is a wavepacket with some spread in
energy, and I kept wondering what $T(E)$ means for something like that. I wanted to actually watch a packet hit a
barrier and see how the probability that ends up on the other side compares with $T(E)$. The double barrier made the
question more interesting, because its $T(E)$ has very sharp resonances where it reaches exactly one. Does a packet
sent in right at a resonance go through completely?

So I wrote a 1D time-dependent Schrodinger solver (split-operator with FFTs), a second independent one
(Crank-Nicolson) to check it, and an exact transfer-matrix code for $T(E)$, and compared all of them carefully.

![packet hitting a single barrier](figures/single_barrier_carpet.png)

The first result is that a packet does not transmit $T(E_0)$ at its central energy. It transmits the average of $T(E)$
over its energy distribution. Over 36 packets on three different barriers the simulation matched this average to
$1.2\times10^{-3}$, while $T(E_0)$ was off by up to five times more. This is easy to derive once you think about it, but I
hadn't thought about it before.

The resonance result surprised me more. At the second resonance of the double barrier $T = 1$, but a packet centred
exactly there only gets 12% through when its energy spread is about five times the resonance width. Making the packet
wider in space (so narrower in energy) brings this up, but even at $\sigma_E/\Gamma = 0.3$ it is only 80%. Physically this
means that whether you see a resonance at all depends on how monochromatic the thing you send in is. With
$l_0 = 1$ nm and the electron mass, my energy unit is 76 meV and the barriers are 76 and 152 meV, which is roughly the
range of band offsets in semiconductor heterostructures, so this is the kind of thing that matters for resonant
tunneling diodes.

![on-resonance transmission vs packet width](figures/bandwidth_resonance.png)

The part I liked most is the lifetime. The probability that gets stuck between the two barriers leaks out
exponentially, and the decay rate I measured (0.018540) agrees with the width of the resonance line in $T(E)$
(0.018596) to 0.3%. So the same number shows up as a line width in the stationary picture and as a decay rate in the
time-dependent picture, because both come from the same pole of the scattering amplitude.

![decay of the trapped probability](figures/resonance_decay.png)

Not everything went smoothly. With sharp barriers the split-operator method at my first time step created fake
probability at very high momentum, and my two transmission measurements disagreed by 10% until I figured out what was
happening and halved the time step. My first full run also failed four of my own checks, and all four turned out to be
mistakes in how I had set up the checks or the convergence tests, not in the physics. I wrote all of this up in
`writeup.md`, along with the convergence study and the rest of the numbers.

The physics background is in `theory.md` and the derivations the code depends on (free packet, barrier
transmission, transfer matrix, why a packet transmits the bandwidth average, resonance lifetime, the numerical
schemes and the absorbing boundary) are in `derivation.md`. `report/technical_report.pdf` has all of it in one
document. The code is in `src/`, with unit tests in `tests/` and independent cross-checks in `validation/`. The
notebook in `notebooks/` walks through the main calculations, and `interactive/interactive_lab.html` is a small
browser version you can play with (just open the file).

To rerun everything (about 35 minutes on one core, and the run is deterministic):

```bash
pip install -r requirements.txt
python src/run_all.py
pytest -q tests
python validation/check_independent.py
```

Units are $\hbar = m = 1$ throughout. All parameters are in `configs/default.json`.
