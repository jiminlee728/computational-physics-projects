# Computational physics projects

This is where I'm putting the numerical physics projects I've been working on as an undergrad. So far there are six:
quantum mechanics, condensed matter, general relativity, quantum field theory, statistical physics and open quantum
systems. The idea in each one is the same. I
take something that is normally taught through a closed-form result, simulate it directly, and check how far the
textbook picture actually holds and where it breaks. I tried to compare every numerical result with an exact or
independent calculation, and I also wrote down what went wrong along the way, not just the final numbers.

<p align="center">
  <img src="01-quantum-tunneling/figures/bandwidth_resonance.png" width="32%">
  <img src="02-ssh-topology/figures/phase_diagram.png" width="32%">
  <img src="03-schwarzschild-geodesics/figures/lensing_image.png" width="32%">
</p>
<p align="center">
  <img src="04-casimir-effect/figures/cutoff_convergence.png" width="32%">
  <img src="05-ising-criticality/figures/binder_crossing.png" width="32%">
  <img src="06-open-quantum-systems/figures/entanglement.png" width="32%">
</p>

[01-quantum-tunneling](01-quantum-tunneling/) is about wavepackets hitting single and double barriers. The main thing I
found is that a packet transmits the energy average of $T(E)$, not $T$ at its central energy. Because of that, a packet
sent in exactly at a resonance where $T = 1$ can get as little as 12% through. The probability trapped between the
barriers also decays at a rate that matches the resonance width to 0.3%.

[02-ssh-topology](02-ssh-topology/) looks at the Su-Schrieffer-Heeger chain, where the two phases have identical bands but
only one has edge states. I checked the winding number, the edge states and the bulk-boundary correspondence
numerically. I found that the Zak phase depends on conventions, and that disorder only kills the edge modes when it
breaks chiral symmetry. Strong disorder that keeps the symmetry turns out to give a finite-size crossover rather than a
real transition.

[03-schwarzschild-geodesics](03-schwarzschild-geodesics/) integrates orbits and light rays around a black hole. It
reproduces Mercury's $42.98''$ per century and the $1.75''$ bending at the edge of the Sun, and follows both effects into
the strong field: zoom-whirl orbits near the ISCO, the logarithmic divergence of the bending near the photon sphere,
exact lensing, and a particle falling through the horizon in Eddington-Finkelstein coordinates.

[04-casimir-effect](04-casimir-effect/) asks how a divergent zero-point energy produces a finite force. The bare mode
sum of a field between plates diverges; the difference from a continuum with the same regulator does not, and it
converges to $-\pi/24a$ as the regulator is removed for exponential and Gaussian cutoffs, but not for a sharp one. The
same mode-by-mode calculation for the electromagnetic field gives the Casimir pressure $-\pi^2\hbar c/240a^4$ to
$3\times10^{-10}$, about $-1.3$ mPa at 1 µm.

[05-ising-criticality](05-ising-criticality/) simulates the 2D Ising model with Metropolis and Wolff updates up to
$128\times128$. Binder crossings give $T_c = 2.2668 \pm 0.0009$ (exact 2.26919), finite-size scaling gives
$\gamma/\nu = 1.7519 \pm 0.0019$ and $\beta/\nu = 0.1243 \pm 0.0012$, and block-spin RG finds the fixed point at 2.2690 with
$\nu \approx 1.00$. An exact analysis of small lattices showed that a fixed-order Metropolis sweep is not ergodic at zero
field, which is why the sampler picks sites at random.

[06-open-quantum-systems](06-open-quantum-systems/) solves the Lindblad master equation for one and two qubits:
$T_1$ and $T_2$ decay, damped Rabi oscillations, entanglement sudden death at $t = \ln 2/\gamma$, and complete positivity
checked on the map itself rather than on states. A reservoir with memory shows population revivals and intermediate
maps that are not completely positive, which no Lindblad equation can produce.

Each project folder has a README with the story of the project and `writeup.md` with all the details and numbers.
The physics background is in `theory.md` and the derivations in `derivation.md`, and there's a PDF in `report/` that
puts it all together. The code is in `src/` (`run_all.py` reruns everything), tests in `tests/`, cross-checks that
don't use my main code in `validation/`, the output data in `results/` and `figures/`, a notebook, and a small
interactive HTML page. Each project runs on its own with Python 3.12, NumPy, SciPy and Matplotlib:

```bash
cd 03-schwarzschild-geodesics
pip install -r requirements.txt
python src/run_all.py
pytest -q tests
python validation/check_independent.py
```

The full runs take about 35 minutes for 01, 10 minutes for 02 and 30 seconds for 03 on one core, and about 50 seconds
for 04, 35 minutes for 05 and 20 seconds for 06 on two cores. 05 also needs Numba, and 06 uses QuTiP for one
comparison.
