import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from crank_nicolson import CrankNicolson  # noqa: E402
from split_operator import SplitOperator  # noqa: E402
from stationary import packet_average, transmission_rect, transmission_tmm  # noqa: E402
from wavepacket import current, energy, free_gaussian, gaussian, make_grid, norm, rect_barrier  # noqa: E402

X, K, DX = make_grid(2048, 200.0)


@pytest.mark.parametrize("e", [0.05, 0.4, 0.999999, 1.0, 1.3, 2.7])
def test_tmm_matches_analytic_rectangular_barrier(e):
    assert transmission_tmm(e, [-0.5, 0.5], [1.0])[0] == pytest.approx(transmission_rect(e, 1.0, 1.0)[0], rel=1e-6)


def test_tmm_probability_bounds_and_resonance_above_barrier():
    e = np.linspace(0.01, 5, 500)
    t = transmission_tmm(e, [-1, 1], [1.0])
    assert np.all((t > 0) & (t <= 1 + 1e-12))
    kp = np.pi / 2.0  # sin(k' a) = 0 -> perfect transmission at E = V0 + (n pi/a)^2 / 2
    assert transmission_tmm(1.0 + kp**2 / 2, [-1, 1], [1.0])[0] == pytest.approx(1.0, abs=1e-10)


def test_split_operator_free_evolution_exact_and_unitary():
    psi = SplitOperator(X, np.zeros_like(X), 0.05).evolve(gaussian(X, -20, 3, 1.0), 400)
    assert np.sqrt(np.sum(np.abs(psi - free_gaussian(X, -20, 3, 1.0, 20.0)) ** 2) * DX) < 1e-10
    assert abs(norm(psi, DX) - 1) < 1e-12


def test_crank_nicolson_unitary_and_energy_conserving():
    v = rect_barrier(X, 1.0, 2.0)
    cn = CrankNicolson(X, v, 0.02)
    psi0 = gaussian(X, -20, 3, 1.2)
    e0 = cn.energy(psi0, DX)
    psi = cn.evolve(psi0, 500)
    assert abs(norm(psi, DX) - 1) < 1e-10 and abs(cn.energy(psi, DX) - e0) < 1e-10


def test_continuity_equation_free_packet():
    psi0 = gaussian(X, 0, 3, 1.0)
    dt = 1e-3
    so = SplitOperator(X, np.zeros_like(X), dt)
    psi1 = so.step(psi0)
    drho = (np.abs(psi1) ** 2 - np.abs(psi0) ** 2) / dt
    jm = current(so.step(psi0) * 0 + (psi0 + psi1) / 2, K)
    djdx = np.real(np.fft.ifft(1j * K * np.fft.fft(jm)))
    assert np.max(np.abs(drho + djdx)) < 1e-6


def test_energy_of_gaussian():
    assert energy(gaussian(X, 0, 3, 1.5), K, np.zeros_like(X), DX) == pytest.approx(0.5 * (1.5**2 + 1 / 36), rel=1e-10)


def test_packet_average_reduces_to_stationary_for_narrow_bandwidth():
    t = lambda e: transmission_rect(e, 1.0, 1.0)  # noqa: E731
    assert packet_average(1.3, 2000.0, t) == pytest.approx(t(1.3**2 / 2)[0], rel=1e-4)
