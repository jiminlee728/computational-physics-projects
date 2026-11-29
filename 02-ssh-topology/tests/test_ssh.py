import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import interface  # noqa: E402
from ssh import (bloch_h, chiral_operator, edge_state_analytic, left_edge_state, open_hamiltonian,  # noqa: E402
                 periodic_hamiltonian, real_space_winding, splitting_prediction, winding_integral, winding_phase,
                 zak_phase)


@pytest.mark.parametrize("v,w", [(0.3, 1.0), (1.0, 0.3), (0.7, 1.2), (2.0, 0.5)])
def test_bloch_matrix_eigenvalues(v, w):
    for k in np.linspace(-np.pi, np.pi, 7):
        e = np.linalg.eigvalsh(bloch_h(k, v, w))
        assert e == pytest.approx(interface.bloch_energies(np.array([k]), v, w)[0], abs=1e-12)


def test_bands_limits():
    assert interface.bloch_energies(np.array([np.pi]), 1.0, 1.0)[0] == pytest.approx([0, 0], abs=1e-12)
    assert interface.bloch_energies(np.array([0.3]), 0.0, 1.0)[0] == pytest.approx([-1, 1])  # flat bands at v = 0


@pytest.mark.parametrize("v,w,nu", [(0.5, 1.0, 1), (1.0, 0.5, 0), (0.0, 1.0, 1), (1.4, 1.5, 1), (1.6, 1.5, 0)])
def test_winding_formulas_agree(v, w, nu):
    assert winding_phase(v, w) == pytest.approx(nu, abs=1e-9)
    assert winding_integral(v, w) == pytest.approx(nu, abs=1e-9)
    assert interface.winding_number(v, w) == nu


def test_open_chain_is_chiral_and_has_edge_modes():
    h = open_hamiltonian(20, 0.4, 1.0)
    g = chiral_operator(20)
    assert np.abs(g @ h + h @ g).max() == 0
    e = np.sort(interface.open_chain_energies(20, 0.4, 1.0))
    assert e + e[::-1] == pytest.approx(np.zeros(40), abs=1e-12)
    assert np.sum(np.abs(e) < 1e-6) == 2
    assert np.sum(np.abs(interface.open_chain_energies(20, 1.0, 0.4)) < 1e-6) == 0


def test_edge_state_is_exact_zero_mode_of_semi_infinite_chain():
    psi = edge_state_analytic(60, 0.5, 1.0)
    assert np.abs(open_hamiltonian(60, 0.5, 1.0) @ psi).max() < 1e-15
    left, _ = left_edge_state(open_hamiltonian(60, 0.5, 1.0))
    assert abs(left @ psi) == pytest.approx(1, abs=1e-12)


def test_splitting_formula_asymptotic():
    e = np.sort(np.abs(interface.open_chain_energies(30, 0.6, 1.0)))[0]
    assert e == pytest.approx(splitting_prediction(30, 0.6, 1.0), rel=1e-3)


def test_zak_phase_values_and_gauge():
    assert abs(zak_phase(0.5, 1.0, 64)) == pytest.approx(np.pi, abs=1e-12)
    assert zak_phase(1.5, 1.0, 64) == pytest.approx(0, abs=1e-12)
    assert np.cos(zak_phase(0.5, 1.0, 64, gauge_seed=1)) == pytest.approx(-1, abs=1e-12)


def test_pbc_spectrum_has_no_zero_modes_in_either_phase():
    for v in (0.4, 1.6):
        assert np.abs(np.linalg.eigvalsh(periodic_hamiltonian(30, v, 1.0))).min() > 0.3


def test_real_space_winding_clean():
    assert real_space_winding(open_hamiltonian(100, 0.5, 1.0), 100) == pytest.approx(1, abs=1e-6)
    assert real_space_winding(open_hamiltonian(100, 1.0, 0.5), 100) == pytest.approx(0, abs=1e-6)
