"""Unit tests for Project 06 (seconds)."""

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import interface  # noqa: E402
import lindblad as lb  # noqa: E402
import nonmarkov as nm  # noqa: E402


def rand_rho(rng, d, k):
    a = rng.standard_normal((d, k)) + 1j * rng.standard_normal((d, k))
    r = a @ a.conj().T
    return r / np.trace(r)


def test_vec_identity():
    rng = np.random.default_rng(0)
    A, X, B = (rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3)) for _ in range(3))
    assert np.allclose(lb.vec(A @ X @ B), np.kron(B.T, A) @ lb.vec(X))


def test_liouvillian_matches_matrix_rhs():
    rng = np.random.default_rng(1)
    H = rand_rho(rng, 3, 3)
    Ls = [rng.standard_normal((3, 3)) + 0j for _ in range(2)]
    X = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
    assert np.allclose(lb.unvec(lb.liouvillian(H, Ls, [0.3, 0.7]) @ lb.vec(X), 3), lb.rhs(X, H, Ls, [0.3, 0.7]))


def test_sigma_minus_lowers_excited_state():
    assert np.allclose(lb.SM @ lb.KET1, lb.KET0) and np.allclose(lb.SM @ lb.KET0, 0)


def test_unitary_limit():
    rng = np.random.default_rng(2)
    H = rand_rho(rng, 2, 2) * 3
    rho0 = rand_rho(rng, 2, 1)
    from scipy.linalg import expm
    r = lb.evolve(rho0, H, [lb.SM], [0.0], [0, 1.3])[-1]
    U = expm(-1j * H * 1.3)
    assert np.allclose(r, U @ rho0 @ U.conj().T, atol=1e-12)


def test_amplitude_damping_ground_state_is_fixed_point():
    r = lb.evolve(lb.ket2dm(lb.KET0), 0 * lb.I2, [lb.SM], [1.0], [0, 5.0])[-1]
    assert np.allclose(r, lb.ket2dm(lb.KET0))


def test_dephasing_keeps_populations():
    rho0 = lb.ket2dm(np.array([0.6, 0.8]))
    r = lb.evolve(rho0, 0 * lb.I2, [lb.SZ], [0.5], [0, 2.0])[-1]
    assert np.allclose(np.diag(r), np.diag(rho0)) and abs(r[0, 1]) == pytest.approx(0.48 * math.exp(-2.0), rel=1e-12)


def test_steady_state_thermal_detailed_balance():
    # emission rate g_down, absorption g_up: steady excited fraction g_up / (g_up + g_down)
    ss = lb.steady_state(-0.5 * lb.SZ, [lb.SM, lb.dag(lb.SM)], [1.0, 0.25])
    assert ss[1, 1].real == pytest.approx(0.2, rel=1e-12)


def test_entropy_and_purity_bounds():
    rng = np.random.default_rng(3)
    for k in (1, 2):
        r = rand_rho(rng, 2, k)
        assert 0.5 - 1e-12 <= lb.purity(r) <= 1 + 1e-12
        assert -1e-12 <= lb.entropy(r) <= math.log(2) + 1e-12
    assert lb.entropy(np.eye(2) / 2) == pytest.approx(math.log(2))


def test_entropy_refuses_non_physical_input():
    with pytest.raises(ValueError):
        lb.entropy(np.diag([1.2, -0.2]))


def test_partial_trace_product():
    a, b = np.diag([0.3, 0.7]).astype(complex), lb.ket2dm(np.array([0.6, 0.8j]))
    rho = np.kron(a, b)
    assert np.allclose(lb.partial_trace(rho, (2, 2), 0), a) and np.allclose(lb.partial_trace(rho, (2, 2), 1), b)


def test_partial_trace_unequal_dims():
    rng = np.random.default_rng(4)
    A, B = rand_rho(rng, 2, 2), rand_rho(rng, 3, 3)
    assert np.allclose(lb.partial_trace(np.kron(A, B), (2, 3), 1), B)


def test_concurrence_known_states():
    phi = np.array([1, 0, 0, 1]) / math.sqrt(2)
    assert lb.concurrence(lb.ket2dm(phi)) == pytest.approx(1.0, abs=1e-8)
    assert lb.concurrence(np.eye(4) / 4) == pytest.approx(0.0, abs=1e-12)
    for p in (0.2, 0.5, 0.9):
        w = p * lb.ket2dm(phi) + (1 - p) * np.eye(4) / 4
        assert lb.concurrence(w) == pytest.approx(max(0, (3 * p - 1) / 2), abs=1e-8)


def test_choi_of_identity_and_transpose():
    E_id = np.eye(4, dtype=complex)
    assert lb.channel_diagnostics(E_id, 2)["choi_min_eig"] == pytest.approx(0, abs=1e-14)
    # transposition is positive but not completely positive: Choi = swap, eigenvalue -1
    T = np.zeros((4, 4), complex)
    for i in range(2):
        for j in range(2):
            Eij = np.zeros((2, 2)); Eij[i, j] = 1
            T[:, lb.vec(Eij).argmax()] = lb.vec(Eij.T)
    assert lb.channel_diagnostics(T, 2)["choi_min_eig"] == pytest.approx(-1.0)


def test_kraus_from_choi_raises_for_non_cp():
    with pytest.raises(ValueError):
        lb.kraus_from_choi(np.diag([1.0, -0.5, 0.2, 0.3]).astype(complex), 2)


def test_rk4_matches_expm():
    rho0 = lb.ket2dm(lb.KET1)
    H = 0.5 * lb.SX
    a = lb.evolve(rho0, H, [lb.SM], [0.3], [0, 2.0])[-1]
    b = lb.evolve_rk4(rho0, H, [lb.SM], [0.3], 2.0, 400)[-1]
    assert np.max(np.abs(a - b)) < 1e-9


def test_nonmarkov_markov_limit():
    # lambda >> gamma0: G(t) -> exp(-gamma0 t / 2) after the short memory time
    t = np.array([5.0])
    assert abs(nm.G(t, 1.0, 1000.0)[0] - math.exp(-2.5)) < 1e-3


def test_gdot_analytic():
    t = np.linspace(0.1, 5, 50)
    h = 1e-6
    for g0, lam in ((1.0, 10.0), (1.0, 0.2)):
        fd = (nm.G(t + h, g0, lam) - nm.G(t - h, g0, lam)) / (2 * h)
        assert np.max(np.abs(nm.Gdot(t, g0, lam) - fd)) < 1e-7


def test_exact_map_is_linear_and_trace_preserving():
    t = np.array([0.0, 1.0, 3.0])
    E = nm.channel(2.0, 1.0, 0.2)
    assert lb.channel_diagnostics(E, 2)["trace_preservation_error"] < 1e-14
    r = nm.exact_map(np.array([[0.4, 0.1], [0.1, 0.6]], complex), t, 1.0, 0.2)
    assert np.allclose(np.trace(r, axis1=1, axis2=2), 1)


def test_interface_contract():
    r = interface.evolve(lb.ket2dm(lb.KET1), np.zeros((2, 2)), lb.SM[None], np.array([1.0]), np.linspace(0, 1, 3))
    assert r.shape == (3, 2, 2)
    assert float(interface.concurrence(np.eye(4) / 4)) == 0.0
