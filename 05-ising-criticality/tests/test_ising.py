"""Unit tests for Project 05 (fast: seconds)."""

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import exact  # noqa: E402
import experiments as ex  # noqa: E402
import interface  # noqa: E402
import ising  # noqa: E402
import rg  # noqa: E402
import stats  # noqa: E402


def brute_energy(s, h=0.0):
    L = s.shape[0]
    return -sum(s[i, j] * (s[(i + 1) % L, j] + s[i, (j + 1) % L]) for i in range(L) for j in range(L)) - h * s.sum()


def test_energy_matches_bond_count():
    rng = np.random.default_rng(1)
    for L in (2, 3, 5, 8):
        s = rng.choice(np.array([-1, 1], np.int8), (L, L))
        assert ising.energy(s, 0.3) == pytest.approx(brute_energy(s, 0.3))
    assert ising.energy(np.ones((6, 6), np.int8)) == -72


def test_exact_ground_state_and_high_T():
    e, m = exact.enumerate_states(3)
    assert len(e) == 512 and e.min() == -18 and abs(m).max() == 9
    th = exact.thermodynamics(e, m, 9, 1e3)
    # independent spins: <M^2> = N, <M^4> = 3N^2 - 2N, so U = 2/(3N) (not 0 at finite N)
    assert abs(th["e"]) < 0.01 and th["binder"] == pytest.approx(2 / 27, abs=1e-3)


def test_exact_two_by_two_partition_function():
    # 2x2 periodic: each bond counted twice, E in {-8, 0, 8}; Z = 2 e^{8K} + 12 + 2 e^{-8K}
    e, m = exact.enumerate_states(2)
    K = 0.37
    z = np.exp(-K * 0 + K * -e).sum()
    assert z == pytest.approx(2 * math.exp(8 * K) + 12 + 2 * math.exp(-8 * K))


def test_onsager_known_values():
    assert exact.onsager_energy(exact.TC) == pytest.approx(-math.sqrt(2), rel=1e-9)
    assert exact.yang_magnetization(1.0) == pytest.approx((1 - math.sinh(2) ** -4) ** 0.125)
    assert exact.yang_magnetization(3.0) == 0.0


def test_wolff_requires_zero_field():
    with pytest.raises(ValueError):
        ising.simulate(4, 2.0, "wolff", 1, 1, 1, h=0.1)


def test_seed_reproducible_and_seeds_differ():
    a = ising.simulate(8, 2.5, "metropolis", 10, 200, 5)
    b = ising.simulate(8, 2.5, "metropolis", 10, 200, 5)
    c = ising.simulate(8, 2.5, "metropolis", 10, 200, 6)
    assert np.array_equal(a["e"], b["e"]) and not np.array_equal(a["e"], c["e"])


def test_cold_start_low_T_stays_ordered():
    r = ising.simulate(16, 1.0, "metropolis", 0, 200, 3, start="cold")
    assert r["m"].mean() > 0.99 and r["m"].min() > 0.95  # rare single flips (rate ~ e^-8 per site) are allowed


@pytest.mark.parametrize("algo", ["metropolis", "wolff"])
def test_small_lattice_vs_exact(algo):
    e, m = exact.enumerate_states(3)
    T = 2.4
    th = exact.thermodynamics(e, m, 9, T)
    r = ising.simulate(3, T, algo, 500, 100000, 7)
    sb = stats.blocks(r["e"], 50)
    assert abs(r["e"].mean() - th["e"]) < 5 * sb.std(ddof=1) / math.sqrt(50)


def test_metropolis_field_shifts_magnetization():
    r = ising.simulate(8, 3.0, "metropolis", 200, 2000, 2, h=0.5)
    assert r["m"].mean() > 0.3


def test_wolff_sweep_flips_about_n_spins():
    r = ising.simulate(32, exact.TC, "wolff", 200, 500, 4)
    assert 0.3 < r["flipped"].mean() / 32**2 < 3.0


def test_tau_int_of_ar1_process():
    rng = np.random.default_rng(0)
    phi, n = 0.8, 400000
    x = np.empty(n)
    x[0] = 0
    eps = rng.standard_normal(n)
    for i in range(1, n):
        x[i] = phi * x[i - 1] + eps[i]
    tau, _ = stats.tau_int(x)
    assert tau == pytest.approx(0.5 * (1 + phi) / (1 - phi), rel=0.05)  # = 4.5


def test_jackknife_of_linear_function_is_standard_error():
    rng = np.random.default_rng(1)
    b = rng.standard_normal((50, 1))
    val, err = stats.jackknife({"x": b[:, 0]}, lambda m: 2 * m["x"])
    assert val == pytest.approx(2 * b.mean()) and err == pytest.approx(2 * b.std(ddof=1) / math.sqrt(50))


def test_reweighting_identity_and_exact():
    e, m = exact.enumerate_states(3)
    # draw exact samples at beta0 and reweight to beta1: compare with exact <e> at beta1
    rng = np.random.default_rng(3)
    T0, T1 = 2.5, 2.4
    p = exact.state_probabilities(3, T0)
    idx = rng.choice(len(p), size=400000, p=p)
    E, M = e[idx], m[idx]
    S = ex.rw_block_sums(E, M, 1 / T0, 1 / T1, 40)
    jk = ex.jackknife_derived(S, 9, 1 / T1)
    th = exact.thermodynamics(e, m, 9, T1)
    assert abs(jk["e"][0] - th["e"]) < 4 * jk["e"][1]
    assert abs(jk["binder"][0] - th["binder"]) < 4 * jk["binder"][1]


def test_block_majority_and_ties():
    rng = np.random.default_rng(0)
    s = np.ones((4, 4), np.int8)
    s[0, 0] = -1
    assert np.all(rg.block(s, rng) == 1)
    tie = np.array([[1, -1], [-1, 1]], np.int8)
    seen = {int(rg.block(tie, rng)[0, 0]) for _ in range(50)}
    assert seen == {-1, 1}


def test_observables_ordered_state():
    o = rg.observables(np.ones((8, 8), np.int8))
    assert np.allclose(o, [1, 1, 1, 1])


def test_interface_contract():
    r = interface.sample(4, 2.5, 10, 100, 1)
    assert len(r["energy"]) == 100 and len(r["magnetization"]) == 100
    assert all(-2 <= x <= 2 for x in r["energy"])
