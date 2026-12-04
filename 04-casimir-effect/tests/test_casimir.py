import math
import sys
from pathlib import Path

import mpmath as mp
import numpy as np
import pytest
from scipy.integrate import quad

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import casimir as cs  # noqa: E402
import experiments as ex  # noqa: E402


def dirichlet_identity(a, eps):
    """(pi/2a) sum n q^n = (pi/2a) q/(1-q)^2 = pi / (8 a sinh^2(pi eps / 2a)), minus a/(2 pi eps^2)."""
    with mp.workdps(50):
        x = mp.pi * eps / (2 * a)
        return float(mp.pi / (8 * a * mp.sinh(x) ** 2) - a / (2 * mp.pi * mp.mpf(eps) ** 2))


@pytest.mark.parametrize("bc", cs.BCS)
def test_spectrum_matches_finite_differences(bc):
    k_fd = ex.fd_laplacian_modes(1.3, 1600, bc, 4)
    assert np.max(np.abs(k_fd / cs.mode_frequencies(1.3, 4, bc) - 1)) < 1e-4


@pytest.mark.parametrize("bc", cs.BCS)
def test_mode_shapes_satisfy_boundary_conditions(bc):
    a, x = 2.0, np.linspace(0, 2.0, 20001)
    for n in range(3):
        u = cs.mode_shape(x, a, n, bc)
        du = np.gradient(u, x)
        assert abs(np.trapezoid(u * u, x) - 1) < 1e-6
        if bc == "dirichlet":
            assert abs(u[0]) < 1e-12 and abs(u[-1]) < 1e-12
        if bc == "neumann":
            assert abs(du[0]) < 1e-2 and abs(du[-1]) < 1e-2
        if bc == "mixed":
            assert abs(u[0]) < 1e-12 and abs(du[-1]) < 1e-2
        if bc == "periodic":
            assert abs(u[0] - u[-1]) < 1e-12


def test_truncated_sum_is_arithmetic_series():
    assert cs.truncated_energy(1.0, 1000, "dirichlet") == pytest.approx(math.pi / 2 * 1000 * 1001 / 2, rel=1e-14)


@pytest.mark.parametrize("a,eps", [(1.0, 0.2), (2.5, 0.1), (0.7, 0.03)])
def test_regulated_sum_matches_identity(a, eps):
    want = dirichlet_identity(a, eps)
    assert cs.energy_difference(a, eps, "dirichlet", "exp", 40) == pytest.approx(want, rel=1e-13)
    assert cs.energy_difference(a, eps, "dirichlet", "exp", None) == pytest.approx(want, abs=1e-12 * a / eps**2)


def test_continuum_integrals():
    assert cs._continuum_integral("exp", None) == pytest.approx(0.5, rel=1e-13)
    assert cs._continuum_integral("gauss", None) == pytest.approx(0.25, rel=1e-13)
    assert float(cs._continuum_integral("sharp", 30)) == pytest.approx(0.25, rel=1e-25)


def test_scaling_relation():
    d1 = cs.energy_difference(1.0, 0.07, "mixed", "exp", 30)
    d3 = cs.energy_difference(3.0, 0.21, "mixed", "exp", 30)
    assert d3 == pytest.approx(d1 / 3, rel=1e-13)


@pytest.mark.parametrize("bc", ["dirichlet", "mixed", "periodic"])
@pytest.mark.parametrize("reg", ["exp", "gauss"])
def test_force_matches_finite_difference(bc, reg):
    assert cs.force(1.4, 0.06, bc, reg, 30) == pytest.approx(cs.force_fd(1.4, 0.06, bc, reg, 30), rel=1e-9)


def test_zeta_values():
    assert cs.zeta_energy(1.0, "dirichlet") == pytest.approx(-math.pi / 24, rel=1e-14)
    assert cs.zeta_energy(1.0, "mixed") == pytest.approx(math.pi / 48, rel=1e-14)
    assert cs.zeta_energy(2.0, "periodic") == pytest.approx(-math.pi / 12, rel=1e-14)


def test_euler_maclaurin_reproduces_regulated_sum():
    em = cs.euler_maclaurin(1.0, 0.05, "dirichlet", "exp", order=4)
    assert em["total"] == pytest.approx(cs.energy_difference(1.0, 0.05, "dirichlet", "exp", 30), rel=1e-9)
    b2 = next(t["value"] for t in em["terms"] if t["k"] == 2)
    assert b2 == pytest.approx(-math.pi / 24, rel=1e-12)  # the regulator-independent term


def test_sharp_cutoff_has_no_mode_derivative():
    with pytest.raises(ValueError):
        cs.force(1.0, 0.01, "dirichlet", "sharp")


def test_richardson_removes_eps_squared():
    val, raw = cs.richardson(0.05, lambda e: cs.energy_difference(1.0, e, "dirichlet", "exp", 30))
    assert abs(raw[0] + math.pi / 24) > 1e-4
    assert abs(val + math.pi / 24) < 1e-10


def test_em_inner_integral_by_quadrature():
    for kap, eps in ((0.0, 0.1), (3.0, 0.05), (10.0, 0.2)):
        q = quad(lambda w: w * w * math.exp(-eps * w), kap, np.inf, epsrel=1e-13)[0]
        assert cs.em_inner(kap, eps) == pytest.approx(q, rel=1e-11)


def test_em_sum_against_polylog_closed_form():
    """sum' over n of exp(-eps k_n) times a quadratic in k_n has a closed form in q = exp(-eps pi/a)."""
    a, eps = 1.0, 0.08
    with mp.workdps(50):
        q, c, e = mp.exp(-mp.mpf(eps) * mp.pi / a), mp.pi / a, mp.mpf(eps)
        s0, s1, s2 = 1 / (1 - q), q / (1 - q) ** 2, q * (1 + q) / (1 - q) ** 3
        total = (c**2 * s2 / e + 2 * c * s1 / e**2 + 2 * s0 / e**3 - 1 / e**3) / (2 * mp.pi)
        ref = 3 * a / (mp.pi**2 * e**4)
        want = float(total - ref)
    assert cs.em_energy_difference(a, eps, 40) == pytest.approx(want, rel=1e-20 + 1e-13)


def test_em_pressure_is_energy_derivative():
    a, eps, h = 1.0, 0.05, 1e-4
    e = [cs.em_energy_difference(a * (1 + k * h), eps * 1.0, 40) for k in (-2, -1, 1, 2)]
    p_fd = -(e[0] - 8 * e[1] + 8 * e[2] - e[3]) / (12 * h * a)
    assert cs.em_pressure(a, eps, 40) == pytest.approx(p_fd, rel=1e-8)
