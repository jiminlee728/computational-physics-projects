import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import interface  # noqa: E402
from geodesics import (ang_mom, bound_orbit, christoffel, circular_el, circular_orbit, closest_approach,  # noqa: E402
                       deflection, energy, epicyclic_frequency, geodesic_rhs, infall_cycloid, integrate, norm,
                       null_state, phi_integral, precession, precession_weak_field, v_eff_timelike)


def test_christoffel_symbols_from_metric_derivatives():
    """Gamma^r_tt = (1/2) f f' etc. checked by finite differences of the metric functions."""
    m, r, h = 1.3, 7.1, 1e-6
    f = lambda x: 1 - 2 * m / x  # noqa: E731
    fp = (f(r + h) - f(r - h)) / (2 * h)
    g = christoffel(r, m)
    assert g[("r", "t", "t")] == pytest.approx(0.5 * f(r) * fp, rel=1e-8)
    assert g[("t", "t", "r")] == pytest.approx(0.5 * fp / f(r), rel=1e-8)
    assert g[("r", "r", "r")] == pytest.approx(-0.5 * fp / f(r), rel=1e-8)
    assert g[("r", "phi", "phi")] == pytest.approx(-r * f(r))


def test_flat_space_limit_is_a_straight_line():
    y = np.array([0, 50.0, 0, 1.0, -0.6, 0.8 * 3 / 50**2 * 50 / 3])
    _, ys, _ = integrate(y, 1e-12, 60, 61)
    x, yy = ys[:, 1] * np.cos(ys[:, 2]), ys[:, 1] * np.sin(ys[:, 2])
    a, b = np.polyfit(x, yy, 1)
    assert np.abs(yy - (a * x + b)).max() < 1e-8


def test_circular_orbit_constants():
    e, el = circular_el(6.0, 1.0)
    assert e == pytest.approx(np.sqrt(8 / 9))
    assert el == pytest.approx(2 * np.sqrt(3))
    assert epicyclic_frequency(6.0, 1.0) == 0


def test_circular_orbit_stays_circular_and_normalized():
    y0 = circular_orbit(9.0, 1.0)
    assert norm(y0, 1.0) == pytest.approx(-1)
    _, ys, _ = integrate(y0, 1.0, 2000, 101)
    assert np.abs(ys[:, 1] - 9).max() < 1e-8


def test_bound_orbit_turning_points():
    e, el = bound_orbit(8.0, 20.0, 1.0)
    assert v_eff_timelike(np.array([8.0, 20.0]), el, 1.0) == pytest.approx([e * e, e * e])


def test_precession_limits():
    assert precession(1e4, 3e4, 1.0) / precession_weak_field(1e4, 3e4, 1.0) == pytest.approx(1, abs=1e-3)
    assert interface.precession_angle(16.0, 40.0, 2.0) == pytest.approx(precession(8.0, 20.0, 1.0), rel=1e-12)


def test_deflection_limits_and_scaling():
    assert deflection(1e5, 1.0) * 1e5 / 4 == pytest.approx(1, abs=1e-4)
    assert interface.deflection_angle(20.0, 2.0) == pytest.approx(deflection(10.0, 1.0), rel=1e-12)
    with pytest.raises(ValueError):
        deflection(5.0, 1.0)


def test_closest_approach_and_phi_integral():
    b = 10.0
    r0 = closest_approach(b, 1.0)
    assert 1 / b**2 == pytest.approx((1 - 2 / r0) / r0**2)
    assert phi_integral(b, 1.0, 1 / r0) == pytest.approx(0, abs=1e-12)


def test_null_ray_constraint_and_conservation():
    y0 = null_state(100.0, 12.0, 1.0)
    assert norm(y0, 1.0) == pytest.approx(0, abs=1e-14)
    _, ys, _ = integrate(y0, 1.0, 150, 151)
    assert np.abs(norm(ys, 1.0)).max() < 1e-9
    assert np.ptp(ang_mom(ys) / energy(ys, 1.0)) < 1e-9


def test_cycloid_solves_radial_geodesic():
    eta = np.linspace(0.1, 2.5, 5)
    r, _ = infall_cycloid(10.0, 1.0, eta)
    h = 1e-5
    r1, tau1 = infall_cycloid(10.0, 1.0, eta - h)
    r2, tau2 = infall_cycloid(10.0, 1.0, eta + h)
    rdot = (r2 - r1) / (tau2 - tau1)  # central difference
    assert rdot**2 == pytest.approx(2 / r - 2 / 10.0, rel=1e-8)  # E^2 - 1 + 2M/r with E^2 = 1 - 2M/r0


def test_geodesic_rhs_preserves_norm_to_first_order():
    y = np.array([0, 7.0, 0, 1.4, 0.2, 0.05])
    d = geodesic_rhs(0, y, 1.0)
    h = 1e-7
    assert (norm(y + h * d, 1.0) - norm(y, 1.0)) / h == pytest.approx(0, abs=1e-6)
