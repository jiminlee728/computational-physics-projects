"""Experiments E1-E9 for Project 03 (writeup.md). G = c = 1; M = 1 unless stated."""

from __future__ import annotations

from typing import Any

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar

import interface
from geodesics import (ang_mom, bound_orbit, circular_el, circular_orbit, closest_approach, deflection,
                       deflection_weak_field, energy, epicyclic_frequency, infall_cycloid, infall_ef_rhs, integrate,
                       kretschmann, norm, null_state, phi_integral, precession, precession_weak_field, rk4,
                       start_at_apoapsis, v_eff_null, v_eff_timelike)

B_C = 3 * np.sqrt(3)


def potentials(c: dict[str, Any]) -> dict[str, Any]:
    """E1: effective potentials and the special radii found numerically (not from their formulas)."""
    m = 1.0
    r = np.linspace(2.05, 40, 2000)
    curves = {str(el): v_eff_timelike(r, el, m).tolist() for el in c["L_values"]}
    # ISCO found numerically: smallest L for which V(r) has a local minimum (sign change - to + of dV/dr on a grid)
    rg = np.linspace(3.0, 40.0, 200001)

    def has_min(el: float) -> bool:
        dv = np.diff(v_eff_timelike(rg, el, m))
        return bool(np.any((dv[:-1] < 0) & (dv[1:] > 0)))

    lo, hi = 3.0, 4.0                                   # has_min(3) is False, has_min(4) is True
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if has_min(mid) else (mid, hi)
    el_isco = hi
    # at L_isco the minimum and maximum of V merge into an inflection point with dV/dr = 0: locate it
    dvdr = lambda rr: abs(2 * m / rr**2 * (1 + el_isco**2 / rr**2) - 2 * el_isco**2 / rr**3 * (1 - 2 * m / rr))  # noqa: E731
    r_isco = float(minimize_scalar(dvdr, bounds=(4.0, 10.0), method="bounded", options={"xatol": 1e-12}).x)
    w = minimize_scalar(lambda rr: -v_eff_null(rr, m), bounds=(2.1, 10), method="bounded", options={"xatol": 1e-12})
    r_ph = float(w.x)
    b_c = 1 / np.sqrt(v_eff_null(r_ph, m))
    # marginally bound orbit: the unstable circular orbit with E = 1 (maximum of V equal to 1), found by root search
    r_mb = brentq(lambda rr: circular_el(rr, m)[0] - 1.0, 3.2, 5.9, xtol=1e-14)
    e_isco, l_isco = circular_el(6.0, m)
    return {"r": r.tolist(), "curves": curves, "W": v_eff_null(r, m).tolist(),
            "r_isco": r_isco, "L_isco": float(el_isco), "E_isco": float(e_isco), "L_isco_formula": float(l_isco),
            "binding_isco": float(1 - e_isco), "r_photon": r_ph, "b_c": float(b_c), "r_mb": float(r_mb),
            "L_mb": float(circular_el(r_mb, m)[1])}


def stability(c: dict[str, Any]) -> dict[str, Any]:
    """E2: perturbed circular orbits. Stable radii: radial oscillation frequency vs the epicyclic formula.
    Unstable radii (3M < r < 6M): exponential growth rate vs sqrt(-omega_r^2)."""
    m = 1.0
    out = {"stable": [], "unstable": []}
    for r0 in c["stable_r"]:
        y0 = circular_orbit(r0, m)
        y0[4] = c["kick"] * y0[3]                                    # small radial velocity
        y0[3] = np.sqrt((1 + y0[4] ** 2 / (1 - 2 * m / r0) + r0**2 * y0[5] ** 2) / (1 - 2 * m / r0))  # keep u.u = -1
        om = epicyclic_frequency(r0, m)
        lam_max = c["periods"] * 2 * np.pi / om
        lam, ys, _ = integrate(y0, m, lam_max, 40001)
        dr = ys[:, 1] - ys[:, 1].mean()
        # zero crossings of r - <r> (half periods), located by linear interpolation between output points
        i = np.nonzero(np.sign(dr[:-1]) != np.sign(dr[1:]))[0]
        z = lam[i] - dr[i] * (lam[i + 1] - lam[i]) / (dr[i + 1] - dr[i])
        meas = np.pi / np.mean(np.diff(z))
        out["stable"].append({"r": r0, "omega_measured": float(meas), "omega_theory": om,
                              "rel_err": float(abs(meas / om - 1)), "lam": lam[::40].tolist(), "r_t": ys[::40, 1].tolist()})
    for r0 in c["unstable_r"]:
        # same E and L as the circular orbit, started slightly outside it: u^r = +sqrt(E^2 - V(r)) (exact u.u = -1)
        e0, l0 = circular_el(r0, m)
        r1 = r0 * (1 + c["kick_unstable"])
        f1 = 1 - 2 * m / r1
        y0 = np.array([0.0, r1, 0.0, e0 / f1, np.sqrt(max(e0**2 - v_eff_timelike(np.array([r1]), l0, m)[0], 0.0)),
                       l0 / r1**2])
        lam_s = 1 / np.sqrt(m * (6 * m - r0) / (r0**3 * (r0 - 3 * m)))
        lam, ys, _ = integrate(y0, m, c["growth_efolds"] * lam_s, 4001)
        dev = np.abs(ys[:, 1] - r0)
        sel = (dev > 30 * c["kick_unstable"] * r0) & (dev < 0.05 * r0)
        rate = np.polyfit(lam[sel], np.log(dev[sel]), 1)[0]
        out["unstable"].append({"r": r0, "rate_measured": float(rate), "rate_theory": float(1 / lam_s),
                                "rel_err": float(abs(rate * lam_s - 1)), "lam": lam[::20].tolist(), "dev": dev[::20].tolist()})
    return out


def precession_study(c: dict[str, Any]) -> dict[str, Any]:
    """E3: periapsis precession measured from integrated orbits vs the closed form and the weak-field formula;
    Newtonian comparison orbit; Mercury."""
    m = 1.0
    rows = []

    def peri(_, y, *a):  # u^r crosses zero from below at periapsis
        return y[4]
    peri.direction = 1

    for rp, ra in c["orbits"]:
        y0 = start_at_apoapsis(rp, ra, m)
        p_rad = 2 * np.pi * np.sqrt(((rp + ra) / 2) ** 3 / m)
        lam, ys, s = integrate(y0, m, c["n_radial"] * p_rad * 1.3, 2, events=[peri])
        phis = s.y_events[0][:, 2]
        meas = float(np.mean(np.diff(phis)) - 2 * np.pi)
        rows.append({"r_p": rp, "r_a": ra, "p": 2 * rp * ra / (rp + ra), "e": (ra - rp) / (ra + rp),
                     "measured": meas, "closed_form": precession(rp, ra, m), "interface": interface.precession_angle(rp, ra, m),
                     "weak_field": precession_weak_field(rp, ra, m), "n_periapses": int(len(phis))})
    # orbit pictures: relativistic vs Newtonian with the same r_p, r_a
    rp, ra = c["picture"]
    y0 = start_at_apoapsis(rp, ra, m)
    lam, ys, _ = integrate(y0, m, 3 * 2 * np.pi * np.sqrt(((rp + ra) / 2) ** 3 / m), 6001)
    a, e = (rp + ra) / 2, (ra - rp) / (ra + rp)
    th = np.linspace(0, 2 * np.pi, 600)
    rn = a * (1 - e * e) / (1 - e * np.cos(th))     # Newtonian ellipse, apoapsis at phi = 0
    # Mercury: GM_sun/c^2, semi-major axis, eccentricity, orbital period (IAU/JPL values)
    gm = c["mercury"]["gm_sun_over_c2_m"]
    am, em, period_days = c["mercury"]["a_m"], c["mercury"]["e"], c["mercury"]["period_days"]
    rpm, ram = am * (1 - em), am * (1 + em)
    per_orbit = precession(rpm / gm, ram / gm, 1.0)
    per_orbit_wf = precession_weak_field(rpm / gm, ram / gm, 1.0)
    arcsec_cy = per_orbit * (36525 / period_days) * 180 / np.pi * 3600
    return {"rows": rows, "picture": {"x": (ys[:, 1] * np.cos(ys[:, 2])).tolist(), "y": (ys[:, 1] * np.sin(ys[:, 2])).tolist(),
                                       "xn": (rn * np.cos(th)).tolist(), "yn": (rn * np.sin(th)).tolist(), "r_p": rp, "r_a": ra},
            "mercury": {"per_orbit_rad": per_orbit, "weak_field_rad": per_orbit_wf, "arcsec_per_century": float(arcsec_cy),
                        "relative_correction": float(per_orbit / per_orbit_wf - 1)}}


def deflection_study(c: dict[str, Any]) -> dict[str, Any]:
    """E4/E5: light deflection: ray tracing vs closed form vs weak-field series; strong-field logarithm; capture."""
    m = 1.0
    rows = []
    for b in c["b_values"]:
        r0 = c["r_start_factor"] * b
        y0 = null_state(r0, b, m)

        def back(_, y, *a, r0=r0):
            return y[1] - r0
        back.terminal, back.direction = True, 1
        lam, ys, s = integrate(y0, m, 50 * r0, 2, events=[back], rtol=1e-12)
        dphi = float(s.y_events[0][0][2])
        exact_finite = 2 * phi_integral(b, m, 1 / r0)
        rows.append({"b": b, "ode_dphi": dphi, "exact_dphi": exact_finite, "rel_err": abs(dphi / exact_finite - 1),
                     "alpha": deflection(b, m), "alpha_interface": interface.deflection_angle(b, m),
                     "wf1": deflection_weak_field(b, m, 1), "wf2": deflection_weak_field(b, m, 2),
                     "r_min": closest_approach(b, m), "null_norm": float(abs(norm(s.y_events[0][0], m)))})
    # strong-field limit: alpha = -a ln(b/b_c - 1) + b_bar
    x = np.array(c["strong_x"])
    al = np.array([deflection(B_C * m * (1 + xx), m) for xx in x])
    a_fit, b_fit = np.polyfit(np.log(x), al, 1)
    # capture: rays with b < b_c reach the horizon
    cap = []
    for fac in c["capture_factors"]:
        b = fac * B_C
        y0 = null_state(200.0, b, m)

        def hor(_, y, *a):
            return y[1] - 2.0001
        hor.terminal = True

        def esc(_, y, *a):
            return y[1] - 201.0
        esc.terminal = True
        _, _, s = integrate(y0, m, 5000, 2, events=[hor, esc], rtol=1e-11)
        captured = len(s.t_events[0]) > 0
        cap.append({"b_over_bc": fac, "captured": bool(captured), "expected": bool(fac < 1)})
    return {"rows": rows, "strong": {"x": x.tolist(), "alpha": al.tolist(), "slope": float(a_fit), "intercept": float(b_fit)},
            "capture": cap,
            "sun_limb_arcsec": float(deflection(c["sun"]["R_m"] / c["sun"]["gm_over_c2_m"], 1.0) * 180 / np.pi * 3600)}


def lensing(c: dict[str, Any]) -> dict[str, Any]:
    """E6: point-mass lensing with exact rays. Observer at r_o, source sphere at r_s on the far side.
    A ray with impact parameter b sweeps phi_total(b) = I(b, 1/r_o) + I(b, 1/r_s); it reaches the source sphere at
    angular distance beta = pi - phi_total from the optical axis behind the lens."""
    m = 1.0
    ro, rs = c["r_o"], c["r_s"]
    f_o = 1 - 2 * m / ro

    def total(b: float) -> float:
        return phi_integral(b, m, 1 / ro) + phi_integral(b, m, 1 / rs)

    rings = []
    for n in (1, 3, 5):  # phi_total = pi (primary Einstein ring), 3 pi, 5 pi (relativistic rings)
        lo = B_C * (1 + 1e-12)
        hi = 0.5 * ro if n == 1 else B_C * 1.5
        b = brentq(lambda bb, n=n: total(bb) - n * np.pi, lo, hi, xtol=1e-14, rtol=1e-14)
        theta = np.arcsin(b * np.sqrt(f_o) / ro)                # angle seen by a static observer at r_o
        rings.append({"n": n, "b": float(b), "theta": float(theta)})
    d_l, d_ls = ro, rs
    theta_e = np.sqrt(4 * m * d_ls / (d_l * (d_l + d_ls)))
    # exact images of a point source at angle beta_obs = src_offset * theta_E (as seen by the observer):
    # on the source sphere (angle measured at the lens) it sits at beta_c = beta_obs (r_o + r_s) / r_s.
    # A ray with sky angle theta lands at beta(theta) = pi - phi_total(b(theta)); images: beta = +beta_c, -beta_c.
    def beta_of(theta: float) -> float:
        return np.pi - total(ro * np.sin(theta) / np.sqrt(f_o))

    beta_c = c["src_offset"] * theta_e * (ro + rs) / rs
    th_b = np.arcsin(B_C * (1 + 1e-9) * np.sqrt(f_o) / ro)
    img_plus = brentq(lambda t: beta_of(t) - beta_c, rings[0]["theta"], 0.3, xtol=1e-15)
    img_minus = brentq(lambda t: beta_of(t) + beta_c, th_b * 1.5, rings[0]["theta"], xtol=1e-15)
    beta_s = c["src_offset"] * theta_e
    wf = [(beta_s + np.sqrt(beta_s**2 + 4 * theta_e**2)) / 2, (np.sqrt(beta_s**2 + 4 * theta_e**2) - beta_s) / 2]
    # image of a background pattern: every pixel's ray is traced to the source sphere (radial symmetry: tabulate
    # beta on a fine grid of sky radii and interpolate); captured rays are black
    npx, fov = c["pixels"], c["fov_factor"] * theta_e
    th = np.linspace(-fov, fov, npx)
    tx, ty = np.meshgrid(th, th)
    tr = np.hypot(tx, ty)
    radii = np.linspace(1e-7, tr.max() * 1.0001, 4000)
    bvals = ro * np.sin(radii) / np.sqrt(f_o)
    beta = np.full_like(radii, np.nan)
    ok = bvals > B_C * (1 + 1e-9)
    beta[ok] = [np.pi - total(bb) for bb in bvals[ok]]
    beta_px = np.interp(tr, radii, beta, left=np.nan, right=np.nan)
    az = np.arctan2(ty, tx)
    sx, sy = beta_px * np.cos(az), beta_px * np.sin(az)       # landing point on the source sphere (lens-centred angles)
    unit = theta_e * (ro + rs) / rs                          # theta_E expressed as a source-sphere angle
    disk = np.hypot(sx - beta_c, sy) < c["src_radius"] * unit
    grid = (np.floor(sx / (0.5 * unit)) + np.floor(sy / (0.5 * unit))) % 2 == 0
    img = np.where(np.isnan(beta_px), 0.0, 0.25 + 0.15 * grid + 0.6 * disk)
    return {"rings": rings, "theta_E_weak": float(theta_e), "r_o": ro, "r_s": rs, "ring_ratio": rings[0]["theta"] / theta_e,
            "b_E": rings[0]["b"], "image": img.tolist(), "fov": float(fov),
            "images_exact": [float(img_plus), float(img_minus)], "images_weak_field": [float(x) for x in wf],
            "radii": radii[::10].tolist(), "beta": np.nan_to_num(beta[::10], nan=-1).tolist()}


def horizon(c: dict[str, Any]) -> dict[str, Any]:
    """E7: radial infall from rest at r0. Proper time vs the cycloid solution, divergence of Schwarzschild t at
    r = 2M, regular continuation in ingoing Eddington-Finkelstein coordinates, curvature invariant."""
    m, r0 = 1.0, c["r0"]
    eta = np.linspace(0, np.pi, 2001)
    r_cyc, tau_cyc = infall_cycloid(r0, m, eta)
    e = np.sqrt(1 - 2 * m / r0)
    # Schwarzschild coordinates: integrate the geodesic equation until r = 2M (1 + eps)
    y0 = np.array([0.0, r0, 0.0, e / (1 - 2 * m / r0), 0.0, 0.0])

    def near(_, y, *a):
        return y[1] - 2 * m * (1 + c["eps"])
    near.terminal = True
    lam, ys, s = integrate(y0, m, 2 * tau_cyc[-1], 4001, events=[near])
    sel = lam <= s.t_events[0][0]
    tau_s, r_s, t_s = lam[sel], ys[sel, 1], ys[sel, 0]
    eta_of_r = np.arccos(2 * r_s / r0 - 1)
    tau_pred = infall_cycloid(r0, m, eta_of_r)[1]
    # EF coordinates (v, r, dr/dtau): radial geodesics obey d^2r/dtau^2 = -M/r^2 in any coordinates (r is a scalar),
    # and dv/dtau = 1/(E - dr/dtau) is regular at r = 2M (derivation.md, Section 8)
    ef = solve_ivp(infall_ef_rhs, (0, tau_cyc[-1] * 0.999), [0.0, r0, 0.0], args=(m, e), method="RK45",
                   rtol=1e-12, atol=1e-12, dense_output=True)
    tau_grid = np.linspace(0, tau_cyc[-1] * 0.999, 3001)
    v_r = ef.sol(tau_grid)
    eta_ef = np.arccos(np.clip(2 * v_r[1] / r0 - 1, -1, 1))
    tau_ef_pred = infall_cycloid(r0, m, eta_ef)[1]
    i_h = int(np.argmin(np.abs(v_r[1] - 2 * m)))
    return {"r0": r0, "tau_total": float(tau_cyc[-1]), "tau_total_formula": float(np.pi * np.sqrt(r0**3 / (8 * m))),
            "schw": {"tau": tau_s.tolist()[::4], "r": r_s.tolist()[::4], "t": t_s.tolist()[::4],
                     "tau_rel_err": float(np.max(np.abs(tau_s[1:] / tau_pred[1:] - 1))),
                     "t_at_stop": float(s.y_events[0][0][0]), "r_at_stop": float(s.y_events[0][0][1]),
                     "tau_at_stop": float(s.t_events[0][0])},
            "ef": {"tau": tau_grid.tolist()[::3], "r": v_r[1].tolist()[::3], "v": v_r[0].tolist()[::3],
                   "tau_rel_err": float(np.max(np.abs(tau_grid[10:] / tau_ef_pred[10:] - 1))),
                   "v_at_horizon": float(v_r[0][i_h]), "tau_at_horizon": float(tau_grid[i_h]),
                   "r_min": float(v_r[1].min())},
            "kretschmann_at_horizon": float(kretschmann(np.array([2 * m]), m)[0]), "cycloid": {"tau": tau_cyc[::10].tolist(),
                                                                                               "r": r_cyc[::10].tolist()}}


def numerics(c: dict[str, Any]) -> dict[str, Any]:
    """E8: convergence of fixed-step RK4 (order 4) and of the adaptive integrator with tolerance; constraint drift;
    conservation along a long eccentric orbit."""
    m = 1.0
    rp, ra = c["orbit"]
    y0 = start_at_apoapsis(rp, ra, m)
    lam_max = 2 * np.pi * np.sqrt(((rp + ra) / 2) ** 3 / m)
    ref = integrate(y0, m, lam_max, 2, rtol=1e-13, method="DOP853")[1][-1]
    errs = []
    for n in c["rk4_steps"]:
        yf = rk4(y0, m, lam_max / n, n)
        errs.append(float(max(abs(yf[1] - ref[1]), abs(yf[2] - ref[2]))))
    order = float(-np.polyfit(np.log(c["rk4_steps"]), np.log(errs), 1)[0])
    tol_rows = []
    for tol in c["rtols"]:
        y_end = integrate(y0, m, lam_max, 2, rtol=tol)[1][-1]
        tol_rows.append([tol, float(max(abs(y_end[1] - ref[1]), abs(y_end[2] - ref[2])))])
    e0, l0 = bound_orbit(rp, ra, m)
    lam, ys, _ = integrate(y0, m, c["long_periods"] * lam_max, 20001)
    return {"rk4_steps": c["rk4_steps"], "rk4_err": errs, "rk4_order": order, "tol": tol_rows,
            "long": {"norm_drift": float(np.abs(norm(ys, m) + 1).max()),
                     "E_drift": float(np.abs(energy(ys, m) / e0 - 1).max()),
                     "L_drift": float(np.abs(ang_mom(ys) / l0 - 1).max()),
                     "lam": lam[::50].tolist(), "norm_err": (norm(ys, m) + 1)[::50].tolist()}}
