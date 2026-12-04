"""Experiments E1-E8 of Project 04. Each returns a JSON-serializable dict; nothing here inserts an analytical
Casimir value in place of a computed one. Analytical values appear only under keys named *_analytic."""

from __future__ import annotations

import math
import time

import mpmath as mp
import numpy as np
from scipy.constants import c as C_LIGHT
from scipy.constants import hbar as HBAR
from scipy.linalg import eigh_tridiagonal

import casimir as cs
import interface  # the validated contract; separation and EM sweeps go through it

ANALYTIC_1D = {"dirichlet": -math.pi / 24, "neumann": -math.pi / 24, "mixed": math.pi / 48, "periodic": -math.pi / 6}


def fd_laplacian_modes(a: float, n_grid: int, bc: str, n_modes: int) -> np.ndarray:
    """Lowest frequencies of -u'' = k^2 u from a second-order finite-difference Laplacian with the given boundary
    conditions. Independent of the closed-form spectrum; error O(h^2 k^4)."""
    if bc == "dirichlet":  # interior points x_j = j h, j = 1..n-1
        h = a / n_grid
        d, e = np.full(n_grid - 1, 2.0), np.full(n_grid - 2, -1.0)
    elif bc == "neumann":  # cell-centred grid, ghost points mirror the boundary values
        h = a / n_grid
        d, e = np.full(n_grid, 2.0), np.full(n_grid - 1, -1.0)
        d[0] = d[-1] = 1.0
    elif bc == "mixed":  # u(0) = 0 on a node, u'(a) = 0 by a mirrored ghost at the last half cell
        h = a / (n_grid - 0.5)
        d, e = np.full(n_grid - 1, 2.0), np.full(n_grid - 2, -1.0)
        d[-1] = 1.0
    elif bc == "periodic":
        h = a / n_grid
        m = 2 * np.eye(n_grid) - np.eye(n_grid, k=1) - np.eye(n_grid, k=-1)
        m[0, -1] = m[-1, 0] = -1
        k2 = np.linalg.eigvalsh(m) / h**2
        k = np.sort(np.sqrt(np.clip(k2, 0, None)))[1:]  # drop the zero mode (round-off makes it ~1e-4/a, not 0)
        return k[: 2 * n_modes : 2]  # one member of each degenerate pair
    else:
        raise ValueError(bc)
    k2 = eigh_tridiagonal(d, e, eigvals_only=True, select="i", select_range=(0, n_modes + 1))
    k = np.sqrt(np.clip(k2, 0, None)) / h
    return k[1:n_modes + 1] if bc == "neumann" else k[:n_modes]  # Neumann: drop the zero mode


def modes(cfg: dict) -> dict:
    a = cfg["a"]
    x = np.linspace(0, a, 401)
    shapes = {bc: [cs.mode_shape(x, a, n, bc).tolist() for n in range(4)] for bc in cs.BCS}
    spectra = {str(s): cs.mode_frequencies(s, 12, "dirichlet").tolist() for s in cfg["separations"]}
    w = np.linspace(0, cfg["omega_max"], 2001)
    counting = {bc: cs.counting_function(w, a, bc).tolist() for bc in cs.BCS}
    fd = {}
    for bc in cs.BCS:
        rows = []
        for n_grid in cfg["fd_grids"]:
            k_fd = fd_laplacian_modes(a, n_grid, bc, cfg["fd_modes"])
            k_ex = cs.mode_frequencies(a, cfg["fd_modes"], bc)
            rows.append({"n_grid": n_grid, "max_rel_err": float(np.max(np.abs(k_fd / k_ex - 1)))})
        fd[bc] = rows
    return {"x": x.tolist(), "shapes": shapes, "spectra": spectra, "omega": w.tolist(), "counting": counting,
            "weyl": (a * w / math.pi).tolist(), "fd_check": fd}


def divergence(cfg: dict) -> dict:
    a = cfg["a"]
    n_list = np.unique(np.logspace(0, math.log10(cfg["n_max"]), 40).astype(int))
    trunc = [cs.truncated_energy(a, int(n), "dirichlet") for n in n_list]
    slope = float(np.polyfit(np.log(n_list[-15:]), np.log(trunc[-15:]), 1)[0])
    eps = np.logspace(math.log10(cfg["eps_max"]), math.log10(cfg["eps_min"]), 25) * a
    rows = []
    for e in eps:
        s = cs.mode_sum(a, e, "dirichlet", "exp", cfg["dps"])
        r = cs.reference_energy(a, e, "dirichlet", "exp", cfg["dps"])
        rows.append({"eps": float(e), "E_modes": float(s), "E_ref": float(r), "dE": float(s - r)})
    return {"n": n_list.tolist(), "E_truncated": trunc, "truncated_slope": slope, "regulated": rows}


def cutoff(cfg: dict) -> dict:
    a, out = cfg["a"], {}
    eps = np.logspace(math.log10(cfg["eps_max"]), math.log10(cfg["eps_min"]), cfg["n_eps"]) * a
    for reg in ("exp", "gauss"):
        rows = []
        for bc in ("dirichlet", "mixed", "periodic"):
            for e in eps:
                d = cs.energy_difference(a, e, bc, reg, cfg["dps"])
                rows.append({"bc": bc, "eps": float(e), "dE": d, "err": abs(d - ANALYTIC_1D[bc] / a)})
        out[reg] = rows
    orders = {}
    for reg in ("exp", "gauss"):
        for bc in ("dirichlet", "mixed", "periodic"):
            r = [x for x in out[reg] if x["bc"] == bc and x["eps"] <= cfg["fit_below"] * a]
            orders[f"{reg}_{bc}"] = float(np.polyfit(np.log([x["eps"] for x in r]), np.log([x["err"] for x in r]), 1)[0])
    sharp_eps = np.linspace(cfg["sharp_eps"][0], cfg["sharp_eps"][1], cfg["sharp_n"]) * a
    sharp = [{"eps": float(e), "dE": cs.energy_difference(a, e, "dirichlet", "sharp")} for e in sharp_eps]
    window = [x["dE"] for x in sharp if x["eps"] <= 0.01 * a]
    e_fix = cfg["truncation_eps"] * a
    full = cs.energy_difference(a, e_fix, "dirichlet", "exp", cfg["dps"])
    n_needed = cs._n_terms(math.pi / a, 1.0, e_fix, "exp", cfg["dps"])
    trunc = []
    for n in np.unique(np.logspace(0, math.log10(n_needed), 30).astype(int)):
        d = cs.energy_difference(a, e_fix, "dirichlet", "exp", cfg["dps"], n_max=int(n))
        trunc.append({"n_modes": int(n), "dE": d, "err_vs_full": abs(d - full)})
    return {"rows": out, "orders": orders, "sharp": sharp, "sharp_spread": float(max(window) - min(window)),
            "truncation": {"eps": e_fix, "full": full, "n_needed": n_needed, "rows": trunc}}


def separation(cfg: dict) -> dict:
    rows = []
    for bc in ("dirichlet", "mixed", "periodic"):
        for a in np.logspace(math.log10(cfg["a_min"]), math.log10(cfg["a_max"]), cfg["n_a"]):
            e0 = cfg["eps_over_a"] * a
            e_ex, e_raw = cs.richardson(e0, lambda e, a=a, bc=bc: interface.regulated_energy_difference(a, e, bc))
            f_ex, f_raw = cs.richardson(e0, lambda e, a=a, bc=bc: interface.casimir_force(a, e, bc))
            f_fd = cs.force_fd(a, e0, bc, "exp", interface.DPS)
            rows.append({"bc": bc, "a": float(a), "dE_extrapolated": e_ex, "dE_eps": e_raw, "F_extrapolated": f_ex,
                         "F_eps": f_raw, "F_fd_at_eps0": f_fd, "dE_analytic": ANALYTIC_1D[bc] / a,
                         "F_analytic": ANALYTIC_1D[bc] / a**2})
    slopes = {}
    for bc in ("dirichlet", "mixed", "periodic"):
        r = [x for x in rows if x["bc"] == bc]
        la = np.log([x["a"] for x in r])
        slopes[bc] = {"energy": float(np.polyfit(la, np.log(np.abs([x["dE_extrapolated"] for x in r])), 1)[0]),
                      "force": float(np.polyfit(la, np.log(np.abs([x["F_extrapolated"] for x in r])), 1)[0])}
    return {"rows": rows, "slopes": slopes}


def methods(cfg: dict) -> dict:
    a, out = cfg["a"], []
    for bc in ("dirichlet", "neumann", "mixed", "periodic"):
        row = {"bc": bc, "analytic": ANALYTIC_1D[bc] / a, "zeta": cs.zeta_energy(a, bc)}
        for reg in ("exp", "gauss"):
            row[f"{reg}_richardson"] = cs.richardson(cfg["eps"] * a, lambda e, reg=reg, bc=bc:
                                                     cs.energy_difference(a, e, bc, reg, cfg["dps"]))[0]
            row[f"{reg}_at_eps"] = cs.energy_difference(a, cfg["eps"] * a, bc, reg, cfg["dps"])
            em = cs.euler_maclaurin(a, cfg["eps"] * a, bc, reg, order=cfg["em_order"])
            row[f"{reg}_euler_maclaurin"] = em["total"]
            row[f"{reg}_euler_maclaurin_terms"] = em["terms"]
        out.append(row)
    # Euler-Maclaurin terms as eps -> 0: the B_2 term is regulator independent, higher terms vanish like eps^2
    em_eps = []
    for e in cfg["em_eps"]:
        t = cs.euler_maclaurin(a, e * a, "dirichlet", "exp", order=cfg["em_order"])["terms"]
        em_eps.append({"eps": e * a, "terms": t})
    return {"rows": out, "em_vs_eps": em_eps}


def precision(cfg: dict) -> dict:
    """Float32, float64 and mpmath evaluations of the same regulated difference. The error reference at small eps
    is the summation identity sum n q^n = q/(1-q)^2 evaluated at 60 digits (labelled as such)."""
    a, rows = cfg["a"], []

    def identity(e: float) -> mp.mpf:
        with mp.workdps(60):
            x = mp.pi * mp.mpf(e) / (2 * mp.mpf(a))
            return mp.pi / (8 * mp.mpf(a) * mp.sinh(x) ** 2) - mp.mpf(a) / (2 * mp.pi * mp.mpf(e) ** 2)

    for e in np.logspace(math.log10(cfg["eps_max"]), math.log10(cfg["eps_min"]), cfg["n_eps"]) * a:
        ref_mp = identity(e)
        ref = float(ref_mp)
        f64 = cs.energy_difference(a, e, "dirichlet", "exp", None)
        n = cs._n_terms(math.pi / a, 1.0, e, "exp", 8)
        w = (np.pi / a * np.arange(1, n + 1)).astype(np.float32)
        s32 = np.float32(0)
        for start in range(0, n, cs.CHUNK):  # float32 accumulation in float32 chunks
            s32 = np.float32(s32 + np.sum(np.float32(0.5) * w[start:start + cs.CHUNK]
                                          * np.exp(-np.float32(e) * w[start:start + cs.CHUNK]), dtype=np.float32))
        f32 = float(s32 - np.float32(a / (2 * np.pi * e**2)))
        row = {"eps": float(e), "identity": ref, "float64": f64, "float32": f32,
               "err64": abs(f64 - ref), "err32": abs(f32 - ref), "E_ref": a / (2 * math.pi * e**2)}
        if e >= cfg["mp_eps_min"] * a:
            t = time.time()
            with mp.workdps(60):  # error measured before rounding the 40-digit result to float64
                d_mp = (cs.mode_sum(a, e, "dirichlet", "exp", cfg["dps"])
                        - cs.reference_energy(a, e, "dirichlet", "exp", cfg["dps"]))
                row["err_mp"] = float(abs(d_mp - ref_mp))
            row["mp"] = float(d_mp)
            row["mp_seconds"] = time.time() - t
        rows.append(row)
    small = [r for r in rows if r["eps"] <= cfg["fit_below"] * a]
    slope64 = float(np.polyfit(np.log([r["eps"] for r in small]), np.log([r["err64"] for r in small]), 1)[0])
    return {"rows": rows, "float64_error_slope": slope64}


def electromagnetic(cfg: dict) -> dict:
    a, rows = 1.0, []
    for e in np.logspace(math.log10(cfg["eps_max"]), math.log10(cfg["eps_min"]), cfg["n_eps"]):
        rows.append({"eps": float(e), "dE": interface.em_energy_difference(a, e),
                     "P": interface.em_pressure(a, e), "P_float64": cs.em_pressure(a, e, None)})
    p_an, e_an = -math.pi**2 / 240, -math.pi**2 / 720
    for r in rows:
        r["errP"], r["errE"], r["errP_float64"] = abs(r["P"] - p_an), abs(r["dE"] - e_an), abs(r["P_float64"] - p_an)
    fit = [r for r in rows if r["eps"] <= cfg["fit_below"]]
    order = float(np.polyfit(np.log([r["eps"] for r in fit]), np.log([r["errP"] for r in fit]), 1)[0])
    p_ex, _ = cs.richardson(cfg["eps_richardson"], lambda e: interface.em_pressure(1.0, e))
    e_ex, _ = cs.richardson(cfg["eps_richardson"], lambda e: interface.em_energy_difference(1.0, e))
    # Separation sweep in SI: each separation computed separately in units of that separation's own length scale
    # is identical by scaling, so the sweep uses metres directly (lengths in m, hbar = c = 1 -> energy in 1/m).
    si = []
    for a_m in np.logspace(math.log10(cfg["a_si_min"]), math.log10(cfg["a_si_max"]), cfg["n_a_si"]):
        p_nat, _ = cs.richardson(cfg["eps_richardson"] * a_m, lambda e, a_m=a_m: interface.em_pressure(a_m, e))
        si.append({"a_m": float(a_m), "P_Pa": p_nat * HBAR * C_LIGHT,
                   "P_analytic_Pa": -math.pi**2 * HBAR * C_LIGHT / (240 * a_m**4)})
    slope = float(np.polyfit(np.log([r["a_m"] for r in si]), np.log([-r["P_Pa"] for r in si]), 1)[0])
    one_um = min(si, key=lambda r: abs(r["a_m"] - 1e-6))
    return {"rows": rows, "order_P": order, "P_extrapolated": p_ex, "E_extrapolated": e_ex,
            "P_analytic": p_an, "E_analytic": e_an, "si": si, "si_slope": slope, "one_micron": one_um,
            "hbar_c_Jm": HBAR * C_LIGHT}


def regulator_independence(cfg: dict) -> dict:
    a, rows = cfg["a"], []
    for bc in ("dirichlet", "mixed", "periodic"):
        v = {reg: cs.richardson(cfg["eps"] * a, lambda e, reg=reg, bc=bc:
                                cs.energy_difference(a, e, bc, reg, cfg["dps"]), levels=4)[0] for reg in ("exp", "gauss")}
        rows.append({"bc": bc, **v, "difference": abs(v["exp"] - v["gauss"])})
    return {"rows": rows}
