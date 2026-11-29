"""Experiments E1-E8 for Project 02 (writeup.md). Each function returns plain data; run_all.py stores it."""

from __future__ import annotations

from typing import Any

import numpy as np

import interface
from ssh import (bands, bloch_h, chiral_operator, edge_state_analytic, h_offdiag, left_edge_state, localization_length,
                 open_hamiltonian,
                 periodic_hamiltonian, real_space_winding, splitting_prediction, sublattice_weight, winding_integral,
                 winding_phase, zak_phase)


def bands_and_gap(c: dict[str, Any]) -> dict[str, Any]:
    """E1: band structure for several v/w and the gap 2|v - w| (closing at k = pi when v = w)."""
    k = np.linspace(-np.pi, np.pi, c["nk"])
    curves = {str(r): interface.bloch_energies(k, r, 1.0).tolist() for r in c["ratios"]}
    vs = np.linspace(0, 2, c["n_gap"])
    gap_num = np.array([2 * np.abs(h_offdiag(k, v, 1.0)).min() for v in vs])
    k_min = np.array([k[np.argmin(np.abs(h_offdiag(k, v, 1.0)))] for v in vs])
    # PBC real-space spectrum must reproduce the Bloch bands at k = 2 pi m / N
    n = c["n_pbc"]
    e_pbc = np.sort(np.linalg.eigvalsh(periodic_hamiltonian(n, 0.6, 1.0)))
    km = 2 * np.pi * np.arange(n) / n
    e_bloch = np.sort(bands(km, 0.6, 1.0).ravel())
    return {"k": k.tolist(), "curves": curves, "v": vs.tolist(), "gap": gap_num.tolist(),
            "gap_err": float(np.abs(gap_num - 2 * np.abs(vs - 1.0)).max()), "k_at_min": k_min.tolist(),
            "pbc_vs_bloch": float(np.abs(e_pbc - e_bloch).max())}


def winding(c: dict[str, Any]) -> dict[str, Any]:
    """E2: winding number from two independent formulas on a (v, w) grid, and d(k) loops."""
    g = np.linspace(c["grid_min"], c["grid_max"], c["grid_n"])
    ph = np.array([[winding_phase(v, w) for v in g] for w in g])
    it = np.array([[winding_integral(v, w) for v in g] for w in g])
    exact = np.array([[1.0 if w > v else 0.0 for v in g] for w in g])
    contract = np.array([[float(interface.winding_number(v, w)) for v in g] for w in g])
    off = np.abs(g[None, :] - g[:, None]) > 1e-9  # exclude the gapless line v = w where nu is undefined
    k = np.linspace(-np.pi, np.pi, 400)
    loops = {str(v): [np.real(np.conj(h_offdiag(k, v, 1.0))).tolist(), np.imag(np.conj(h_offdiag(k, v, 1.0))).tolist()]
             for v in c["loop_v"]}
    return {"grid": g.tolist(), "phase": ph.tolist(), "integral": it.tolist(),
            "max_phase_err": float(np.abs(ph - exact)[off].max()),
            "interface_mismatch": int(np.sum((contract != exact)[off])), "max_integral_err": float(np.abs(it - exact)[off].max()),
            "loops": loops}


def zak(c: dict[str, Any]) -> dict[str, Any]:
    """E3: Zak phase, its gauge invariance, its dependence on the unit-cell convention, and discretization."""
    rows = []
    for v, w in c["pairs"]:
        rows.append({"v": v, "w": w, "basis": zak_phase(v, w, c["nk"]),
                     "basis_random_gauge": zak_phase(v, w, c["nk"], gauge_seed=7),
                     "embedded_half": zak_phase(v, w, c["nk"], embed=0.5),
                     "swapped_cell": zak_phase(w, v, c["nk"])})  # cell B_n A_{n+1}: roles of v and w exchange
    sweep_v = np.linspace(0.05, 1.95, c["n_sweep"])
    sweep = {str(d): [zak_phase(v, 1.0, c["nk"], embed=d) for v in sweep_v] for d in c["embeds"]}
    # basis gauge: chiral symmetry pins gamma to 0 or pi for every nk; the embedded convention is not pinned
    ref = zak_phase(0.5, 1.0, 4096, embed=c["conv_embed"])
    conv = [abs(zak_phase(0.5, 1.0, n, embed=c["conv_embed"]) - ref) for n in c["nk_conv"]]
    quantized = max(abs(abs(zak_phase(0.5, 1.0, n)) - np.pi) for n in c["nk_conv"])
    return {"rows": rows, "sweep_v": sweep_v.tolist(), "sweep": sweep, "nk_conv": c["nk_conv"], "conv_err": conv,
            "conv_ref": ref, "basis_quantization_err": float(quantized)}


def spectra(c: dict[str, Any]) -> dict[str, Any]:
    """E4: OBC versus PBC spectra as v/w is tuned through the transition (N cells fixed)."""
    n = c["n_cells"]
    vs = np.linspace(0, 2, c["n_v"])
    obc = np.array([interface.open_chain_energies(n, v, 1.0) for v in vs])
    pbc = np.array([np.linalg.eigvalsh(periodic_hamiltonian(n, v, 1.0)) for v in vs])
    zero_obc = [int(np.sum(np.abs(e) < c["zero_tol"])) for e in obc]
    zero_pbc = [int(np.sum(np.abs(e) < c["zero_tol"])) for e in pbc]
    expected = [2 if (1.0 - v) > c["margin"] else 0 for v in vs]
    clean = [i for i, v in enumerate(vs) if abs(v - 1.0) > c["margin"]]
    gamma = chiral_operator(n)
    h = open_hamiltonian(n, 0.4, 1.0)
    return {"v": vs.tolist(), "obc": obc.tolist(), "pbc": pbc.tolist(), "zero_obc": zero_obc, "zero_pbc": zero_pbc,
            "zero_mode_mismatch": int(sum(zero_obc[i] != expected[i] for i in clean)),
            "pbc_zero_modes_away_from_transition": int(sum(zero_pbc[i] for i in clean)),
            "chiral_anticommutator": float(np.abs(gamma @ h + h @ gamma).max())}


def hermiticity_and_convergence(c: dict[str, Any]) -> dict[str, Any]:
    """E9: Hermiticity of every Hamiltonian the project builds, and convergence of the real-space winding number of
    a clean chain with chain length (error expected to fall exponentially once N exceeds a few xi)."""
    rng = np.random.default_rng(c["seed"])
    n = c["n_cells"]
    mats = [open_hamiltonian(n, 0.5, 1.0), periodic_hamiltonian(n, 0.5, 1.0),
            open_hamiltonian(n, 0.5 + rng.random(n) - 0.5, 1.0 + rng.random(n - 1) - 0.5),
            open_hamiltonian(n, 0.5, 1.0, onsite=rng.random(2 * n) - 0.5)]
    mats += [bloch_h(k, 0.7, 1.3, embed=d) for k in np.linspace(-np.pi, np.pi, 9) for d in (0.0, 0.25, 0.5)]
    herm = max(float(np.abs(m - m.conj().T).max()) for m in mats)
    conv = [[nn, abs(real_space_winding(open_hamiltonian(nn, c["conv_v"], 1.0), nn) - 1)] for nn in c["conv_n"]]
    return {"hermiticity_err": herm, "n_matrices": len(mats), "winding_conv": conv}


def edge_states(c: dict[str, Any]) -> dict[str, Any]:
    """E5: edge-state profiles, sublattice polarization, localization length versus v/w."""
    n = c["n_cells"]
    prof = {}
    for v in c["profile_v"]:
        h = open_hamiltonian(n, v, 1.0)
        left, en = left_edge_state(h)
        e, u = np.linalg.eigh(h)
        i = np.argsort(np.abs(e))[:2]
        prof[str(v)] = {"energies": en.tolist(), "psi": u[:, i].T.tolist(), "left": left.tolist(),
                        "left_A_weight": sublattice_weight(left),
                        "overlap_analytic": float(abs(np.dot(left, edge_state_analytic(n, v, 1.0))))}
    rows = []
    for v in c["xi_v"]:
        psi, _ = left_edge_state(open_hamiltonian(c["n_xi"], v, 1.0))
        # fit over ~25 xi (amplitude e^-25, far above round-off), at most half the chain
        xi = localization_length(psi, skip=2, cells=min(c["n_xi"] // 2, int(25 / np.log(1 / v)) + 6))
        rows.append([v, xi, 1 / np.log(1 / v)])
    rows = np.array(rows)
    return {"n_cells": n, "profiles": prof, "xi": rows.tolist(),
            "xi_rel_err": float(np.abs(rows[:, 1] / rows[:, 2] - 1).max())}


def splitting(c: dict[str, Any]) -> dict[str, Any]:
    """E6: exponential finite-size splitting of the two edge modes and its prediction."""
    out = {}
    for v in c["v_values"]:
        rows = []
        for n in c["n_values"]:
            e = np.sort(np.abs(interface.open_chain_energies(n, v, 1.0)))[0]
            rows.append([n, e, splitting_prediction(n, v, 1.0)])
        out[str(v)] = rows
    big = [r for rows in out.values() for r in rows if r[2] > c["floor"] and r[0] >= c["n_asymptotic"]]
    return {"rows": out, "max_rel_err_asymptotic": float(max(abs(r[1] / r[2] - 1) for r in big))}


def mean_log_uniform(a: float, wd: float) -> float:
    """<ln|a + W x|> for x uniform on [-1/2, 1/2] (closed form; F(y) = y ln|y| - y)."""
    if wd == 0:
        return float(np.log(abs(a)))
    f = lambda y: y * np.log(abs(y)) - y if y != 0 else 0.0  # noqa: E731
    return float((f(a + wd / 2) - f(a - wd / 2)) / wd)


def var_log_uniform(a: float, wd: float) -> float:
    """Var ln|a + W x|, x uniform on [-1/2, 1/2]; antiderivative of ln^2|y| is y (ln^2|y| - 2 ln|y| + 2)."""
    if wd == 0:
        return 0.0
    g = lambda y: y * (np.log(abs(y)) ** 2 - 2 * np.log(abs(y)) + 2) if y != 0 else 0.0  # noqa: E731
    return float((g(a + wd / 2) - g(a - wd / 2)) / wd - mean_log_uniform(a, wd) ** 2)


def crossover_cells(v: float, w: float, wd: float) -> float:
    """N* = Var / Mean^2 of ln|w_n| - ln|v_n|: number of cells after which the mean drift of the zero-energy
    log-amplitude exceeds its random-walk spread (derivation.md, Section 7)."""
    mu = mean_log_uniform(w, wd) - mean_log_uniform(v, wd)
    return float((var_log_uniform(w, wd) + var_log_uniform(v, wd)) / mu**2)


def disorder(c: dict[str, Any]) -> dict[str, Any]:
    """E8: chiral-preserving (random hoppings) versus chiral-breaking (random on-site energies) disorder.
    Measures the lowest |E| (edge mode), the spectral symmetry and the real-space winding number."""
    rng = np.random.default_rng(c["seed"])
    n, v, w = c["n_cells"], c["v"], c["w"]
    res = {"W": c["strengths"], "hopping": [], "onsite": []}
    for wd in c["strengths"]:
        h_rows, o_rows = [], []
        for _ in range(c["realizations"]):
            vv = v + wd * (rng.random(n) - 0.5)
            ww = w + wd * (rng.random(n - 1) - 0.5)
            hh = open_hamiltonian(n, vv, ww)
            e = np.linalg.eigvalsh(hh)
            h_rows.append([np.sort(np.abs(e))[0], float(np.abs(np.sort(e) + np.sort(e)[::-1]).max()),
                           real_space_winding(hh, n)])
            eps = wd * (rng.random(2 * n) - 0.5)
            ho = open_hamiltonian(n, v, w, onsite=eps)
            e2 = np.linalg.eigvalsh(ho)
            o_rows.append([np.sort(np.abs(e2))[0], float(np.abs(np.sort(e2) + np.sort(e2)[::-1]).max()), abs(eps[0])])
        h_rows, o_rows = np.array(h_rows), np.array(o_rows)
        res["hopping"].append({"W": wd, "E_min_median": float(np.median(h_rows[:, 0])),
                               "E_min_max": float(h_rows[:, 0].max()), "asym_max": float(h_rows[:, 1].max()),
                               "nu_mean": float(h_rows[:, 2].mean()), "nu_std": float(h_rows[:, 2].std())})
        res["onsite"].append({"W": wd, "E_min_median": float(np.median(o_rows[:, 0])),
                              "E_min_max": float(o_rows[:, 0].max()), "asym_max": float(o_rows[:, 1].max()),
                              "edge_site_eps_median": float(np.median(o_rows[:, 2]))})
    # one realization of each kind for the figure (same random numbers, scaled)
    r1, r2, r3 = np.random.default_rng(c["seed"] + 1).random((3, 2 * n)) - 0.5
    wf = c["figure_strength"]
    spec = {"clean": np.linalg.eigvalsh(open_hamiltonian(n, v, w)).tolist(),
            "hopping": np.linalg.eigvalsh(open_hamiltonian(n, v + wf * r1[:n], w + wf * r2[:n - 1])).tolist(),
            "onsite": np.linalg.eigvalsh(open_hamiltonian(n, v, w, onsite=wf * r3)).tolist()}
    # finite-size study: <nu> versus N at strong hopping disorder; the infinite chain stays topological as long as
    # 1/xi_0 = <ln|w_n|> - <ln|v_n|> > 0 (Mondragon-Shem et al. 2014), which holds for all W with equal widths
    fs = []
    for wd in c["fs_strengths"]:
        for nn in c["fs_n"]:
            nus = [real_space_winding(open_hamiltonian(nn, v + wd * (rng.random(nn) - 0.5),
                                                       w + wd * (rng.random(nn - 1) - 0.5)), nn)
                   for _ in range(c["fs_realizations"])]
            fs.append({"W": wd, "N": nn, "nu_mean": float(np.mean(nus)), "frac_topological": float(np.mean(np.array(nus) > 0.5)),
                       "inv_xi0": mean_log_uniform(w, wd) - mean_log_uniform(v, wd),
                       "n_star": crossover_cells(v, w, wd)})
    inv_xi = [mean_log_uniform(w, x) - mean_log_uniform(v, x) for x in c["strengths"]]
    return {**res, "figure_spectra": spec, "figure_strength": wf, "finite_size": fs, "inv_xi0": inv_xi}
