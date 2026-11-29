"""Numerical experiments for Project 01. Each function answers one question and returns measured values
(plus arrays for figures). Units: hbar = m = 1."""

from __future__ import annotations

import time
from dataclasses import dataclass
from typing import Any

import numpy as np

from crank_nicolson import CrankNicolson
from split_operator import SplitOperator
from stationary import packet_average, resonances, sampled_edges, transmission_rect, transmission_tmm
from wavepacket import (
    absorber,
    current,
    double_barrier,
    double_barrier_edges,
    energy,
    free_gaussian,
    gaussian,
    make_grid,
    momentum_density,
    norm,
    rect_barrier,
)


def spectral_interp(psi_c: np.ndarray, x_c: np.ndarray, x_f: np.ndarray) -> np.ndarray:
    """Evaluate the band-limited (Fourier) interpolant of a coarse-grid function at fine-grid points. Needed because
    cell-centred grids of different spacing are not nested (plain subsampling would compare shifted functions)."""
    n, nf = len(x_c), len(x_f)
    c = np.fft.fft(psi_c)
    f = np.zeros(nf, complex)
    h = n // 2
    f[:h], f[-h:] = c[:h], c[-h:]
    kf = 2 * np.pi * np.fft.fftfreq(nf, d=x_f[1] - x_f[0])
    return np.fft.ifft(f * np.exp(1j * kf * (x_f[0] - x_c[0]))) * (nf / n)


def cn_discrete_prediction(psi0: np.ndarray, x: np.ndarray, dt: float, n_steps: int) -> np.ndarray:
    """Exact result of n Crank-Nicolson steps with the 3-point Laplacian on a periodic grid (V = 0): each Fourier mode
    is multiplied by ((1 - i dt w/2)/(1 + i dt w/2))^n with w(k) = (1 - cos k dx)/dx^2. Differs from the Dirichlet
    solver only through the far walls."""
    dx = x[1] - x[0]
    k = 2 * np.pi * np.fft.fftfreq(len(x), d=dx)
    w = (1 - np.cos(k * dx)) / dx**2
    return np.fft.ifft(np.fft.fft(psi0) * ((1 - 0.5j * dt * w) / (1 + 0.5j * dt * w)) ** n_steps)


def l2(a: np.ndarray, b: np.ndarray, dx: float) -> float:
    return float(np.sqrt(np.sum(np.abs(a - b) ** 2) * dx))


@dataclass
class Scattering:
    """Result of one wavepacket scattering run with absorbing boundaries."""

    t_flux: float  # int j(x_d, t) dt at a detector right of the barrier
    t_region: float  # P(x > x_R) at the end + probability absorbed on the right
    r_region: float
    remaining: float  # probability still between the detectors at the end
    times: np.ndarray
    p_well: np.ndarray  # probability between the barriers (double barrier) or inside the barrier
    seconds: float


def scatter(x: np.ndarray, v: np.ndarray, psi0: np.ndarray, dt: float, t_end: float, x_det: float,
            well: tuple[float, float], cap_start: float, cap_strength: float, solver: str = "split",
            every: int = 5) -> Scattering:
    """Propagate through the scattering region and measure transmission two independent ways.

    Flux: T = int_0^t_end j(x_d, t) dt (continuity equation). Region: T = P(x > x_d, t_end) + A_R, where A_R is
    the probability removed by the right absorber, A_R = int 2 <W>_R dt (d N/dt = -2 int W |psi|^2 for V - iW).
    """
    dx = x[1] - x[0]
    k = 2 * np.pi * np.fft.fftfreq(len(x), d=dx)
    w = absorber(x, cap_start, cap_strength)
    prop = SplitOperator(x, v, dt, w) if solver == "split" else CrankNicolson(x, v, dt, w)
    n_steps = int(round(t_end / dt))
    i_det = int(np.argmin(np.abs(x - x_det)))
    right, left = x > 0, x < 0
    in_well = (x > well[0]) & (x < well[1])
    flux, absorb_r, absorb_l, p_well, times = [], [], [], [], []
    psi = psi0.astype(complex)
    t0 = time.time()

    def record(n: int, ps: np.ndarray) -> None:
        dens = np.abs(ps) ** 2
        times.append(n * dt)
        if solver == "split":
            flux.append(float(current(ps, k)[i_det]))
        else:  # centered finite difference, consistent with the CN discretization
            flux.append(float(np.imag(np.conj(ps[i_det]) * (ps[i_det + 1] - ps[i_det - 1]) / (2 * dx))))
        absorb_r.append(2 * float(np.sum((w * dens)[right]) * dx))
        absorb_l.append(2 * float(np.sum((w * dens)[left]) * dx))
        p_well.append(float(np.sum(dens[in_well]) * dx))

    record(0, psi)
    for n in range(1, n_steps + 1):
        psi = prop.step(psi)
        if n % every == 0:
            record(n, psi)
    tt = np.array(times)
    dens = np.abs(psi) ** 2
    a_r = float(np.trapezoid(absorb_r, tt))
    a_l = float(np.trapezoid(absorb_l, tt))
    t_region = float(np.sum(dens[x > x_det]) * dx) + a_r
    r_region = float(np.sum(dens[x < -abs(x_det)]) * dx) + a_l
    remaining = float(np.sum(dens[(x >= -abs(x_det)) & (x <= x_det)]) * dx)
    return Scattering(float(np.trapezoid(flux, tt)), t_region, r_region, remaining, tt, np.array(p_well),
                      time.time() - t0)


# =========================================================================================== E1 free packet
def free_propagation(cfg: dict[str, Any]) -> dict[str, Any]:
    """Does each solver reproduce the exact free Gaussian (spreading, phase, norm)?"""
    c = cfg["free"]
    x, k, dx = make_grid(c["n"], c["length"])
    psi0 = gaussian(x, c["x0"], c["sigma"], c["k0"])
    v = np.zeros_like(x)
    so, cn = SplitOperator(x, v, c["dt"]), CrankNicolson(x, v, c["dt"])
    steps_per = int(round(c["t_sample"] / c["dt"]))
    ps, pc = psi0.copy(), psi0.copy()
    rows, snaps = [], {}
    for i in range(c["n_samples"] + 1):
        t = i * c["t_sample"]
        exact = free_gaussian(x, c["x0"], c["sigma"], c["k0"], t)
        pred = cn_discrete_prediction(psi0, x, c["dt"], i * steps_per)
        rows.append([t, l2(ps, exact, dx), l2(pc, exact, dx), norm(ps, dx) - 1, norm(pc, dx) - 1,
                     energy(ps, k, v, dx), cn.energy(pc, dx), l2(pc, pred, dx)])
        if i in (0, c["n_samples"] // 2, c["n_samples"]):
            snaps[f"t{t:g}"] = {"split": ps.copy(), "cn": pc.copy(), "exact": exact}
        if i < c["n_samples"]:
            ps, pc = so.evolve(ps, steps_per), cn.evolve(pc, steps_per)
    rows = np.array(rows)
    e_exact = 0.5 * (c["k0"] ** 2 + 1 / (4 * c["sigma"] ** 2))
    return {"x": x, "table": rows, "snapshots": snaps,
            "split_max_l2": float(rows[:, 1].max()), "cn_max_l2": float(rows[:, 2].max()),
            "split_norm_drift": float(np.abs(rows[:, 3]).max()), "cn_norm_drift": float(np.abs(rows[:, 4]).max()),
            "split_energy_rel_err": float(np.abs(rows[:, 5] - e_exact).max() / e_exact),
            "cn_energy_drift": float(np.abs(rows[:, 6] - rows[0, 6]).max() / abs(rows[0, 6])),
            "cn_vs_discrete_dispersion": float(rows[:, 7].max()),
            "cn_predicted_phase_error": float(c["k0"] ** 2 / 2 * (c["k0"] * dx) ** 2 / 12 * c["t_sample"] * c["n_samples"]),
            "energy_exact": e_exact, "cn_energy_discrete_t0": float(rows[0, 6])}


# =========================================================================================== E2 detailed single barrier
def single_barrier_detail(cfg: dict[str, Any]) -> dict[str, Any]:
    """One scattering event in position and momentum space; consistency of flux, region and momentum measures."""
    c, b = cfg["single_detail"], cfg["single_barrier"]
    x, k, dx = make_grid(c["n"], c["length"])
    v = rect_barrier(x, b["height"], b["width"])
    psi0 = gaussian(x, c["x0"], c["sigma"], c["k0"])
    so = SplitOperator(x, v, c["dt"])  # no absorber: the box is large enough for the time window
    snaps, mom, energies, norms = {}, {}, [], []
    steps = int(round(c["t_snapshot"] / c["dt"]))
    psi = psi0.copy()
    carpet = []
    for i in range(c["n_snapshots"] + 1):
        t = i * c["t_snapshot"]
        energies.append(energy(psi, k, v, dx))
        norms.append(norm(psi, dx))
        carpet.append(np.abs(psi[:: c["carpet_stride"]]) ** 2)
        if i in c["snapshot_indices"]:
            snaps[f"{t:g}"] = psi.copy()
            mom[f"{t:g}"] = momentum_density(psi, x, dx)
        if i < c["n_snapshots"]:
            psi = so.evolve(psi, steps)
    kk, pk = momentum_density(psi, x, dx)
    dk = kk[1] - kk[0]
    t_momentum = float(np.sum(pk[kk > 0]) * dk)
    t_position = float(np.sum(np.abs(psi[x > b["width"] / 2]) ** 2) * dx)
    stat = transmission_rect(c["k0"] ** 2 / 2, b["height"], b["width"])[0]
    avg = packet_average(c["k0"], c["sigma"], lambda e: transmission_rect(e, b["height"], b["width"]))
    w = absorber(x, c["cap_start"], c["cap_strength"])
    sc = scatter(x, v, psi0, c["dt"], c["t_end_flux"], c["x_det"], (-b["width"] / 2, b["width"] / 2),
                 c["cap_start"], c["cap_strength"])
    e_arr = np.array(energies)
    return {"x": x, "v": v, "snapshots": snaps, "momentum": mom, "carpet": np.array(carpet),
            "carpet_x": x[:: c["carpet_stride"]], "carpet_t": np.arange(len(carpet)) * c["t_snapshot"],
            "T_position_final": t_position, "T_momentum_final": t_momentum, "T_flux": sc.t_flux,
            "T_region": sc.t_region, "R_region": sc.r_region, "remaining": sc.remaining, "T_stationary_E0": float(stat),
            "T_bandwidth_average": avg, "energy_rel_drift": float(np.abs(e_arr - e_arr[0]).max() / e_arr[0]),
            "norm_drift": float(np.abs(np.array(norms) - 1).max()), "E0": c["k0"] ** 2 / 2,
            "absorber_max": float(w.max())}


# =========================================================================================== E3 single-barrier sweeps
def single_barrier_sweep(cfg: dict[str, Any]) -> dict[str, Any]:
    """Packet transmission vs k0 for several widths, compared with T(E0) and the bandwidth average."""
    c, b = cfg["sweep"], cfg["single_barrier"]
    x, _, dx = make_grid(c["n"], c["length"])
    out: dict[str, Any] = {"widths": c["widths"], "k0": c["k0"], "runs": []}
    for width in c["widths"]:
        v = rect_barrier(x, b["height"], width)
        ed, hs = sampled_edges(x, v)
        for k0 in c["k0"]:
            psi0 = gaussian(x, c["x0"], c["sigma"], k0)
            sk = 1 / (2 * c["sigma"])
            t_end = (abs(c["x0"]) + c["x_det"] + 6 * c["sigma"]) / max(k0 - 4 * sk, 0.25)
            sc = scatter(x, v, psi0, c["dt"], t_end, c["x_det"], (-width / 2, width / 2), c["cap_start"],
                         c["cap_strength"])
            out["runs"].append({
                "width": width, "k0": k0, "E0": k0**2 / 2, "T_flux": sc.t_flux, "T_region": sc.t_region,
                "R_region": sc.r_region, "remaining": sc.remaining,
                "T_stationary_E0": float(transmission_rect(k0**2 / 2, b["height"], width)[0]),
                "T_avg_continuum": packet_average(k0, c["sigma"], lambda e: transmission_rect(e, b["height"], width)),
                "T_avg_sampled": packet_average(k0, c["sigma"], lambda e: transmission_tmm(e, ed, hs)),
                "t_end": t_end, "seconds": sc.seconds})
    return out


# =========================================================================================== E4 double barrier
def double_barrier_study(cfg: dict[str, Any]) -> dict[str, Any]:
    """Resonances (TMM), packet transmission vs bandwidth, and the resonance lifetime from the decay of the well."""
    c, d = cfg["double"], cfg["double_barrier"]
    ed, hs = double_barrier_edges(d["height"], d["width"], d["separation"])
    e = np.linspace(c["e_min"], d["height"], c["n_energy"])
    t_e = transmission_tmm(e, ed, hs)
    res = resonances(e, t_e, 0.3)
    target = res[c["resonance_index"]]
    k_res = float(np.sqrt(2 * target["energy"]))
    # Separation scan (stationary): resonance positions vs well width
    seps = np.linspace(*c["separation_scan"])
    e_scan = np.linspace(c["e_min"], d["height"], c["n_energy_scan"])
    heat = np.array([transmission_tmm(e_scan, *double_barrier_edges(d["height"], d["width"], s_)) for s_ in seps])
    runs = []
    for sigma in c["sigmas"]:
        n = int(c["n_per_sigma"].get(str(sigma), c["n_default"]))
        length = float(c["length_per_sigma"].get(str(sigma), c["length_default"]))
        x, _, dx = make_grid(n, length)
        v = double_barrier(x, d["height"], d["width"], d["separation"])
        x0 = -(d["separation"] / 2 + d["width"] + 6 * sigma + 10)
        psi0 = gaussian(x, x0, sigma, k_res)
        sk = 1 / (2 * sigma)
        t_end = (abs(x0) + c["x_det"] + 6 * sigma) / max(k_res - 4 * sk, 0.3) + c["decay_lifetimes"] / target["fwhm"]
        sc = scatter(x, v, psi0, c["dt"], t_end, c["x_det"], (-d["separation"] / 2, d["separation"] / 2),
                     length / 2 - c["cap_width"], c["cap_strength"], every=10)
        es, hs_s = sampled_edges(x, v)
        runs.append({"sigma": sigma, "sigma_E": k_res * sk, "T_flux": sc.t_flux, "T_region": sc.t_region,
                     "R_region": sc.r_region, "remaining": sc.remaining, "t_end": t_end, "n": n, "length": length,
                     "T_avg_continuum": packet_average(k_res, sigma, lambda en: transmission_tmm(en, ed, hs)),
                     "T_avg_sampled": packet_average(k_res, sigma, lambda en: transmission_tmm(en, es, hs_s), nk=8001),
                     "times": sc.times, "p_well": sc.p_well, "seconds": sc.seconds})
    # Lifetime from the decay of the well probability for the broadest-bandwidth run (cleanest exponential tail)
    lt = runs[c["lifetime_run"]]
    tt, pw = lt["times"], lt["p_well"]
    peak = int(np.argmax(pw))
    mask = (tt > tt[peak] + c["fit_start_after_peak"]) & (pw > pw[peak] * c["fit_floor"])
    slope, intercept = np.polyfit(tt[mask], np.log(pw[mask]), 1)
    # k0 scan across the resonance for two bandwidths
    scans = {}
    for sigma in c["scan_sigmas"]:
        n = int(c["n_per_sigma"].get(str(sigma), c["n_default"]))
        length = float(c["length_per_sigma"].get(str(sigma), c["length_default"]))
        x, _, dx = make_grid(n, length)
        v = double_barrier(x, d["height"], d["width"], d["separation"])
        rows = []
        for k0 in np.linspace(k_res - c["scan_halfwidth"], k_res + c["scan_halfwidth"], c["scan_points"]):
            x0 = -(d["separation"] / 2 + d["width"] + 6 * sigma + 10)
            sk = 1 / (2 * sigma)
            t_end = (abs(x0) + c["x_det"] + 6 * sigma) / max(k0 - 4 * sk, 0.3) + c["decay_lifetimes"] / target["fwhm"]
            sc = scatter(x, v, gaussian(x, x0, sigma, k0), c["dt"], t_end, c["x_det"],
                         (-d["separation"] / 2, d["separation"] / 2), length / 2 - c["cap_width"],
                         c["cap_strength"], every=10)
            rows.append([k0, k0**2 / 2, sc.t_flux, sc.t_region,
                         packet_average(k0, sigma, lambda en: transmission_tmm(en, ed, hs))])
        scans[str(sigma)] = np.array(rows)
    return {"energy": e, "T": t_e, "resonances": res, "target": target, "k_res": k_res, "runs": runs,
            "gamma_fit": float(-slope), "gamma_tmm": target["fwhm"], "lifetime_fit_window": [float(tt[mask][0]),
                                                                                         float(tt[mask][-1])],
            "lifetime_run_sigma": lt["sigma"], "sep_scan": seps, "e_scan": e_scan, "heatmap": heat, "k0_scans": scans,
            "fit_intercept": float(intercept)}


# =========================================================================================== E5 independent solvers
def solver_comparison(cfg: dict[str, Any]) -> dict[str, Any]:
    """Split-operator (spectral, periodic) vs Crank-Nicolson (finite difference, Dirichlet): same physics?"""
    c, b = cfg["solvers"], cfg["single_barrier"]
    out: dict[str, Any] = {"runs": []}
    for n in c["n_values"]:
        x, _, dx = make_grid(n, c["length"])
        v = rect_barrier(x, b["height"], b["width"])
        psi0 = gaussian(x, c["x0"], c["sigma"], c["k0"])
        # sharp barrier: the split operator needs dt ~ 1/E_max ~ dx^2 (see writeup.md), CN keeps dt fixed
        dt_split = c["dt"] * (dx / c["dx_base"]) ** 2
        so = SplitOperator(x, v, dt_split)
        cn = CrankNicolson(x, v, c["dt"])
        ps = so.evolve(psi0, int(round(c["t_compare"] / dt_split)))
        pc = cn.evolve(psi0.copy(), int(round(c["t_compare"] / c["dt"])))
        t_cn = scatter(x, v, psi0, c["dt"], c["t_end"], c["x_det"], (-b["width"] / 2, b["width"] / 2), c["cap_start"],
                       c["cap_strength"], solver="cn")
        t_so = scatter(x, v, psi0, dt_split, c["t_end"], c["x_det"], (-b["width"] / 2, b["width"] / 2), c["cap_start"],
                       c["cap_strength"], every=max(1, int(round(0.05 / dt_split))))
        out["runs"].append({"n": n, "dx": dx, "dt_split": dt_split, "density_l2": l2(np.abs(ps), np.abs(pc), dx),
                            "T_split": t_so.t_flux, "T_cn": t_cn.t_flux, "x": x[::8], "rho_split": np.abs(ps[::8]) ** 2,
                            "rho_cn": np.abs(pc[::8]) ** 2})
    return out


# =========================================================================================== E6 convergence
def convergence(cfg: dict[str, Any]) -> dict[str, Any]:
    """Temporal order of both solvers, spatial convergence of the spectral method for sharp vs smooth barriers,
    and spatial order of the finite-difference solver."""
    c, b = cfg["convergence"], cfg["single_barrier"]
    out: dict[str, Any] = {}
    # (a) dt refinement, split operator: smooth barrier (asymptotic regime) and sharp barrier (artifact-dominated)
    x, _, dx = make_grid(c["n_dt"], c["length"])
    psi0 = gaussian(x, c["x0"], c["sigma"], c["k0"])
    for label, edge in (("split_dt", c["smooth_edge"]), ("split_dt_sharp", 0.0)):
        vv = rect_barrier(x, b["height"], b["width"], edge=edge)
        ref = SplitOperator(x, vv, c["dt_ref"]).evolve(psi0, int(round(c["t"] / c["dt_ref"])))
        errs = [l2(SplitOperator(x, vv, dt).evolve(psi0, int(round(c["t"] / dt))), ref, dx) for dt in c["dts"]]
        out[label] = {"dt": c["dts"], "err": errs, "order": float(np.polyfit(np.log(c["dts"]), np.log(errs), 1)[0])}
    v = rect_barrier(x, b["height"], b["width"])
    # (b) dt refinement, CN (same spatial grid, so only time error)
    ref_cn = CrankNicolson(x, v, c["dt_ref"]).evolve(psi0, int(round(c["t"] / c["dt_ref"])))
    errs_cn = [l2(CrankNicolson(x, v, dt).evolve(psi0, int(round(c["t"] / dt))), ref_cn, dx) for dt in c["dts"]]
    out["cn_dt"] = {"dt": c["dts"], "err": errs_cn,
                    "order": float(np.polyfit(np.log(c["dts"]), np.log(errs_cn), 1)[0])}
    # (c) grid refinement, split operator, same dt everywhere so the time error cancels; coarse solutions are
    #     compared at the fine-grid points through their spectral interpolant (cell-centred grids are not nested)
    for label, edge in (("sharp", 0.0), ("smooth", c["smooth_edge"])):
        n_ref = c["n_values"][-1] * 2
        xr, _, dxr = make_grid(n_ref, c["length"])
        vr = rect_barrier(xr, b["height"], b["width"], edge=edge)
        pr = SplitOperator(xr, vr, c["dt_space"]).evolve(gaussian(xr, c["x0"], c["sigma"], c["k0"]),
                                                         int(round(c["t"] / c["dt_space"])))
        e_n = []
        for n in c["n_values"]:
            xs, _, dxs = make_grid(n, c["length"])
            vs = rect_barrier(xs, b["height"], b["width"], edge=edge)
            ps_ = SplitOperator(xs, vs, c["dt_space"]).evolve(gaussian(xs, c["x0"], c["sigma"], c["k0"]),
                                                              int(round(c["t"] / c["dt_space"])))
            e_n.append(l2(spectral_interp(ps_, xs, xr), pr, dxr))
        dxs_ = [c["length"] / n for n in c["n_values"]]
        out[f"split_dx_{label}"] = {"dx": dxs_, "err": e_n}
    # (d) grid refinement, CN, free packet vs exact solution (dt small so the time error is negligible)
    e_cn = []
    for n in c["n_values"]:
        xs, _, dxs = make_grid(n, c["length"])
        p = CrankNicolson(xs, np.zeros_like(xs), c["dt_space"]).evolve(gaussian(xs, c["x0"], c["sigma"], c["k0"]),
                                                                        int(round(c["t"] / c["dt_space"])))
        e_cn.append(l2(p, free_gaussian(xs, c["x0"], c["sigma"], c["k0"], c["t"]), dxs))
    dxs_ = [c["length"] / n for n in c["n_values"]]
    out["cn_dx"] = {"dx": dxs_, "err": e_cn, "order": float(np.polyfit(np.log(dxs_), np.log(e_cn), 1)[0])}
    # (e) packet transmission vs dt
    x, _, dx = make_grid(c["n_dt"], c["length"])
    v = rect_barrier(x, b["height"], b["width"])
    out["T_vs_dt"] = [{"dt": dt, "T": scatter(x, v, psi0, dt, c["t_scatter"], c["x_det"], (-0.5, 0.5),
                                               c["cap_start"], c["cap_strength"]).t_flux} for dt in c["dts_T"]]
    return out


# =========================================================================================== E7 boundaries
def boundary_effects(cfg: dict[str, Any]) -> dict[str, Any]:
    """Periodic wraparound without absorption, and residual reflection of the absorbing potential."""
    c = cfg["boundaries"]
    x, _, dx = make_grid(c["n"], c["length"])
    psi0 = gaussian(x, c["x0"], c["sigma"], c["k0"])
    so = SplitOperator(x, np.zeros_like(x), c["dt"])
    steps = int(round(c["t_sample"] / c["dt"]))
    carpet, behind = [], []
    psi = psi0.copy()
    for _ in range(c["n_samples"]):
        carpet.append(np.abs(psi[:: c["stride"]]) ** 2)
        behind.append(float(np.sum(np.abs(psi[x < c["x0"] - 5 * c["sigma"]]) ** 2) * dx))
        psi = so.evolve(psi, steps)
    refl = []
    for k0 in c["cap_k0"]:
        for eta in c["cap_strengths"]:
            xs, _, dxs = make_grid(c["cap_n"], c["cap_length"])
            start = c["cap_length"] / 2 - c["cap_width"]
            w = absorber(xs, start, eta)
            p0 = gaussian(xs, 0.0, c["cap_sigma"], k0)
            sp = SplitOperator(xs, np.zeros_like(xs), c["dt"], w)
            t_out = 2.5 * (c["cap_length"] / 2 + c["cap_width"]) / (k0 - 3 / (2 * c["cap_sigma"]))
            p = sp.evolve(p0, int(round(t_out / c["dt"])))
            inner = np.where(np.abs(xs) < start, p, 0)
            kk, pk = momentum_density(inner, xs, dxs)
            dk = kk[1] - kk[0]
            # the initial packet has no k < 0 content (k0 >> sigma_k), so left-moving probability = reflection
            refl.append({"k0": k0, "eta": eta, "reflected": float(np.sum(pk[kk < 0]) * dk),
                         "absorbed": 1 - norm(p, dxs), "t_out": t_out})
    return {"carpet": np.array(carpet), "carpet_x": x[:: c["stride"]],
            "carpet_t": np.arange(c["n_samples"]) * c["t_sample"], "behind": np.array(behind), "cap": refl}
