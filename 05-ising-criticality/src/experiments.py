"""Experiments E1-E7 of Project 05. Each experiment takes its config section and returns JSON-serializable data.
Independent Markov chains run in parallel worker processes; all analysis happens here, after the chains finish."""

from __future__ import annotations

import math
import multiprocessing as mp_
import time

import numpy as np
from scipy.stats import chi2 as chi2_dist

import exact
import ising
import rg
import stats

WORKERS = 2


def _seed(base: int, *tag: int) -> int:
    return int(np.random.SeedSequence([base, *tag]).generate_state(1)[0])


def _pool_map(fn, tasks):
    """Run tasks (dicts) in parallel, most expensive first; results in task order."""
    order = sorted(range(len(tasks)), key=lambda i: -tasks[i].get("cost", 1.0))
    with mp_.get_context("fork").Pool(WORKERS) as pool:
        res = pool.map(fn, [tasks[i] for i in order], chunksize=1)
    out = [None] * len(tasks)
    for i, r in zip(order, res):
        out[i] = r
    return out


def warm_up() -> None:
    """Compile the numba kernels once in the parent so forked workers reuse them."""
    for algo in ("metropolis", "wolff"):
        ising.simulate(4, 2.5, algo, 2, 2, 1)
    ising.state_histogram(np.ones((2, 2), np.int8), 0.4, 0.0, 0, 2, 1, 1)
    ising.run_snapshots(np.ones((4, 4), np.int8), 0.4, 1, 1, 1, 1)


# ---------------------------------------------------------------- moments, reweighting, jackknife
def rw_block_sums(E: np.ndarray, M: np.ndarray, beta0: float, beta1: float, nb: int) -> np.ndarray:
    """Per-block sums of w * (1, E, E^2, |M|, M^2, M^4) with single-histogram weights w = exp(-(beta1-beta0) E).
    E, M are totals per sweep (not per spin). beta1 = beta0 gives plain block sums."""
    x = -(beta1 - beta0) * E
    w = np.exp(x - x.max())
    cols = np.stack([w, w * E, w * E**2, w * np.abs(M), w * M**2, w * M**4], axis=1)
    b = len(E) // nb
    return cols[: b * nb].reshape(nb, b, 6).sum(axis=1)


def derived(S: np.ndarray, N: int, beta: float) -> dict[str, np.ndarray]:
    """Thermodynamic estimates from summed moments S[..., 6] (per spin where applicable)."""
    w = S[..., 0]
    E, E2, aM, M2, M4 = (S[..., i] / w for i in range(1, 6))
    return {"e": E / N, "c": beta**2 * (E2 - E**2) / N, "abs_m": aM / N, "chi": beta * M2 / N,
            "chi_conn": beta * (M2 - aM**2) / N, "binder": 1 - M4 / (3 * M2**2), "m2": M2 / N**2}


def jackknife_derived(Sb: np.ndarray, N: int, beta: float) -> dict[str, tuple[float, float]]:
    nb = len(Sb)
    tot = Sb.sum(axis=0)
    full = derived(tot, N, beta)
    loo = derived(tot[None, :] - Sb, N, beta)
    out = {}
    for k in full:
        mean = loo[k].mean()
        out[k] = (float(nb * full[k] - (nb - 1) * mean), float(math.sqrt((nb - 1) / nb * np.sum((loo[k] - mean) ** 2))))
    return out


def _loo(Sb: np.ndarray) -> np.ndarray:
    """Full sum (row 0) followed by the nb leave-one-out sums."""
    tot = Sb.sum(axis=0)
    return np.vstack([tot[None, :], tot[None, :] - Sb])


# ---------------------------------------------------------------- chain workers
def chain_series(t: dict) -> dict:
    """One chain: per-sweep total energy and magnetization; optional block-spin observables every `every` sweeps."""
    t0 = time.time()
    s, a, k = ising.prepare(t["L"], t["T"], t["algo"], t["n_eq"], t["seed"], t.get("h", 0.0), t.get("start", "hot"))
    beta, h = 1.0 / t["T"], t.get("h", 0.0)
    levels, every = t.get("levels", 0), t.get("every", 0)
    if not levels:
        E, M, fl = ising.run(s, beta, h, a, t["n"], k)
        blk = None
    else:
        rng = np.random.default_rng(t["seed"] + 1)
        parts, blk = [], []
        for _ in range(t["n"] // every):
            parts.append(ising.run(s, beta, h, a, every, k))
            blk.append(rg.level_observables(s, levels, rng))
        E, M, fl = (np.concatenate([p[i] for p in parts]) for i in range(3))
        blk = np.array(blk)
    E = E + h * M  # store the interaction energy; the field term is known from M
    return {**{k_: v for k_, v in t.items() if k_ != "cost"}, "E": E, "M": M, "flipped": fl, "k": k,
            "blocked": blk, "runtime_s": time.time() - t0}


def chain_histogram(t: dict) -> dict:
    s, a, k = ising.prepare(t["L"], t["T"], t["algo"], t["n_eq"], t["seed"], t.get("h", 0.0))
    counts = ising.state_histogram(s, 1.0 / t["T"], t.get("h", 0.0), a, t["n"], t["every"], k)
    return {**t, "counts": counts}


def chain_hysteresis(t: dict) -> dict:
    s, _, _ = ising.prepare(t["L"], t["T"], "metropolis", 0, t["seed"], 0.0, "cold")
    out = []
    for h in t["h_path"]:
        _, M, _ = ising.run(s, 1.0 / t["T"], float(h), 0, t["sweeps_per_h"], 1)
        out.append(float(M[-t["sweeps_per_h"] // 2:].mean() / s.size))
    return {**t, "m": out}


# ---------------------------------------------------------------- E1 exact enumeration
def exact_small(cfg: dict) -> dict:
    curves = {}
    Tg = np.linspace(cfg["T_curve"][0], cfg["T_curve"][1], cfg["T_curve"][2])
    for L in cfg["L_exact"]:
        e, m = exact.enumerate_states(L)
        curves[L] = {k: [exact.thermodynamics(e, m, L * L, T)[k] for T in Tg] for k in ("e", "c", "abs_m", "binder")}
    e4, m4 = exact.enumerate_states(4)
    tasks = [{"L": 4, "T": T, "algo": algo, "n_eq": 1000, "n": cfg["n_mc"], "seed": _seed(cfg["seed"], i, j)}
             for i, T in enumerate(cfg["T_mc"]) for j, algo in enumerate(("metropolis", "wolff"))]
    hist_tasks = [{**h, "L": 3, "n_eq": 1000, "n": cfg["hist_samples"], "every": cfg["hist_every"],
                   "seed": _seed(cfg["seed"], 99, i)} for i, h in enumerate(cfg["histograms"])]
    res = _pool_map(chain_series, tasks)
    hres = _pool_map(chain_histogram, hist_tasks)
    rows = []
    for r in res:
        ex = exact.thermodynamics(e4, m4, 16, r["T"])
        jk = jackknife_derived(rw_block_sums(r["E"], r["M"], 1 / r["T"], 1 / r["T"], cfg["n_blocks"]), 16, 1 / r["T"])
        row = {"T": r["T"], "algo": r["algo"], "k": r["k"]}
        for q in ("e", "c", "abs_m", "binder"):
            row[q], row[q + "_err"], row[q + "_exact"] = jk[q][0], jk[q][1], ex[q]
            row[q + "_z"] = (jk[q][0] - ex[q]) / jk[q][1]
        row["tau_abs_m"] = stats.tau_int(np.abs(r["M"]))[0]
        rows.append(row)
    hist, arrays = [], {}
    for h in hres:
        p = exact.state_probabilities(3, h["T"], h.get("h", 0.0))
        n = h["counts"].sum()
        expct = n * p
        keep = expct >= 5
        obs = np.append(h["counts"][keep], h["counts"][~keep].sum())
        exp_ = np.append(expct[keep], expct[~keep].sum())
        if exp_[-1] < 5:  # merge the pooled tail into the smallest kept bin if still too small
            obs, exp_ = obs[:-1], exp_[:-1]
            obs[np.argmin(exp_)] += h["counts"][~keep].sum()
            exp_[np.argmin(exp_)] += expct[~keep].sum()
        c2 = float(np.sum((obs - exp_) ** 2 / exp_))
        dof = len(obs) - 1
        arrays[(h["T"], h.get("h", 0.0), h["algo"])] = (p, h["counts"] / n)
        hist.append({"T": h["T"], "h": h.get("h", 0.0), "algo": h["algo"], "samples": int(n), "every": h["every"],
                     "chi2": c2, "dof": dof, "p_value": float(chi2_dist.sf(c2, dof)),
                     "total_variation": float(0.5 * np.abs(h["counts"] / n - p).sum()),
                     "states_visited": int((h["counts"] > 0).sum())})
    return {"T_curve": Tg.tolist(), "curves": curves, "mc_vs_exact": rows, "detailed_balance": hist, "_hist_arrays": arrays,
            "max_abs_z": max(abs(r[q + "_z"]) for r in rows for q in ("e", "c", "abs_m", "binder"))}


# ---------------------------------------------------------------- E2 Onsager / Yang
def onsager(cfg: dict) -> dict:
    tasks = [{"L": cfg["L"], "T": T, "algo": "wolff", "n_eq": cfg["n_eq"], "n": cfg["n"], "seed": _seed(cfg["seed"], i)}
             for i, T in enumerate(cfg["T"])]
    rows = []
    N = cfg["L"] ** 2
    for r in _pool_map(chain_series, tasks):
        jk = jackknife_derived(rw_block_sums(r["E"], r["M"], 1 / r["T"], 1 / r["T"], cfg["n_blocks"]), N, 1 / r["T"])
        e_ons, m_yang = exact.onsager_energy(r["T"]), exact.yang_magnetization(r["T"])
        rows.append({"T": r["T"], "e": jk["e"][0], "e_err": jk["e"][1], "e_onsager": e_ons,
                     "e_z": (jk["e"][0] - e_ons) / jk["e"][1], "abs_m": jk["abs_m"][0], "abs_m_err": jk["abs_m"][1],
                     "m_yang": m_yang, "m_z": (jk["abs_m"][0] - m_yang) / jk["abs_m"][1] if r["T"] < exact.TC else None,
                     "c": jk["c"][0], "c_err": jk["c"][1], "k": r["k"], "runtime_s": r["runtime_s"]})
    return {"L": cfg["L"], "rows": rows}


# ---------------------------------------------------------------- E3 autocorrelation and critical slowing down
def autocorrelation(cfg: dict) -> dict:
    tasks = []
    for algo, sizes in cfg["sizes"].items():
        for i, (L, n) in enumerate(sizes):
            tasks.append({"L": L, "T": exact.TC, "algo": algo, "n_eq": cfg["n_eq"], "n": n,
                          "seed": _seed(cfg["seed"], i, 0 if algo == "metropolis" else 1),
                          "cost": n * L * L * (1.0 if algo == "metropolis" else 3.5)})
    rows, acf, blocking = [], {}, None
    for r in _pool_map(chain_series, tasks):
        n = len(r["E"])
        row = {"algo": r["algo"], "L": r["L"], "n": n, "k": r["k"], "runtime_s": r["runtime_s"],
               "us_per_sweep": 1e6 * r["runtime_s"] / (n + cfg["n_eq"])}
        for name, x in (("abs_m", np.abs(r["M"])), ("e", r["E"])):
            tau, W = stats.tau_int(x)
            row["tau_" + name], row["tau_" + name + "_err"] = tau, tau * math.sqrt(2 * (2 * W + 1) / n)
            row["n_over_tau_" + name] = n / tau
        jk = jackknife_derived(rw_block_sums(r["E"], r["M"], 1 / exact.TC, 1 / exact.TC, cfg["n_blocks"]), r["L"] ** 2,
                               1 / exact.TC)
        for q in ("e", "binder", "chi", "abs_m"):
            row[q], row[q + "_err"] = jk[q]
        if r["algo"] == "wolff":
            row["mean_flipped_per_N"] = float(r["flipped"].mean() / r["L"] ** 2)
        rows.append(row)
        if r["L"] == cfg["acf_L"]:
            acf[r["algo"]] = stats.autocorrelation(np.abs(r["M"]))[: cfg["acf_len"]].tolist()
        if r["L"] == cfg["blocking_L"] and r["algo"] == "metropolis":
            x = np.abs(r["M"]) / r["L"] ** 2
            curve = stats.blocking_curve(x)
            naive = curve[0][1]
            tau = row["tau_abs_m"]
            blocking = {"curve": curve, "naive_error": naive, "tau_error": naive * math.sqrt(2 * tau),
                        "plateau_error": float(np.mean([c[1] for c in curve[-4:-1]])), "tau": tau}
    fits = {}
    for algo in cfg["sizes"]:
        for q in ("abs_m", "e"):
            rr = sorted([r for r in rows if r["algo"] == algo and r["L"] >= cfg["fit_L_min"]], key=lambda r: r["L"])
            x = np.log([r["L"] for r in rr])
            y = np.log([r["tau_" + q] for r in rr])
            sy = np.array([r["tau_" + q + "_err"] / r["tau_" + q] for r in rr])
            f = stats.weighted_linear_fit(x, y, sy)
            fits[f"{algo}_{q}"] = {"z": f["b"], "z_err": f["sb"], "chi2_dof": f["chi2_dof"], "L": [r["L"] for r in rr]}
    return {"rows": sorted(rows, key=lambda r: (r["algo"], r["L"])), "fits": fits, "acf": acf, "blocking": blocking}


# ---------------------------------------------------------------- E4 finite-size scaling + E6 block-spin data
def finite_size_scaling(cfg: dict) -> dict:
    Ts = sorted(set(np.round(np.arange(cfg["T_min"], cfg["T_max"] + 1e-9, cfg["T_step"]), 6).tolist()) | {exact.TC})
    tasks = []
    for i, L in enumerate(cfg["L"]):
        lev = int(round(math.log2(L / cfg["rg_final_min"]))) if L >= cfg["rg_L_min"] else 0
        for j, T in enumerate(Ts):
            tasks.append({"L": L, "T": T, "algo": "wolff", "n_eq": cfg["n_eq"], "n": cfg["n"][str(L)],
                          "seed": _seed(cfg["seed"], i, j), "levels": lev, "every": cfg["rg_every"] if lev else 0,
                          "cost": cfg["n"][str(L)] * L * L})
    res = _pool_map(chain_series, tasks)
    nb = cfg["n_blocks"]
    by = {(r["L"], r["T"]): r for r in res}
    grid = {}
    for (L, T), r in sorted(by.items()):
        jk = jackknife_derived(rw_block_sums(r["E"], r["M"], 1 / T, 1 / T, nb), L * L, 1 / T)
        grid.setdefault(L, []).append({"T": T, **{k: v[0] for k, v in jk.items()}, **{k + "_err": v[1] for k, v in jk.items()},
                                       "tau_abs_m": stats.tau_int(np.abs(r["M"]))[0], "n": len(r["E"]), "k": r["k"]})

    def rw_sums(L: int, T: float) -> np.ndarray:
        """Leave-one-out moment sums at T, reweighted from the nearest simulated temperature."""
        T0 = min(Ts, key=lambda t: abs(t - T))
        r = by[(L, T0)]
        return _loo(rw_block_sums(r["E"], r["M"], 1 / T0, 1 / T, nb))

    # reweighting self-consistency: U at each interior grid point from its neighbour vs direct
    rw_check = []
    for L in cfg["L"]:
        for a_, b_ in zip(Ts[:-1], Ts[1:]):
            if abs(b_ - a_) > cfg["T_step"] * 0.6:
                continue
            r = by[(L, a_)]
            Sb = rw_block_sums(r["E"], r["M"], 1 / a_, 1 / b_, nb)
            u_rw = jackknife_derived(Sb, L * L, 1 / b_)["binder"]
            d = next(g for g in grid[L] if g["T"] == b_)
            rw_check.append({"L": L, "from": a_, "to": b_, "z": (u_rw[0] - d["binder"]) / math.hypot(u_rw[1], d["binder_err"])})

    # Binder crossings of (L, 2L) with paired-deletion jackknife
    scan = np.arange(cfg["cross_window"][0], cfg["cross_window"][1] + 1e-12, cfg["cross_step"])
    U = {L: np.array([derived(rw_sums(L, T), L * L, 1 / T)["binder"] for T in scan]) for L in cfg["L"]}  # (scan, nb+1)
    crossings = []
    for L in cfg["L"]:
        if 2 * L not in U:
            continue
        d = U[L] - U[2 * L]
        roots = []
        for col in range(d.shape[1]):
            g = d[:, col]
            idx = np.where(np.sign(g[:-1]) != np.sign(g[1:]))[0]
            roots.append(float(scan[idx[0]] - g[idx[0]] * (scan[idx[0] + 1] - scan[idx[0]]) / (g[idx[0] + 1] - g[idx[0]]))
                         if len(idx) else float("nan"))
        full, loo = roots[0], np.array(roots[1:])
        err = math.sqrt((nb - 1) / nb * np.nansum((loo - np.nanmean(loo)) ** 2))
        u_star = float(np.interp(full, scan, U[L][:, 0]))
        crossings.append({"L": L, "L2": 2 * L, "T_cross": full, "T_cross_err": err, "U_cross": u_star,
                          "dev_from_Tc": full - exact.TC, "z": (full - exact.TC) / err})

    # observables at exact Tc and Binder slope dU/dT (reweighted finite difference)
    at_tc, dT = [], cfg["slope_dT"]
    for L in cfg["L"]:
        jk = jackknife_derived(rw_block_sums(by[(L, exact.TC)]["E"], by[(L, exact.TC)]["M"], 1 / exact.TC, 1 / exact.TC, nb),
                               L * L, 1 / exact.TC)
        up = derived(rw_sums(L, exact.TC + dT), L * L, 1 / (exact.TC + dT))["binder"]
        dn = derived(rw_sums(L, exact.TC - dT), L * L, 1 / (exact.TC - dT))["binder"]
        sl = -(up - dn) / (2 * dT)  # -dU/dT > 0
        sl_err = math.sqrt((nb - 1) / nb * np.sum((sl[1:] - sl[1:].mean()) ** 2))
        at_tc.append({"L": L, **{k: v[0] for k, v in jk.items()}, **{k + "_err": v[1] for k, v in jk.items()},
                      "binder_slope": float(sl[0]), "binder_slope_err": float(sl_err)})

    def fit_power(key: str, L_min: int, log_x: bool = True) -> dict:
        rr = [r for r in at_tc if r["L"] >= L_min]
        x = np.log([r["L"] for r in rr])
        y = np.array([math.log(r[key]) if log_x else r[key] for r in rr])
        sy = np.array([r[key + "_err"] / r[key] if log_x else r[key + "_err"] for r in rr])
        f = stats.weighted_linear_fit(x, y, sy)
        boot = stats.bootstrap_fit(x, y, sy, lambda xx, yy: np.polyfit(xx, yy, 1, w=1 / sy)[0], cfg["n_bootstrap"],
                                   np.random.default_rng(cfg["seed"]))
        return {"slope": f["b"], "slope_err": f["sb"], "slope_err_bootstrap": float(boot.std()), "intercept": f["a"],
                "chi2_dof": f["chi2_dof"], "L": [r["L"] for r in rr]}

    exps = {}
    for L_min in cfg["fit_L_min"]:
        gm = fit_power("chi", L_min)
        bm = fit_power("abs_m", L_min)
        nu = fit_power("binder_slope", L_min)
        cl = fit_power("c", L_min, log_x=False)
        inv_nu = nu["slope"]
        exps[str(L_min)] = {
            "gamma_over_nu": gm["slope"], "gamma_over_nu_err": gm["slope_err"], "gamma_over_nu_chi2": gm["chi2_dof"],
            "beta_over_nu": -bm["slope"], "beta_over_nu_err": bm["slope_err"], "beta_over_nu_chi2": bm["chi2_dof"],
            "one_over_nu": inv_nu, "one_over_nu_err": nu["slope_err"], "one_over_nu_chi2": nu["chi2_dof"],
            "nu": 1 / inv_nu, "nu_err": nu["slope_err"] / inv_nu**2,
            "eta": 2 - gm["slope"], "eta_err": gm["slope_err"],
            "gamma": gm["slope"] / inv_nu,
            "gamma_err": math.hypot(gm["slope_err"] / inv_nu, gm["slope"] * nu["slope_err"] / inv_nu**2),
            "beta": -bm["slope"] / inv_nu,
            "beta_err": math.hypot(bm["slope_err"] / inv_nu, bm["slope"] * nu["slope_err"] / inv_nu**2),
            "c_log_slope": cl["slope"], "c_log_slope_err": cl["slope_err"], "c_log_chi2": cl["chi2_dof"],
            "bootstrap_err": {"gamma_over_nu": gm["slope_err_bootstrap"], "beta_over_nu": bm["slope_err_bootstrap"],
                              "one_over_nu": nu["slope_err_bootstrap"]},
            "L": gm["L"]}
        # alpha = 0: C ~ (8/pi) ln L * const; Ferdinand-Fisher amplitude 8/(pi T_c^2 ... ) reported only as a slope

    # susceptibility peaks (chi_conn) from reweighted scan
    peaks = []
    for L in cfg["L"]:
        cc = np.array([derived(rw_sums(L, T), L * L, 1 / T)["chi_conn"] for T in scan])
        i = np.argmax(cc[:, 0], axis=0)
        loo = np.array([scan[np.argmax(cc[:, j + 1])] for j in range(nb)])
        peaks.append({"L": L, "T_peak": float(scan[i]), "T_peak_err": float(math.sqrt((nb - 1) / nb * np.sum((loo - loo.mean()) ** 2))),
                      "chi_peak": float(cc[i, 0]), "at_scan_edge": bool(i in (0, len(scan) - 1))})

    # block-spin observables for the RG experiment
    rgdata = {}
    for (L, T), r in by.items():
        if r["blocked"] is not None:
            b = r["blocked"]
            bm = stats.blocks(b, nb)
            rgdata.setdefault(L, []).append({"T": T, "mean": b.mean(axis=0).tolist(),
                                             "err": (bm.std(axis=0, ddof=1) / math.sqrt(nb)).tolist(),
                                             "n_snapshots": len(b)})
    for L in rgdata:
        rgdata[L].sort(key=lambda d: d["T"])
    return {"T_grid": Ts, "grid": grid, "crossings": crossings, "at_tc": at_tc, "exponents": exps, "chi_peaks": peaks,
            "reweighting_check": rw_check, "scan": scan.tolist(),
            "binder_scan": {L: U[L][:, 0].tolist() for L in U}, "rg_raw": rgdata,
            "runtime_s": {f"{r['L']}": sum(x["runtime_s"] for x in res if x["L"] == r["L"]) for r in res}}


# ---------------------------------------------------------------- E6 RG matching (uses E4 block-spin data)
def rg_flow(cfg: dict, fss: dict) -> dict:
    """T -> T' maps from matching block-level observables of (L, n) and (L/2, n-1) at equal final size."""
    raw = {int(L): v for L, v in fss["rg_raw"].items()}
    obs_names = ["nn", "nnn", "abs_m", "m2"]
    flows = []
    for L_big, n_big in cfg["pairs"]:
        L_small, n_small = L_big // 2, n_big - 1
        if L_big not in raw or L_small not in raw:
            continue
        Tb = np.array([d["T"] for d in raw[L_big]])
        Ts_ = np.array([d["T"] for d in raw[L_small]])
        for oi in cfg["observables"]:
            vb = np.array([d["mean"][n_big][oi] for d in raw[L_big]])
            vs = np.array([d["mean"][n_small][oi] for d in raw[L_small]])
            Tp = np.array([rg.match_temperature(v, Ts_, vs) for v in vb])
            ok = np.isfinite(Tp)
            # fixed point and eigenvalue from a local linear fit of T' - T* = lambda (T - T*) near the crossing
            sel = ok & (np.abs(Tb - exact.TC) <= cfg["fit_halfwidth"])
            fit = None
            if sel.sum() >= 3:
                lam, c0 = np.polyfit(Tb[sel], Tp[sel], 1)
                t_star = c0 / (1 - lam)
                fit = {"lambda": float(lam), "T_star": float(t_star), "nu": float(math.log(2) / math.log(lam)) if lam > 1 else None,
                       "n_points": int(sel.sum())}
            flows.append({"L_big": L_big, "level_big": n_big, "L_small": L_small, "level_small": n_small,
                          "final_size": L_big >> n_big, "observable": obs_names[oi], "T": Tb[ok].tolist(),
                          "T_prime": Tp[ok].tolist(), "fit": fit})
    # flow of a single observable under repeated blocking at fixed T: low T -> ordered, high T -> disordered
    trajectories = {}
    Lmax = max(raw)
    for d in raw[Lmax]:
        if any(abs(d["T"] - t) < 1e-9 for t in cfg["trajectory_T"]) or abs(d["T"] - exact.TC) < 1e-9:
            trajectories[f"{d['T']:.4f}"] = [lvl[0] for lvl in d["mean"]]
    return {"flows": flows, "trajectories": trajectories, "L_max": Lmax}


# ---------------------------------------------------------------- E5 external field and hysteresis
def field(cfg: dict) -> dict:
    tasks = [{"L": cfg["L"], "T": T, "h": float(h), "algo": "metropolis", "n_eq": cfg["n_eq"], "n": cfg["n"],
              "seed": _seed(cfg["seed"], i, j), "start": "cold" if h >= 0 else "cold_down"}
             for i, T in enumerate(cfg["T"]) for j, h in enumerate(np.linspace(-cfg["h_max"], cfg["h_max"], cfg["n_h"]))]
    rows = []
    for r in _pool_map(chain_series, tasks):
        N = r["L"] ** 2
        mm = r["M"] / N
        b = stats.blocks(mm, 20)
        rows.append({"T": r["T"], "h": r["h"], "m": float(mm.mean()), "m_err": float(b.std(ddof=1) / math.sqrt(20)),
                     "e": float(r["E"].mean() / N), "chi_field": float(N * mm.var() / r["T"])})
    rows.sort(key=lambda r: (r["T"], r["h"]))
    path = np.concatenate([np.linspace(0, cfg["hyst_h"], cfg["hyst_steps"]), np.linspace(cfg["hyst_h"], -cfg["hyst_h"], 2 * cfg["hyst_steps"]),
                           np.linspace(-cfg["hyst_h"], cfg["hyst_h"], 2 * cfg["hyst_steps"])])
    hyst = _pool_map(chain_hysteresis, [{"L": cfg["L"], "T": T, "h_path": path.tolist(), "sweeps_per_h": cfg["hyst_sweeps"],
                                         "seed": _seed(cfg["seed"], 50, i)} for i, T in enumerate(cfg["hyst_T"])])
    odd = []
    for T in cfg["T"]:
        rr = {round(r["h"], 9): r for r in rows if r["T"] == T}
        for h, r in rr.items():
            if h > 0 and round(-h, 9) in rr:
                o = rr[round(-h, 9)]
                odd.append({"T": T, "h": h, "z": (r["m"] + o["m"]) / math.hypot(r["m_err"], o["m_err"]) if r["m_err"] + o["m_err"] > 0 else 0.0})
    return {"rows": rows, "hysteresis": [{"T": h["T"], "h": h["h_path"], "m": h["m"]} for h in hyst], "odd_symmetry": odd}


# ---------------------------------------------------------------- E7 initial conditions and equilibration
def equilibration(cfg: dict) -> dict:
    tasks = [{"L": cfg["L"], "T": T, "algo": "metropolis", "n_eq": 0, "n": cfg["n"], "start": st,
              "seed": _seed(cfg["seed"], i, j, rep)}
             for i, T in enumerate(cfg["T"]) for j, st in enumerate(("hot", "cold")) for rep in range(cfg["replicas"])]
    out = []
    N = cfg["L"] ** 2
    for r in _pool_map(chain_series, tasks):
        e, m = r["E"] / N, r["M"] / N
        half = e[len(e) // 2:]
        b = stats.blocks(half, 20)
        stride = max(1, len(e) // 400)
        out.append({"T": r["T"], "start": r["start"], "seed": r["seed"], "e_series": e[::stride].tolist(),
                    "abs_m_series": np.abs(m[::stride]).tolist(), "stride": stride,
                    "e_late": float(half.mean()), "e_late_err": float(b.std(ddof=1) / math.sqrt(20)),
                    "abs_m_late": float(np.abs(m[len(m) // 2:]).mean())})
    out.sort(key=lambda r: (r["T"], r["start"], r["seed"]))
    return {"L": cfg["L"], "runs": out}


# ---------------------------------------------------------------- snapshots for figures and the RG picture
def snapshots(cfg: dict) -> dict:
    out = {}
    rng = np.random.default_rng(cfg["seed"])
    for i, T in enumerate(cfg["T"] + [exact.TC]):
        s, a, k = ising.prepare(cfg["L"], T, "wolff", cfg["n_eq"], _seed(cfg["seed"], i))
        levels = [s.copy()]
        for _ in range(cfg["levels"]):
            levels.append(rg.block(levels[-1], rng))
        out[f"{T:.4f}"] = [l_.tolist() for l_ in levels]
    return {"L": cfg["L"], "configs": out}
