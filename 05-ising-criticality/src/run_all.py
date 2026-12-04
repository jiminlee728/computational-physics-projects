"""Runs experiments E1-E7 of Project 05 and writes results/experiment_results, figures/,
results/metrics.json and results/checks.json. Configuration: PROJECT_CONFIG or configs/default.json.

All thresholds below were fixed before the production run. Where a check compares a finite-size estimate with an
L -> infinity exact value, the tolerance is 3 standard errors plus a stated allowance for corrections to scaling."""

from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import exact  # noqa: E402
import experiments as ex  # noqa: E402
import figures  # noqa: E402

RES = ROOT / "results"
DATA, FIG = RES / "experiment_results", ROOT / "figures"


def check(name: str, category: str, metric: str, measured: float, threshold: float, ok: bool | None = None) -> dict:
    passed = (measured <= threshold) if ok is None else ok
    return {"name": name, "category": category, "metric": metric, "measured": float(measured),
            "threshold": float(threshold), "passed": bool(passed and np.isfinite(measured)), "executed": True,
            "evidence_ref": "results/metrics.json"}


def main() -> None:
    cfg = json.loads(Path(os.environ.get("PROJECT_CONFIG", ROOT / "configs" / "default.json")).read_text())
    ex.WORKERS = int(cfg.get("workers", 2))
    for d in (DATA, FIG):
        d.mkdir(parents=True, exist_ok=True)
    t0, timing, data = time.time(), {}, {}
    ex.warm_up()
    for name in ("exact_small", "onsager", "autocorrelation", "finite_size_scaling", "field", "equilibration", "snapshots"):
        t = time.time()
        data[name] = getattr(ex, name)(cfg[name])
        timing[name] = round(time.time() - t, 1)
        print(name, timing[name], "s", flush=True)
    data["rg_flow"] = ex.rg_flow(cfg["rg_flow"], data["finite_size_scaling"])
    hist_arrays = data["exact_small"].pop("_hist_arrays")  # per-state frequencies: figure only, not JSON
    for name, d in data.items():
        (DATA / f"{name}.json").write_text(json.dumps({"config": cfg.get(name), **d}, default=float))
    figures.make_all(data, FIG, hist_arrays)

    es, on, ac, fss, fi, eq, rgf = (data[k] for k in ("exact_small", "onsager", "autocorrelation", "finite_size_scaling",
                                                      "field", "equilibration", "rg_flow"))
    prim = fss["exponents"]["16"]
    big = max(fss["crossings"], key=lambda c: c["L"])
    k8pi = 8 / math.pi * exact.KC**2  # Ferdinand-Fisher: C(Tc, L) = (8/pi) K_c^2 ln L + const
    ons_z = max(abs(r["e_z"]) for r in on["rows"])
    yang_z = max(abs(r["m_z"]) for r in on["rows"] if r["m_z"] is not None)
    fz = ac["fits"]
    # Wolff (FSS run) vs Metropolis (autocorrelation run) at T_c, same L: independent algorithms, same ensemble
    agree = []
    for r in ac["rows"]:
        if r["algo"] != "metropolis":
            continue
        w = next((g for g in fss["at_tc"] if g["L"] == r["L"]), None)
        if w:
            for q in ("e", "binder", "chi"):
                agree.append({"L": r["L"], "q": q, "z": (r[q] - w[q]) / math.hypot(r[q + "_err"], w[q + "_err"])})
    run_len = min([r["n_over_tau_abs_m"] for r in ac["rows"]] +
                  [g["n"] / g["tau_abs_m"] for L in fss["grid"] for g in fss["grid"][L]])
    rg_fits = [f["fit"] for f in rgf["flows"] if f["fit"] and f["L_big"] == rgf["L_max"]]
    eq_z = []
    for T in cfg["equilibration"]["T"][1:]:
        hot = [r for r in eq["runs"] if r["T"] == T and r["start"] == "hot"]
        cold = [r for r in eq["runs"] if r["T"] == T and r["start"] == "cold"]
        for h_, c_ in zip(hot, cold):
            eq_z.append(abs(h_["e_late"] - c_["e_late"]) / math.hypot(h_["e_late_err"], c_["e_late_err"]))
    hy = next(h for h in fi["hysteresis"] if h["T"] == min(cfg["field"]["hyst_T"]))
    n_up = cfg["field"]["hyst_steps"]
    m_down_h0 = float(np.interp(0.0, hy["h"][n_up:3 * n_up][::-1], hy["m"][n_up:3 * n_up][::-1]))
    m_up_h0 = float(np.interp(0.0, hy["h"][3 * n_up:], hy["m"][3 * n_up:]))
    stripes = [r for r in eq["runs"] if r["T"] == cfg["equilibration"]["T"][0] and r["start"] == "hot"
               and r["abs_m_late"] < 0.5]

    metrics = {
        "exact_max_abs_z": es["max_abs_z"], "detailed_balance": es["detailed_balance"],
        "onsager_max_abs_z": ons_z, "yang_max_abs_z": yang_z,
        "dynamic_exponents": fz, "tau_rows": ac["rows"], "blocking": ac["blocking"],
        "binder_crossings": fss["crossings"], "exponents": fss["exponents"], "at_tc": fss["at_tc"],
        "chi_peaks": fss["chi_peaks"],
        "reweighting_max_abs_z": max(abs(r["z"]) for r in fss["reweighting_check"]),
        "specific_heat_log_slope_expected": k8pi,
        "wolff_vs_metropolis_at_tc": agree, "min_run_length_over_tau": run_len,
        "rg_fits": [{k: f[k] for k in ("L_big", "level_big", "L_small", "level_small", "observable", "fit")}
                    for f in rgf["flows"]],
        "field_odd_max_abs_z": max(abs(o["z"]) for o in fi["odd_symmetry"] if o["T"] >= 2.5),
        "hysteresis_m_at_h0": {"descending": m_down_h0, "ascending": m_up_h0},
        "equilibration_hot_cold_max_z": max(eq_z), "stripe_states_T2": len(stripes),
        "timing_s": timing, "total_runtime_s": round(time.time() - t0, 1),
    }
    checks = [
        check("exact_enumeration", "analytic_comparison",
              "max |z| of <e>, C, <|m|>, U (L=4, 6 temperatures, Metropolis and Wolff) vs exact enumeration of 2^16 states",
              es["max_abs_z"], 4.0),
        check("detailed_balance_histogram", "mc_convergence",
              "min chi-square p-value of visited-state frequencies vs Boltzmann weights (L=3, 512 states, 4 chains)",
              min(h["p_value"] for h in es["detailed_balance"]), 1e-3,
              ok=min(h["p_value"] for h in es["detailed_balance"]) > 1e-3),
        check("onsager_energy", "analytic_comparison", "max |z| of <e>(L=64) vs Onsager energy at 8 temperatures off T_c",
              ons_z, 4.0),
        check("yang_magnetization", "analytic_comparison", "max |z| of <|m|>(L=64) vs Yang's M(T) for T < T_c", yang_z, 4.0),
        check("algorithms_agree_at_tc", "mc_convergence",
              "max |z| between Metropolis and Wolff estimates of e, U, chi at T_c (L = 8..128)",
              max(abs(a["z"]) for a in agree), 4.0),
        check("run_length", "mc_convergence", "min (measured sweeps / tau_int(|m|)) over all production series",
              run_len, 100.0, ok=run_len >= 100.0),
        check("blocking_vs_tau", "mc_convergence",
              "|blocking-plateau error / (naive error * sqrt(2 tau_int)) - 1| (Metropolis, L=32, T_c)",
              abs(ac["blocking"]["plateau_error"] / ac["blocking"]["tau_error"] - 1), 0.25),
        check("critical_slowing_down", "mc_convergence",
              "z_Metropolis - z_Wolff for tau_int(|m|) at T_c, L >= 16 (must exceed 1)",
              fz["metropolis_abs_m"]["z"] - fz["wolff_abs_m"]["z"], 1.0,
              ok=fz["metropolis_abs_m"]["z"] - fz["wolff_abs_m"]["z"] > 1.0),
        check("reweighting_consistency", "mc_convergence",
              "max |z| of U reweighted from the neighbouring temperature vs simulated directly", metrics["reweighting_max_abs_z"], 4.0),
        check("binder_crossing_tc", "analytic_comparison",
              f"|T_cross(L={big['L']},{big['L2']}) - 2/ln(1+sqrt 2)| / sigma", abs(big["z"]), 3.0),
        check("gamma_over_nu", "analytic_comparison", "|gamma/nu - 7/4| - 3 sigma (fit L >= 16; allowance 0.01)",
              abs(prim["gamma_over_nu"] - 1.75) - 3 * prim["gamma_over_nu_err"], 0.01),
        check("beta_over_nu", "analytic_comparison", "|beta/nu - 1/8| - 3 sigma (fit L >= 16; allowance 0.01)",
              abs(prim["beta_over_nu"] - 0.125) - 3 * prim["beta_over_nu_err"], 0.01),
        check("one_over_nu", "analytic_comparison",
              "|1/nu - 1| - 3 sigma from the Binder slope (fit L >= 16; allowance 0.05)",
              abs(prim["one_over_nu"] - 1) - 3 * prim["one_over_nu_err"], 0.05),
        check("specific_heat_log", "analytic_comparison",
              "|dC/d ln L - (8/pi) K_c^2| - 3 sigma (alpha = 0; fit L >= 16; allowance 0.03)",
              abs(prim["c_log_slope"] - k8pi) - 3 * prim["c_log_slope_err"], 0.03),
        check("rg_fixed_point", "limiting_case",
              "max |T* - T_c| of the block-spin matching fixed points (L = 128 pairs)",
              max(abs(f["T_star"] - exact.TC) for f in rg_fits), 0.02),
        check("rg_relevant_direction", "limiting_case", "min eigenvalue lambda = dT'/dT at T* (> 1: T_c is unstable)",
              min(f["lambda"] for f in rg_fits), 1.0, ok=min(f["lambda"] for f in rg_fits) > 1.0),
        check("field_odd_symmetry", "limiting_case", "max |z| of m(h) + m(-h) for T >= 2.5", metrics["field_odd_max_abs_z"], 4.0),
        check("hysteresis", "limiting_case", "m at h = 0 on the descending branch minus ascending branch (T = 1.5)",
              m_down_h0 - m_up_h0, 1.0, ok=m_down_h0 - m_up_h0 > 1.0),
        check("hot_cold_start", "mc_convergence", "max |z| of late-time <e> from hot vs cold starts (T_c and T = 3, L = 64)",
              max(eq_z), 4.0),
    ]
    (RES / "metrics.json").write_text(json.dumps(metrics, indent=1, default=float))
    (RES / "checks.json").write_text(json.dumps(checks, indent=1))
    print(f"{sum(c['passed'] for c in checks)}/{len(checks)} checks passed; {metrics['total_runtime_s']} s")
    for c in checks:
        print(("PASS " if c["passed"] else "FAIL ") + c["name"], round(c["measured"], 5), "threshold", c["threshold"])


if __name__ == "__main__":
    main()
