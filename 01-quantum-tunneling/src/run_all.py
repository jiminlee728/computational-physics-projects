"""Run every experiment of Project 01 and write results/ (data + metadata, metrics, checks, figures)."""

from __future__ import annotations

import json
import platform
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import experiments as ex  # noqa: E402
import figures as fg  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
DATA = RES / "experiment_results"
FIG = ROOT / "figures"


def check(name: str, category: str, metric: str, measured: float, threshold: float, ok: bool | None = None) -> dict:
    passed = (measured <= threshold) if ok is None else ok
    return {"name": name, "category": category, "metric": metric, "measured": float(measured),
            "threshold": float(threshold), "passed": bool(passed and np.isfinite(measured)), "executed": True,
            "evidence_ref": "results/metrics.json"}


def dump(name: str, arrays: dict, meta: dict) -> None:
    np.savez_compressed(DATA / f"{name}.npz", **{k: np.asarray(v) for k, v in arrays.items()})
    (DATA / f"{name}.json").write_text(json.dumps(meta, indent=1, default=float))


def main() -> None:
    import os

    cfg = json.loads(Path(os.environ.get("PROJECT_CONFIG", ROOT / "configs" / "default.json")).read_text())
    for d in (DATA, FIG):
        d.mkdir(parents=True, exist_ok=True)
    t_start = time.time()
    timing = {}

    def timed(label, fn, *a):
        t0 = time.time()
        r = fn(*a)
        timing[label] = round(time.time() - t0, 1)
        print(f"{label}: {timing[label]} s", flush=True)
        return r

    free = timed("free_propagation", ex.free_propagation, cfg)
    det = timed("single_barrier_detail", ex.single_barrier_detail, cfg)
    sw = timed("single_barrier_sweep", ex.single_barrier_sweep, cfg)
    dbl = timed("double_barrier", ex.double_barrier_study, cfg)
    sv = timed("solver_comparison", ex.solver_comparison, cfg)
    cv = timed("convergence", ex.convergence, cfg)
    bd = timed("boundary_effects", ex.boundary_effects, cfg)

    # ------------------------------------------------------------------ data + metadata
    meta_common = {"python": platform.python_version(), "numpy": np.__version__, "created": time.strftime("%Y-%m-%dT%H:%M:%S"),
                   "units": cfg["units"]}
    dump("free_propagation", {"table": free["table"]}, {**meta_common, "config": cfg["free"],
         "columns": ["t", "l2_split", "l2_cn", "norm_split-1", "norm_cn-1", "E_split", "E_cn", "l2_cn_vs_discrete"]})
    dump("single_barrier_detail", {"carpet": det["carpet"], "carpet_x": det["carpet_x"], "carpet_t": det["carpet_t"]},
         {**meta_common, "config": cfg["single_detail"], "barrier": cfg["single_barrier"],
          **{k: det[k] for k in ("T_position_final", "T_momentum_final", "T_flux", "T_region", "R_region",
                                 "T_stationary_E0", "T_bandwidth_average", "energy_rel_drift", "norm_drift")}})
    dump("single_barrier_sweep", {"rows": np.array([[r["width"], r["k0"], r["E0"], r["T_flux"], r["T_region"],
                                                     r["R_region"], r["T_stationary_E0"], r["T_avg_continuum"],
                                                     r["T_avg_sampled"]] for r in sw["runs"]])},
         {**meta_common, "config": cfg["sweep"], "columns": ["width", "k0", "E0", "T_flux", "T_region", "R_region",
                                                            "T_stationary_E0", "T_avg_continuum", "T_avg_sampled"]})
    dump("double_barrier", {"energy": dbl["energy"][::20], "T": dbl["T"][::20], "sep_scan": dbl["sep_scan"],
                            "e_scan": dbl["e_scan"], "heatmap": dbl["heatmap"],
                            **{f"scan_sigma{k}": v for k, v in dbl["k0_scans"].items()},
                            **{f"pwell_sigma{r['sigma']}": np.c_[r["times"], r["p_well"]] for r in dbl["runs"]}},
         {**meta_common, "config": cfg["double"], "barrier": cfg["double_barrier"], "resonances": dbl["resonances"],
          "runs": [{k: v for k, v in r.items() if k not in ("times", "p_well")} for r in dbl["runs"]],
          "gamma_fit": dbl["gamma_fit"], "gamma_tmm": dbl["gamma_tmm"], "fit_window": dbl["lifetime_fit_window"]})
    dump("solver_comparison", {}, {**meta_common, "config": cfg["solvers"],
         "runs": [{k: v for k, v in r.items() if k in ("n", "dx", "dt_split", "density_l2", "T_split", "T_cn")} for r in sv["runs"]]})
    dump("convergence", {}, {**meta_common, "config": cfg["convergence"], **cv})
    dump("boundary_effects", {"carpet": bd["carpet"], "behind": bd["behind"]}, {**meta_common, "config": cfg["boundaries"],
                                                                               "cap": bd["cap"]})

    # ------------------------------------------------------------------ figures
    b, db = cfg["single_barrier"], cfg["double_barrier"]
    fg.free_propagation(free, FIG)
    fg.components(det, b, FIG)
    fg.carpet(det["carpet_x"], det["carpet_t"], det["carpet"], FIG, "single_barrier_carpet.png",
              "Single barrier (V0 = 1, a = 1), k0 = 1.3: density in the x-t plane", [-0.5, 0.5])
    fg.momentum(det, FIG)
    fg.transmission_single(sw, b, FIG)
    fg.packet_vs_average(sw, FIG)
    fg.double_T(dbl, db, FIG)
    fg.heatmap(dbl, FIG)
    fg.bandwidth(dbl, FIG)
    fg.scan(dbl, FIG)
    fg.decay(dbl, FIG)
    fg.convergence(cv, FIG)
    fg.solvers(sv, FIG)
    fg.wraparound(bd, FIG)
    (FIG / "figure_questions.json").write_text(json.dumps(fg.FIGURE_QUESTIONS, indent=1))

    # ------------------------------------------------------------------ metrics + checks
    sweep_dev_sampled = max(abs(r["T_flux"] - r["T_avg_sampled"]) for r in sw["runs"])
    sweep_dev_cont = max(abs(r["T_flux"] - r["T_avg_continuum"]) for r in sw["runs"])
    sweep_flux_region = max(abs(r["T_flux"] - r["T_region"]) for r in sw["runs"])
    sweep_unitarity = max(abs(r["T_region"] + r["R_region"] + r["remaining"] - 1) for r in sw["runs"])
    mono_vs_packet = max(abs(r["T_flux"] - r["T_stationary_E0"]) for r in sw["runs"])
    dbl_runs = dbl["runs"]
    widest = dbl_runs[-1]
    t_pk = [r["T_flux"] for r in dbl_runs]
    cap_max = max(r["reflected"] for r in bd["cap"] if r["eta"] == cfg["sweep"]["cap_strength"])
    finest = sv["runs"][-1]
    gamma_rel = abs(dbl["gamma_fit"] / dbl["gamma_tmm"] - 1)
    metrics = {
        "units": cfg["units"], "timing_s": timing, "total_runtime_s": round(time.time() - t_start, 1),
        "free": {k: free[k] for k in ("split_max_l2", "cn_max_l2", "split_norm_drift", "cn_norm_drift",
                                      "split_energy_rel_err", "cn_energy_drift", "energy_exact",
                                      "cn_vs_discrete_dispersion", "cn_predicted_phase_error")},
        "single_detail": {k: det[k] for k in ("E0", "T_position_final", "T_momentum_final", "T_flux", "T_region",
                                              "R_region", "remaining", "T_stationary_E0", "T_bandwidth_average",
                                              "energy_rel_drift", "norm_drift")},
        "single_sweep": {"max_abs_T_packet_minus_avg_sampled": sweep_dev_sampled,
                         "max_abs_T_packet_minus_avg_continuum": sweep_dev_cont,
                         "max_abs_T_flux_minus_T_region": sweep_flux_region,
                         "max_abs_T_plus_R_plus_remaining_minus_1": sweep_unitarity,
                         "max_abs_T_packet_minus_T_E0": mono_vs_packet, "n_runs": len(sw["runs"])},
        "double": {"resonances": dbl["resonances"], "target": dbl["target"], "k_res": dbl["k_res"],
                   "gamma_tmm": dbl["gamma_tmm"], "gamma_fit": dbl["gamma_fit"], "gamma_rel_err": gamma_rel,
                   "lifetime_fit_window": dbl["lifetime_fit_window"],
                   "bandwidth_runs": [{k: r[k] for k in ("sigma", "sigma_E", "T_flux", "T_region", "T_avg_continuum",
                                                         "T_avg_sampled", "remaining")} for r in dbl_runs]},
        "solvers": [{k: r[k] for k in ("n", "dx", "dt_split", "density_l2", "T_split", "T_cn")} for r in sv["runs"]],
        "convergence": {"split_dt_order": cv["split_dt"]["order"], "cn_dt_order": cv["cn_dt"]["order"],
                        "cn_dx_order": cv["cn_dx"]["order"], "split_dt_sharp_order": cv["split_dt_sharp"]["order"],
                        "split_dx_sharp_err": cv["split_dx_sharp"]["err"], "split_dx_smooth_err": cv["split_dx_smooth"]["err"],
                        "split_dx_smooth_finest_err": cv["split_dx_smooth"]["err"][-1],
                        "split_dx_sharp_finest_err": cv["split_dx_sharp"]["err"][-1], "T_vs_dt": cv["T_vs_dt"]},
        "boundaries": {"cap": bd["cap"], "chosen_strength": cfg["sweep"]["cap_strength"]},
    }
    checks = [
        check("free_split_vs_exact", "analytic_comparison", "max L2 |psi_split - psi_exact| (free, t <= 80)",
              free["split_max_l2"], 1e-9),
        check("free_cn_vs_discrete_dispersion", "algorithm_crosscheck",
              "max L2 |psi_CN - exact CN evolution of the 3-point Laplacian| (free, dx = 0.1)",
              free["cn_vs_discrete_dispersion"], 1e-8),
        check("normalization_split", "normalization", "max |N - 1| split-operator, real potential",
              max(free["split_norm_drift"], det["norm_drift"]), 1e-10),
        check("normalization_cn", "normalization", "max |N - 1| Crank-Nicolson", free["cn_norm_drift"], 1e-10),
        check("energy_free_split", "energy_conservation", "relative |<H> - E_exact| (free)",
              free["split_energy_rel_err"], 1e-10),
        check("energy_cn_discrete", "energy_conservation", "relative drift of the discrete CN energy",
              free["cn_energy_drift"], 1e-10),
        check("energy_split_with_barrier", "energy_conservation", "relative <H> drift with barrier (Strang)",
              det["energy_rel_drift"], 1e-3),
        check("current_consistency", "conservation", "max |T_flux - T_region| over the single-barrier sweep",
              sweep_flux_region, 1e-3),
        check("probability_balance", "conservation", "max |T + R + remaining - 1| over the sweep", sweep_unitarity, 1e-3),
        check("momentum_vs_position_T", "conservation", "|T(k>0 weight) - T(x>0 weight)| after scattering",
              abs(det["T_momentum_final"] - det["T_position_final"]), 1e-3),
        check("packet_equals_bandwidth_average", "analytic_comparison",
              "max |T_packet - int |phi(k)|^2 T(k) dk| (sampled barrier)", sweep_dev_sampled, 2e-3),
        check("resonance_narrowband_limit", "analytic_comparison",
              "|T_packet - bandwidth average| for sigma = 80 at E2", abs(widest["T_flux"] - widest["T_avg_sampled"]), 3e-3),
        check("bandwidth_monotone_approach", "metamorphic", "packet T increases with packet width at resonance",
              float(np.min(np.diff(t_pk))), 0.0, ok=bool(np.all(np.diff(t_pk) > 0))),
        check("resonance_lifetime", "analytic_comparison", "|Gamma_fit / Gamma_FWHM - 1|", gamma_rel, 0.1),
        check("independent_solvers_T", "algorithm_crosscheck", "|T_split - T_CN| on the finest grid",
              abs(finest["T_split"] - finest["T_cn"]), 5e-3),
        check("split_dt_order", "convergence", "observed temporal order (split)", abs(cv["split_dt"]["order"] - 2), 0.2),
        check("cn_dt_order", "convergence", "observed temporal order (CN)", abs(cv["cn_dt"]["order"] - 2), 0.2),
        check("cn_dx_order", "convergence", "observed spatial order (CN)", abs(cv["cn_dx"]["order"] - 2), 0.2),
        check("smooth_vs_sharp_spatial", "convergence", "finest-grid error ratio smooth/sharp barrier",
              cv["split_dx_smooth"]["err"][-1] / cv["split_dx_sharp"]["err"][-1], 0.1),
        check("spectral_convergence_smooth", "convergence", "L2 error at dx = 0.1, smooth barrier, same dt",
              cv["split_dx_smooth"]["err"][2], 1e-8),
        check("absorber_reflection", "boundary_conditions", "max left-moving probability returned by the absorber",
              cap_max, 1e-6),
    ]
    (RES / "metrics.json").write_text(json.dumps(metrics, indent=1, default=float))
    (RES / "checks.json").write_text(json.dumps(checks, indent=1))
    print(json.dumps({"passed": sum(c["passed"] for c in checks), "of": len(checks),
                      "failed": [c["name"] for c in checks if not c["passed"]],
                      "runtime_s": metrics["total_runtime_s"]}))


if __name__ == "__main__":
    main()
