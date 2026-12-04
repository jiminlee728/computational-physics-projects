"""Runs experiments E1-E7 of Project 06 and writes results/experiment_results, figures/,
results/metrics.json and results/checks.json. Configuration: PROJECT_CONFIG or configs/default.json.
Thresholds were fixed before the production run."""

from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import experiments as ex  # noqa: E402
import figures  # noqa: E402

RES = ROOT / "results"
DATA, FIG = RES / "experiment_results", ROOT / "figures"
STEPS = ("amplitude_damping", "dephasing", "rabi", "two_qubit", "channels", "non_markovian", "numerics")


def check(name: str, category: str, metric: str, measured: float, threshold: float, ok: bool | None = None) -> dict:
    passed = (measured <= threshold) if ok is None else ok
    return {"name": name, "category": category, "metric": metric, "measured": float(measured),
            "threshold": float(threshold), "passed": bool(passed and np.isfinite(measured)), "executed": True,
            "evidence_ref": "results/metrics.json"}


def _cplx(a):
    return np.array([[complex(*x) if isinstance(x, list) else x for x in row] for row in a], complex)


def main() -> None:
    cfg = json.loads(Path(os.environ.get("PROJECT_CONFIG", ROOT / "configs" / "default.json")).read_text())
    for d in (DATA, FIG):
        d.mkdir(parents=True, exist_ok=True)
    run_cfg = json.loads(json.dumps(cfg))
    run_cfg["amplitude_damping"]["rho0"] = _cplx(cfg["amplitude_damping"]["rho0"])
    run_cfg["non_markovian"]["rho0"] = _cplx(cfg["non_markovian"]["rho0"])
    t0, timing, data = time.time(), {}, {}
    for name in STEPS:
        t = time.time()
        data[name] = getattr(ex, name)(run_cfg[name])
        timing[name] = round(time.time() - t, 2)
        (DATA / f"{name}.json").write_text(json.dumps({"config": cfg[name], **data[name]}, default=float))
        print(name, timing[name], "s", flush=True)
    figures.make_all(data, FIG)
    ad, dp, rb, tq, ch, nmk, nu = (data[k] for k in STEPS)

    q_errs = [x for x in [ad["err_qutip"], tq["err_qutip"], nu["err_qutip_random_d3"]] + [c["err_qutip"] for c in rb["cases"]]
              if x is not None]
    valid = [r for r in ch["rows"] if r["generator"] != "invalid_negative_rate"]
    invalid = [r for r in ch["rows"] if r["generator"] == "invalid_negative_rate"]
    ss = [c for c in rb["cases"] if c["pee_ss_analytic"] is not None]
    esd = tq["amplitude_damping"][f"{min(cfg['two_qubit']['alpha_sq']):.3f}"]
    dt_grid = cfg["two_qubit"]["t_max"] / (cfg["two_qubit"]["n_t"] - 1)
    weak = next(r for r in nmk["rows"] if r["regime"] == "weak")
    strong = next(r for r in nmk["rows"] if r["regime"] == "strong")
    metrics = {
        "amplitude_damping": {k: v for k, v in ad.items() if not isinstance(v, list)},
        "T2_max_rel_err": max(r["rel_err"] for r in dp["rows"]),
        "rabi": [{k: v for k, v in c.items() if not isinstance(v, list)} for c in rb["cases"]],
        "concurrence_dephasing_err": tq["dephasing"]["err"],
        "concurrence_amplitude_damping_err": max(v["err"] for v in tq["amplitude_damping"].values()),
        "esd": {"t_analytic": esd["t_esd_analytic"], "t_numeric_first_zero": esd["t_first_zero_numeric"], "grid_dt": dt_grid},
        "bell_reduced_entropy": tq["bell_reduced_entropy"], "partial_trace_errs": [tq["bell_reduced_err"], tq["product_partial_trace_err"]],
        "choi_min_valid": min(r["choi_min_eig"] for r in valid), "choi_min_invalid": [r["choi_min_eig"] for r in invalid],
        "invalid_image_min_eig": [r["image_min_eig"] for r in invalid],
        "kraus_reproduction_max": max(r["kraus_reproduction_err"] for r in valid),
        "trace_preservation_max": max(r["trace_preservation_error"] for r in ch["rows"]),
        "non_markovian": [{k: v for k, v in r.items() if not isinstance(v, list)} for r in nmk["rows"]],
        "rk4_orders": nu["rk4_orders"], "generator_consistency": nu["generator_consistency"],
        "qutip_version": nu["qutip_version"], "qutip_max_err": max(q_errs) if q_errs else None,
        "timing_s": timing, "total_runtime_s": round(time.time() - t0, 2),
    }
    checks = [
        check("amplitude_damping_analytic", "analytic_comparison",
              "max error of excited population e^{-g t} and coherence e^{-g t/2 + i w t}",
              max(ad["err_population"], ad["err_coherence"]), 1e-12),
        check("kraus_vs_lindblad", "analytic_comparison", "max |Lindblad - Kraus map| (amplitude damping)", ad["err_kraus"], 1e-12),
        check("T1_fit", "analytic_comparison", "|T1 fitted from simulated populations / (1/gamma_1) - 1|", abs(ad["T1_fit"] - ad["T1_exact"]) / ad["T1_exact"], 1e-9),
        check("T2_relation", "analytic_comparison", "max |T2_fit / (1/(gamma_1/2 + 2 gamma_phi)) - 1| over 12 (gamma_1, gamma_phi)",
              metrics["T2_max_rel_err"], 1e-9),
        check("T2_bound", "limiting_case", "all fitted T2 <= 2 T1", 0.0, 0.0, ok=all(r["T2_le_2T1"] for r in dp["rows"])),
        check("rabi_closed_system", "unitarity", "max |P_e(t) - (Omega/W)^2 sin^2(W t/2)| with no dissipation",
              max(c["rabi_formula_err"] for c in rb["cases"] if "rabi_formula_err" in c), 1e-10),
        check("purity_conserved_unitary", "unitarity", "max |Tr rho^2 - 1| over closed-system Rabi runs",
              max(c["purity_drift"] for c in rb["cases"] if "purity_drift" in c), 1e-10),
        check("steady_state", "analytic_comparison", "max |rho_ee(steady) - optical Bloch formula| (4 driven, damped cases)",
              max(abs(c["pee_ss_numeric"] - c["pee_ss_analytic"]) for c in ss), 1e-10),
        check("liouvillian_spectrum", "analytic_comparison",
              "max distance of exact Bloch eigenvalues -(G1+G2)/2 +- sqrt((G1-G2)^2/4 - Omega^2), -G2, 0 to the Liouvillian spectrum",
              max(c["eig_err"] for c in rb["cases"] if "eig_err" in c), 1e-10),
        check("trace_preservation", "normalization", "max |Tr_out(Choi) - I| over all generated maps", metrics["trace_preservation_max"], 1e-12),
        check("normalization_dynamics", "normalization", "max |Tr rho(t) - 1| (amplitude damping run)", ad["trace_err"], 1e-12),
        check("complete_positivity", "complete_positivity", "min Choi eigenvalue of Lindblad maps (4 generators x 4 times; must be >= -1e-12)",
              metrics["choi_min_valid"], -1e-12, ok=metrics["choi_min_valid"] >= -1e-12),
        check("non_cp_detected", "complete_positivity",
              "max Choi eigenvalue minimum of the negative-rate generator (must be < 0: violation reported, not clipped)",
              max(metrics["choi_min_invalid"]), 0.0, ok=max(metrics["choi_min_invalid"]) < -1e-6),
        check("kraus_from_choi", "analytic_comparison", "max |Kraus(rho) - E(rho)| with Kraus operators from the Choi matrix",
              metrics["kraus_reproduction_max"], 1e-12),
        check("concurrence_dephasing", "analytic_comparison", "max |C(t) - e^{-4 gamma_phi t}| (Phi+ under local dephasing)",
              tq["dephasing"]["err"], 1e-8),
        check("concurrence_amplitude_damping", "analytic_comparison",
              "max |C(t) - 2(1-p)|b| max(0, |a| - |b| p)| (a|00> + b|11>, local damping, three states)",
              metrics["concurrence_amplitude_damping_err"], 1e-7),
        check("sudden_death_time", "analytic_comparison", "|t_first_zero(C) - t_ESD| / grid step (|a|^2 = 0.2)",
              abs(esd["t_first_zero_numeric"] - esd["t_esd_analytic"]) / dt_grid, 1.0),
        check("partial_trace", "analytic_comparison", "max error of reduced states (Bell -> I/2, product -> factors)",
              max(metrics["partial_trace_errs"]), 1e-14),
        check("qutip_agreement", "analytic_comparison", "max |rho_project - rho_QuTiP| over 9 problems (mesolve, rtol 1e-11)",
              metrics["qutip_max_err"] if metrics["qutip_max_err"] is not None else float("nan"), 1e-8),
        check("rk4_order", "convergence", "min observed order of RK4 against expm (expect 4)", min(nu["rk4_orders"]), 3.9,
              ok=min(nu["rk4_orders"]) >= 3.9),
        check("generator_consistency", "convergence", "max |unvec(Lsup vec X) - L[X]| for a random X", nu["generator_consistency"], 1e-12),
        check("pseudomode_exact", "analytic_comparison", "max |rho_pseudomode - rho_exact| (weak and strong coupling)",
              max(r["err_pseudomode"] for r in nmk["rows"]), 1e-10),
        check("tcl_weak_coupling", "convergence", "max |rho_TCL(RK4) - rho_exact| (weak coupling)", weak["err_tcl"], 1e-8),
        check("non_markovian_signatures", "limiting_case",
              "strong coupling: gamma(t) < 0 somewhere, BLP measure > 0, intermediate map not CP, full map CP; weak: none",
              strong["blp_N"], 0.0,
              ok=(strong["min_rate"] < 0 and strong["blp_N"] > 1e-6 and strong["min_choi_intermediate"] < -1e-6
                  and strong["min_choi_full"] >= -1e-12 and weak["min_rate"] > 0 and weak["blp_N"] < 1e-12
                  and weak["min_choi_intermediate"] >= -1e-10)),
    ]
    (RES / "metrics.json").write_text(json.dumps(metrics, indent=1, default=float))
    (RES / "checks.json").write_text(json.dumps(checks, indent=1))
    print(f"{sum(c['passed'] for c in checks)}/{len(checks)} checks passed; {metrics['total_runtime_s']} s")
    for c in checks:
        print(("PASS " if c["passed"] else "FAIL ") + c["name"], f"{c['measured']:.3g}", "threshold", c["threshold"])


if __name__ == "__main__":
    main()
