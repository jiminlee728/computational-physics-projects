"""Runs experiments E1-E8 of Project 04 and writes results/experiment_results, figures/,
results/metrics.json and results/checks.json. Configuration: PROJECT_CONFIG or configs/default.json."""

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
import experiments as ex  # noqa: E402
import figures  # noqa: E402

RES = ROOT / "results"
DATA, FIG = RES / "experiment_results", ROOT / "figures"
STEPS = ("modes", "divergence", "cutoff", "separation", "methods", "precision", "electromagnetic",
         "regulator_independence")


def check(name: str, category: str, metric: str, measured: float, threshold: float, ok: bool | None = None) -> dict:
    passed = (measured <= threshold) if ok is None else ok
    return {"name": name, "category": category, "metric": metric, "measured": float(measured),
            "threshold": float(threshold), "passed": bool(passed and np.isfinite(measured)), "executed": True,
            "evidence_ref": "results/metrics.json"}


def main() -> None:
    cfg = json.loads(Path(os.environ.get("PROJECT_CONFIG", ROOT / "configs" / "default.json")).read_text())
    for d in (DATA, FIG):
        d.mkdir(parents=True, exist_ok=True)
    t0, timing, data = time.time(), {}, {}
    for name in STEPS:
        t = time.time()
        data[name] = getattr(ex, name)(cfg[name])
        timing[name] = round(time.time() - t, 1)
        (DATA / f"{name}.json").write_text(json.dumps({"config": cfg[name], **data[name]}, default=float))
        print(name, timing[name], "s", flush=True)
    figures.make_all(data, FIG)
    mo, dv, cu, se, me, pr, em, ri = (data[k] for k in STEPS)

    fd_err = {bc: rows[-1]["max_rel_err"] for bc, rows in mo["fd_check"].items()}
    fd_order = {bc: math.log2(rows[-2]["max_rel_err"] / rows[-1]["max_rel_err"]) for bc, rows in mo["fd_check"].items()}
    small = [r for r in cu["rows"]["exp"] if r["bc"] == "dirichlet"][-1]
    sep_e = max(abs(r["dE_extrapolated"] / r["dE_analytic"] - 1) for r in se["rows"])
    sep_f = max(abs(r["F_extrapolated"] / r["F_analytic"] - 1) for r in se["rows"])
    ef = max(abs(r["F_fd_at_eps0"] / r["F_eps"][0] - 1) for r in se["rows"])
    zeta = max(abs(r["zeta"] / r["analytic"] - 1) for r in me["rows"])
    em_rows = [r for r in me["rows"]]
    eml = max(abs(r["exp_euler_maclaurin"] / r["exp_at_eps"] - 1) for r in em_rows)
    high = [r for r in pr["rows"] if r["eps"] >= 0.1]
    mp_rows = [r for r in pr["rows"] if "err_mp" in r]
    worst64 = max(r["err64"] for r in pr["rows"])
    one = em["one_micron"]
    metrics = {
        "fd_spectrum_max_rel_err": fd_err, "fd_spectrum_order": fd_order,
        "truncated_slope": dv["truncated_slope"],
        "dE_at_smallest_eps": {"eps": small["eps"], "dE": small["dE"], "err": small["err"]},
        "cutoff_orders": cu["orders"], "sharp_spread": cu["sharp_spread"],
        "truncation_n_needed": cu["truncation"]["n_needed"],
        "separation_slopes": se["slopes"], "separation_max_rel_err_energy": sep_e,
        "separation_max_rel_err_force": sep_f, "energy_force_consistency": ef,
        "methods": me["rows"], "zeta_rel_err": zeta, "euler_maclaurin_vs_sum": eml,
        "precision": {"float64_error_slope": pr["float64_error_slope"], "worst_float64_error": worst64,
                      "worst_mp_error": max(r["err_mp"] for r in mp_rows),
                      "float64_vs_mp_at_large_eps": max(abs(r["float64"] - r["mp"]) for r in high if "mp" in r)},
        "em": {"P_extrapolated": em["P_extrapolated"], "P_analytic": em["P_analytic"],
               "E_extrapolated": em["E_extrapolated"], "E_analytic": em["E_analytic"], "order_P": em["order_P"],
               "si_slope": em["si_slope"], "P_1um_Pa": one["P_Pa"], "P_1um_analytic_Pa": one["P_analytic_Pa"],
               "float64_minus_mp_max_rel": max(abs(r["P_float64"] - r["P"]) for r in em["rows"]) / abs(em["P_analytic"])},
        "regulator_independence": ri["rows"],
        "timing_s": timing, "total_runtime_s": round(time.time() - t0, 1),
    }
    checks = [
        check("mode_frequencies_fd", "boundary_conditions",
              "max relative error of the lowest 5 frequencies from an independent finite-difference Laplacian, "
              "N = 3200, all four boundary conditions", max(fd_err.values()), 1e-5),
        check("mode_frequencies_fd_order", "convergence", "min observed order of the FD spectra (expect 2)",
              min(fd_order.values()), 1.9, ok=min(fd_order.values()) >= 1.9),
        check("unregularized_divergence", "limiting_case", "|slope of log E_N vs log N - 2| (no regulator)",
              abs(dv["truncated_slope"] - 2), 1e-3),
        check("reference_subtraction", "analytic_comparison",
              "|Delta E(eps = 1e-3 a) a + pi/24| after subtracting the same-regulated continuum", small["err"], 1e-6),
        check("cutoff_order", "convergence", "min over regulators/bcs of the observed order in eps (expect 2)",
              min(cu["orders"].values()), 1.95, ok=min(cu["orders"].values()) >= 1.95),
        check("regulator_independence", "convergence",
              "max |Delta E_exp - Delta E_gauss| a after Richardson extrapolation (3 bcs)",
              max(r["difference"] for r in ri["rows"]), 1e-9),
        check("separation_energy", "analytic_comparison",
              "max |Delta E / Delta E_analytic - 1| over 9 separations x 3 bcs (Richardson in eps)", sep_e, 1e-7),
        check("separation_force", "analytic_comparison", "max |F / F_analytic - 1| (mode-by-mode derivative)",
              sep_f, 1e-7),
        check("energy_force_relation", "analytic_comparison",
              "max |F_finite_difference / F_mode_derivative - 1| at eps = 0.05 a", ef, 1e-8),
        check("separation_scaling", "limiting_case", "max |slope + 1| (energy) and |slope + 2| (force)",
              max(max(abs(v["energy"] + 1), abs(v["force"] + 2)) for v in se["slopes"].values()), 1e-6),
        check("euler_maclaurin_vs_sum", "analytic_comparison",
              "max |Euler-Maclaurin (order 8) / mode sum - 1| at eps = 0.05 a", eml, 1e-8),
        check("zeta_continuation", "analytic_comparison", "max |zeta-continued value / analytic - 1|", zeta, 1e-12),
        check("sharp_cutoff_nonconvergence", "limiting_case",
              "spread of Delta E a for a sharp cutoff over eps in [0.002, 0.01] (must be large: no limit)",
              cu["sharp_spread"], 1.0, ok=cu["sharp_spread"] > 1.0),
        check("precision_consistency", "convergence", "max |float64 - mpmath| a at eps >= 0.1 a",
              metrics["precision"]["float64_vs_mp_at_large_eps"], 1e-12),
        check("extended_precision", "convergence", "max error of the 40-digit mode sum vs the 60-digit identity",
              metrics["precision"]["worst_mp_error"], 1e-20),
        check("em_pressure", "analytic_comparison", "|P / (-pi^2/240 a^4) - 1| (Richardson in eps)",
              abs(em["P_extrapolated"] / em["P_analytic"] - 1), 1e-6),
        check("em_energy", "analytic_comparison", "|E/A / (-pi^2/720 a^3) - 1| (Richardson in eps)",
              abs(em["E_extrapolated"] / em["E_analytic"] - 1), 1e-6),
        check("em_order", "convergence", "|observed order of the EM pressure error in eps - 2|",
              abs(em["order_P"] - 2), 0.05),
        check("em_separation_scaling", "limiting_case", "|slope of log|P| vs log a + 4| (10 nm - 10 um)",
              abs(em["si_slope"] + 4), 1e-6),
        check("em_si_value", "dimensional_analysis", "|P(1 um) / (-1.3001e-3 Pa) - 1| (SI via hbar c)",
              abs(one["P_Pa"] / -1.3001e-3 - 1), 1e-3),
    ]
    (RES / "metrics.json").write_text(json.dumps(metrics, indent=1, default=float))
    (RES / "checks.json").write_text(json.dumps(checks, indent=1))
    print(f"{sum(c['passed'] for c in checks)}/{len(checks)} checks passed;", metrics["total_runtime_s"], "s")
    for c in checks:
        if not c["passed"]:
            print("FAILED", c["name"], c["measured"], c["threshold"])


if __name__ == "__main__":
    main()
