"""Runs experiments E1-E8, writes results/experiment_results, figures/, results/metrics.json and
results/checks.json. Configuration: PROJECT_CONFIG or configs/default.json."""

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
    for name, key in (("potentials", "potentials"), ("stability", "stability"), ("precession_study", "precession"),
                      ("deflection_study", "deflection"), ("lensing", "lensing"), ("horizon", "horizon"),
                      ("numerics", "numerics")):
        t = time.time()
        data[name] = getattr(ex, name)(cfg[key])
        timing[name] = round(time.time() - t, 1)
        (DATA / f"{name}.json").write_text(json.dumps({"config": cfg[key], **data[name]}, default=float))
        print(name, timing[name], "s", flush=True)
    figures.make_all(data, FIG)
    po, st, pr, de, le, ho, nu = (data[k] for k in ("potentials", "stability", "precession_study", "deflection_study",
                                                      "lensing", "horizon", "numerics"))
    rows = pr["rows"]
    weak = [r for r in rows if r["p"] >= 100]
    drows = de["rows"]
    far = [r for r in drows if r["b"] >= 100]
    checks = [
        check("isco_angular_momentum", "limiting_case", "|L_isco / (2 sqrt(3) M) - 1| (numerical search for a minimum of V)",
              abs(po["L_isco"] / (2 * np.sqrt(3)) - 1), 1e-8),
        check("isco_radius", "limiting_case", "|r_isco - 6M| / M (inflection point; precision ~ sqrt of dV/dr's)",
              abs(po["r_isco"] - 6), 1e-3),
        check("photon_sphere", "limiting_case", "|r_ph - 3M| / M (maximum of the null potential)", abs(po["r_photon"] - 3), 1e-6),
        check("critical_impact_parameter", "limiting_case", "|b_c / (3 sqrt(3) M) - 1|", abs(po["b_c"] / (3 * np.sqrt(3)) - 1), 1e-10),
        check("marginally_bound_orbit", "limiting_case", "|r_mb - 4M| / M and |L_mb - 4M| / M",
              max(abs(po["r_mb"] - 4), abs(po["L_mb"] - 4)), 1e-8),
        check("epicyclic_frequency", "analytic_comparison", "max |omega_r,measured / omega_r - 1| (r = 7, 10, 20 M)",
              max(x["rel_err"] for x in st["stable"]), 1e-3),
        check("unstable_growth_rate", "analytic_comparison", "max |growth rate / sqrt(-omega_r^2) - 1| (r = 4.5, 5, 5.5 M)",
              max(x["rel_err"] for x in st["unstable"]), 2e-2),
        check("precession_orbit_vs_closed_form", "analytic_comparison",
              "max |dphi(integrated orbit) - dphi(elliptic K)| [rad]", max(abs(r["measured"] - r["closed_form"]) for r in rows), 1e-7),
        check("precession_weak_field", "limiting_case", "max |dphi / (6 pi M/p) - 1| / (10 M/p) for p >= 100 M",
              max(abs(r["closed_form"] / r["weak_field"] - 1) / (10 / r["p"]) for r in weak), 1.0),
        check("mercury_perihelion", "analytic_comparison", "|Mercury GR precession - 42.98 arcsec/century|",
              abs(pr["mercury"]["arcsec_per_century"] - 42.98), 0.01),
        check("ray_tracing_vs_closed_form", "analytic_comparison", "max |dphi(ray) / dphi(elliptic F) - 1|",
              max(r["rel_err"] for r in drows), 1e-8),
        check("null_constraint", "geodesic_constraint", "max |g(k, k)| at the end of each ray", max(r["null_norm"] for r in drows), 1e-9),
        check("deflection_weak_field", "limiting_case", "max |alpha b/4M - 1 - (15 pi/16) M/b| / (20 (M/b)^2) for b >= 100 M",
              max(abs(r["alpha"] * r["b"] / 4 - 1 - 15 * np.pi / 16 / r["b"]) / (20 / r["b"] ** 2) for r in far), 1.0),
        check("sun_limb_deflection", "analytic_comparison", "|deflection at the solar limb - 1.75 arcsec|",
              abs(de["sun_limb_arcsec"] - 1.75), 0.01),
        check("strong_deflection_slope", "limiting_case", "|a + 1| in alpha = -a ln(b/b_c - 1) + b_bar", abs(de["strong"]["slope"] + 1), 1e-2),
        check("strong_deflection_intercept", "analytic_comparison", "|b_bar - (ln(216 (7 - 4 sqrt 3)) - pi)|",
              abs(de["strong"]["intercept"] - (np.log(216 * (7 - 4 * np.sqrt(3))) - np.pi)), 1e-2),
        check("capture_criterion", "limiting_case", "rays with b < b_c not captured, or b > b_c captured",
              sum(x["captured"] != x["expected"] for x in de["capture"]), 0),
        check("einstein_ring_weak_field", "limiting_case", "|theta_ring / theta_E - 1| / (3 M / b_E)",
              abs(le["ring_ratio"] - 1) / (3 / le["b_E"]), 1.0),
        check("lens_images_weak_field", "limiting_case", "max |theta_image / theta_weak - 1| / (3 M / b_image)",
              max(abs(a / b - 1) / (3 / (a * cfg["lensing"]["r_o"])) for a, b in zip(le["images_exact"], le["images_weak_field"], strict=True)), 1.0),
        check("relativistic_rings_ordered", "limiting_case", "relativistic rings lie outside b_c and converge to it",
              0.0, 0.0, ok=all(r["b"] > 3 * np.sqrt(3) for r in le["rings"]) and le["rings"][1]["b"] > le["rings"][2]["b"]),
        check("infall_proper_time", "analytic_comparison", "max |tau / tau_cycloid - 1| (Schwarzschild coordinates, r > 2M)",
              ho["schw"]["tau_rel_err"], 1e-8),
        check("infall_eddington_finkelstein", "analytic_comparison", "max |tau / tau_cycloid - 1| through the horizon (EF)",
              ho["ef"]["tau_rel_err"], 1e-8),
        check("horizon_crossing_regular", "boundary_conditions", "EF solution reaches r < M with finite v",
              ho["ef"]["r_min"], 1.0, ok=ho["ef"]["r_min"] < 1.0 and np.isfinite(ho["ef"]["v_at_horizon"])),
        check("rk4_order", "convergence", "|observed RK4 order - 4|", abs(nu["rk4_order"] - 4), 0.2),
        check("normalization_long_orbit", "geodesic_constraint", "max |g(u, u) + 1| over 20 radial periods",
              nu["long"]["norm_drift"], 1e-9),
        check("conserved_quantities_long_orbit", "conservation", "max relative drift of E and L over 20 radial periods",
              max(nu["long"]["E_drift"], nu["long"]["L_drift"]), 1e-9),
    ]
    metrics = {"timing_s": timing, "total_runtime_s": round(time.time() - t0, 1),
               "special_radii": {k: po[k] for k in ("r_isco", "L_isco", "E_isco", "binding_isco", "r_photon", "b_c",
                                                     "r_mb", "L_mb")},
               "epicyclic": [{k: x[k] for k in ("r", "omega_measured", "omega_theory", "rel_err")} for x in st["stable"]],
               "instability": [{k: x[k] for k in ("r", "rate_measured", "rate_theory", "rel_err")} for x in st["unstable"]],
               "precession": rows, "mercury": pr["mercury"],
               "deflection": [{k: r[k] for k in ("b", "alpha", "wf1", "wf2", "rel_err", "r_min")} for r in drows],
               "strong_deflection": {k: de["strong"][k] for k in ("slope", "intercept")}, "sun_limb_arcsec": de["sun_limb_arcsec"],
               "capture": de["capture"], "lensing": {k: le[k] for k in ("rings", "theta_E_weak", "ring_ratio", "b_E",
                                                                          "images_exact", "images_weak_field")},
               "infall": {"tau_total": ho["tau_total"], "schw": {k: ho["schw"][k] for k in ("tau_rel_err", "t_at_stop",
                                                                                           "r_at_stop", "tau_at_stop")},
                          "ef": {k: ho["ef"][k] for k in ("tau_rel_err", "v_at_horizon", "tau_at_horizon", "r_min")},
                          "kretschmann_at_horizon": ho["kretschmann_at_horizon"]},
               "numerics": {"rk4_err": nu["rk4_err"], "rk4_order": nu["rk4_order"], "tol": nu["tol"],
                            **{k: v for k, v in nu["long"].items() if not isinstance(v, list)}}}
    (RES / "metrics.json").write_text(json.dumps(metrics, indent=1, default=float))
    (RES / "checks.json").write_text(json.dumps(checks, indent=1))
    print(json.dumps({"passed": sum(c["passed"] for c in checks), "of": len(checks),
                      "failed": [c["name"] for c in checks if not c["passed"]], "runtime_s": metrics["total_runtime_s"]}))


if __name__ == "__main__":
    main()
