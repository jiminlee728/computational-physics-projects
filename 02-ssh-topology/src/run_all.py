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
    for name, key in (("bands_and_gap", "bands"), ("winding", "winding"), ("zak", "zak"), ("spectra", "spectra"),
                      ("edge_states", "edge"), ("splitting", "splitting"), ("disorder", "disorder"),
                      ("hermiticity_and_convergence", "checks")):
        t = time.time()
        data[name] = getattr(ex, name)(cfg[key])
        timing[name] = round(time.time() - t, 1)
        (DATA / f"{name}.json").write_text(json.dumps({"config": cfg[key], **data[name]}, default=float))
        print(name, timing[name], "s", flush=True)
    figures.make_all(data, FIG)
    b, wd, z, sp, ed, spl, dis = (data[k] for k in ("bands_and_gap", "winding", "zak", "spectra", "edge_states",
                                                      "splitting", "disorder"))
    hc = data["hermiticity_and_convergence"]
    wc = [e for _, e in hc["winding_conv"]]
    zr = z["rows"]
    zak_basis = max(abs(abs(r["basis"]) - (np.pi if r["w"] > r["v"] else 0)) for r in zr)
    zak_gauge = max(abs(np.angle(np.exp(1j * (r["basis"] - r["basis_random_gauge"])))) for r in zr)
    zak_swap = max(abs(np.angle(np.exp(1j * (r["basis"] - r["swapped_cell"] - np.pi)))) for r in zr)
    zak_embed = max(abs(np.angle(np.exp(1j * (r["embedded_half"] - r["basis"] - np.pi / 2)))) for r in zr)
    hop, ons = dis["hopping"], dis["onsite"]
    weak = [r for r in hop if 0 < r["W"] <= cfg["disorder"]["weak_max"]]
    fs_big = [r for r in dis["finite_size"] if r["N"] >= cfg["disorder"]["fs_criterion_n_over_nstar"] * r["n_star"]]
    checks = [
        check("hermiticity", "hermiticity", f"max |H - H^dagger| over {hc['n_matrices']} Hamiltonians (Bloch, open, "
              "periodic, both disorder types)", hc["hermiticity_err"], 1e-15),
        check("real_space_winding_convergence", "convergence",
              "|nu_real(N = 160) - 1|, clean chain v/w = 0.8 (and monotone decrease in N)", wc[-1], 1e-6,
              ok=wc[-1] < 1e-6 and all(a > b for a, b in zip(wc, wc[1:]))),
        check("gap_formula", "analytic_comparison", "max |gap - 2|v - w||", b["gap_err"], 1e-12),
        check("pbc_equals_bloch", "consistency", "max |E_PBC - E_Bloch(2 pi m / N)|", b["pbc_vs_bloch"], 1e-12),
        check("winding_phase_formula", "topology", "max |nu_phase - Theta(w - v)| off the critical line",
              wd["max_phase_err"], 1e-9),
        check("winding_interface", "topology", "grid points where interface.winding_number != Theta(w - v)",
              wd["interface_mismatch"], 0),
        check("winding_integral_formula", "topology", "max |nu_integral - Theta(w - v)| off the critical line",
              wd["max_integral_err"], 1e-9),
        check("zak_quantized", "topology", "max ||gamma_basis| - pi nu|", zak_basis, 1e-9),
        check("zak_gauge_invariant", "symmetry", "max |gamma - gamma(random gauge)| (mod 2 pi)", zak_gauge, 1e-9),
        check("zak_cell_choice", "topology", "max |gamma(v,w) - gamma(w,v) - pi| (mod 2 pi)", zak_swap, 1e-9),
        check("zak_embedding_shift", "consistency", "max |gamma_embedded(d=1/2) - gamma_basis - pi/2| (mod 2 pi)",
              zak_embed, 1e-9),
        check("chiral_symmetry_open", "symmetry", "max |Gamma H + H Gamma|", sp["chiral_anticommutator"], 1e-14),
        check("bulk_boundary_correspondence", "topology", "OBC zero-mode count != 2 nu (|v - w| > margin)",
              sp["zero_mode_mismatch"], 0),
        check("no_zero_modes_pbc", "topology", "PBC zero modes away from the transition",
              sp["pbc_zero_modes_away_from_transition"], 0),
        check("edge_state_analytic", "analytic_comparison", "min overlap |<psi_L|psi_analytic>| (N = 30, v <= 0.5)",
              1 - min(ed["profiles"][k]["overlap_analytic"] for k in ed["profiles"] if float(k) <= 0.5), 1e-9),
        check("edge_state_sublattice", "symmetry", "1 - A-sublattice weight of the left edge state",
              1 - min(p["left_A_weight"] for p in ed["profiles"].values()), 1e-12),
        check("localization_length", "analytic_comparison", "max |xi_fit / (1/ln(w/v)) - 1|", ed["xi_rel_err"], 1e-6),
        check("finite_size_splitting", "analytic_comparison",
              "max |E_split / ((w^2-v^2)/w (v/w)^N) - 1| for N >= 24", spl["max_rel_err_asymptotic"], 1e-2),
        check("chiral_disorder_zero_modes", "robustness", "max over realizations of min|E|, hopping disorder W <= weak_max",
              max(r["E_min_max"] for r in weak), 1e-10),
        check("chiral_disorder_spectral_symmetry", "symmetry", "max |E_i + E_{2N-1-i}|, hopping disorder (all W)",
              max(r["asym_max"] for r in hop), 1e-10),
        check("onsite_disorder_lifts_zero_modes", "robustness",
              "median min|E| with on-site disorder W = weak_max (must exceed 1e-3)",
              [r for r in ons if r["W"] == cfg["disorder"]["weak_max"]][0]["E_min_median"], 1e-3,
              ok=[r for r in ons if r["W"] == cfg["disorder"]["weak_max"]][0]["E_min_median"] > 1e-3),
        check("disordered_winding_weak", "topology", "max |<nu> - 1|, hopping disorder W <= weak_max",
              max(abs(r["nu_mean"] - 1) for r in weak), 1e-2),
        check("disordered_winding_large_N", "topology", "max |<nu> - 1| for N >= 10 N* (finite-size study)",
              max(abs(r["nu_mean"] - 1) for r in fs_big) if fs_big else float("nan"), 5e-2),
    ]
    metrics = {"timing_s": timing, "total_runtime_s": round(time.time() - t0, 1),
               "gap_err": b["gap_err"], "zak": zr, "zak_basis_quantization_any_nk": z["basis_quantization_err"],
               "zero_mode_mismatch": sp["zero_mode_mismatch"],
               "edge": {k: {kk: p[kk] for kk in ("energies", "left_A_weight", "overlap_analytic")}
                        for k, p in ed["profiles"].items()}, "xi": ed["xi"],
               "splitting_max_rel_err": spl["max_rel_err_asymptotic"],
               "splitting_samples": {k: v[-3:] for k, v in spl["rows"].items()},
               "disorder_hopping": hop, "disorder_onsite": ons, "disorder_finite_size": dis["finite_size"],
               "disorder_inv_xi0": dict(zip(map(str, dis["W"]), dis["inv_xi0"], strict=True)),
               "hermiticity_err": hc["hermiticity_err"], "winding_convergence": hc["winding_conv"]}
    (RES / "metrics.json").write_text(json.dumps(metrics, indent=1, default=float))
    (RES / "checks.json").write_text(json.dumps(checks, indent=1))
    print(json.dumps({"passed": sum(c["passed"] for c in checks), "of": len(checks),
                      "failed": [c["name"] for c in checks if not c["passed"]], "runtime_s": metrics["total_runtime_s"]}))


if __name__ == "__main__":
    main()
