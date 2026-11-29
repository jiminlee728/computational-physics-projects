"""Independent cross-checks. Imports nothing from src/ and uses different methods:
argument principle for the winding number, Sturm-sequence bisection for open-chain eigenvalues, the analytic
Berry connection for the Zak phase, and a Monte Carlo Lyapunov exponent for the disordered localization length."""

import json

import numpy as np


def sturm_count(diag, off, x):
    """Number of eigenvalues < x of the symmetric tridiagonal matrix (diag, off) (LDL^T sign count)."""
    count, d = 0, 1.0
    for i in range(len(diag)):
        d = diag[i] - x - (off[i - 1] ** 2 / d if i > 0 else 0.0)
        if d == 0:
            d = 1e-300
        count += d < 0
    return count


def smallest_positive(diag, off, hi=10.0, tol=1e-300):
    """Smallest positive eigenvalue by bisection on the Sturm count (relative precision 1e-13)."""
    n_neg = sturm_count(diag, off, 0.0)
    lo, up = 0.0, hi
    for _ in range(2000):
        mid = 0.5 * (lo + up) if up > 1e3 * max(lo, tol) else np.sqrt(max(lo, tol) * up)
        if sturm_count(diag, off, mid) > n_neg:
            up = mid
        else:
            lo = mid
        if up - lo < 1e-13 * up:
            break
    return 0.5 * (lo + up)


def run():
    out = []
    # 1. winding number: zeros of f(z) = v + w z inside the unit disk (argument principle)
    wd = json.load(open("results/experiment_results/winding.json"))
    g = np.array(wd["grid"])
    mism = 0
    for i, w in enumerate(g):
        for j, v in enumerate(g):
            if abs(v - w) > 1e-9:
                mism += int(round(wd["phase"][i][j])) != int(abs(-v / w) < 1)
    out.append({"name": "winding_argument_principle", "category": "topology",
                "metric": "grid points where nu differs from #zeros of v + w z in |z| < 1", "measured": mism,
                "threshold": 0, "passed": bool(mism == 0)})
    # 2. finite-size splitting: Sturm bisection (no dense diagonalization). Dense eigensolvers are backward stable,
    #    so their eigenvalues carry an ABSOLUTE error ~ eps ||H|| (||H|| <= 2): the relative comparison is
    #    meaningful only for E > 1e-9 (eps ||H|| / E < 1e-6). Sturm counts on this zero-diagonal tridiagonal matrix
    #    are relatively accurate, so the analytic formula is tested over all N >= 24 down to E ~ 1e-30.
    sp = json.load(open("results/experiment_results/splitting.json"))
    devs, devs_formula = [], []
    for v, rows in sp["rows"].items():
        for n, e_meas, e_pred in rows:
            n = int(n)
            off = np.array([float(v) if i % 2 == 0 else 1.0 for i in range(2 * n - 1)])
            e_b = smallest_positive(np.zeros(2 * n), off)
            if e_meas > 1e-9:
                devs.append(abs(e_b / e_meas - 1))
            if n >= 24:
                devs_formula.append(abs(e_b / e_pred - 1))
    out.append({"name": "splitting_sturm_bisection", "category": "analytic_comparison",
                "metric": "max relative difference of the edge splitting, Sturm bisection vs project (E > 1e-9)",
                "measured": max(devs), "threshold": 1e-6, "passed": bool(max(devs) < 1e-6)})
    out.append({"name": "splitting_formula_sturm", "category": "analytic_comparison",
                "metric": "max |E_Sturm / ((w^2-v^2)/w (v/w)^N) - 1| for N >= 24 (no round-off floor)",
                "measured": max(devs_formula), "threshold": 1e-2, "passed": bool(max(devs_formula) < 1e-2)})
    # 3. Zak phase from the analytic lower-band state u = (1, -e^{-i phi})/sqrt 2: gamma = pi nu (mod 2 pi);
    #    with B displaced by d, u -> (u_A, e^{-ikd} u_B) and the Berry connection gains +d |u_B|^2 = d/2: shift +pi d
    z = json.load(open("results/experiment_results/zak.json"))
    errs = []
    for r in z["rows"]:
        nu = 1 if r["w"] > r["v"] else 0
        for key, d in (("basis", 0.0), ("embedded_half", 0.5)):
            errs.append(abs(np.angle(np.exp(1j * (r[key] - (np.pi * nu + np.pi * d))))))
    for dd, ys in z["sweep"].items():
        for v, gm in zip(z["sweep_v"], ys, strict=True):
            if abs(v - 1) > 1e-9:
                errs.append(abs(np.angle(np.exp(1j * (gm - (np.pi * (v < 1) + np.pi * float(dd)))))))
    out.append({"name": "zak_analytic_berry_connection", "category": "analytic_comparison",
                "metric": "max |gamma - (pi nu + pi d)| (mod 2 pi), all conventions", "measured": max(errs),
                "threshold": 1e-9, "passed": bool(max(errs) < 1e-9)})
    # 4. localization length of the clean edge state: zero-energy transfer matrix iterated numerically
    ed = json.load(open("results/experiment_results/edge_states.json"))
    xi_err = 0.0
    for v, xi_fit, _ in ed["xi"]:
        a, logs = 1.0, []
        for _ in range(200):
            a = -v / 1.0 * a
            logs.append(np.log(abs(a)))
        xi_tm = -1 / np.polyfit(np.arange(1, 201), logs, 1)[0]
        xi_err = max(xi_err, abs(xi_fit / xi_tm - 1))
    out.append({"name": "xi_transfer_matrix", "category": "analytic_comparison",
                "metric": "max |xi_fit / xi_transfer - 1|", "measured": xi_err, "threshold": 1e-6, "passed": bool(xi_err < 1e-6)})
    # 5. disordered zero-energy Lyapunov exponent by Monte Carlo vs the closed form used in the project
    m = json.load(open("results/metrics.json"))
    dis = json.load(open("results/experiment_results/disorder.json"))
    rng = np.random.default_rng(12345)
    v0, w0 = dis["config"]["v"], dis["config"]["w"]
    rel = []
    for wd_, inv in m["disorder_inv_xi0"].items():
        wd_ = float(wd_)
        x = rng.random((2, 2_000_000)) - 0.5
        mc = np.mean(np.log(np.abs(w0 + wd_ * x[0]))) - np.mean(np.log(np.abs(v0 + wd_ * x[1])))
        rel.append(abs(mc - inv))
    out.append({"name": "lyapunov_monte_carlo", "category": "analytic_comparison",
                "metric": "max |<ln|w|> - <ln|v|>| (Monte Carlo, 2e6 samples) - closed form", "measured": max(rel),
                "threshold": 5e-3, "passed": bool(max(rel) < 5e-3)})
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
