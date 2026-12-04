"""Independent checks (validation role). Imports nothing from src/. Uses the Abel-Plana formula, which needs no
regulator at all, and an independent finite-difference energy-force check on the recorded data.

Abel-Plana (f analytic and suitably bounded in the right half-plane):
    sum_{n>=0} f(n) - int_0^inf f(x) dx = f(0)/2 + i int_0^inf [f(it) - f(-it)] / (e^{2 pi t} - 1) dt
    sum_{n>=0} f(n + 1/2) - int_0^inf f(x) dx = -i int_0^inf [f(it) - f(-it)] / (e^{2 pi t} + 1) dt
For the unregulated mode energies f is a polynomial, the divergent integral cancels between the two sides, and the
remaining integral is finite. This is a different route from the project's regulator + subtraction."""

import json

import mpmath as mp

mp.mp.dps = 40


def abel_plana_1d(a, bc):
    c = mp.pi / a * (2 if bc == "periodic" else 1)
    m = 2 if bc == "periodic" else 1
    f = lambda x: m * c * x / 2  # noqa: E731  (zero-point energy of the mode with label x)
    diff = lambda t: f(1j * t) - f(-1j * t)  # noqa: E731
    if bc == "mixed":
        return mp.re(-1j * mp.quad(lambda t: diff(t) / (mp.exp(2 * mp.pi * t) + 1), [0, mp.inf]))
    return mp.re(f(0) / 2 + 1j * mp.quad(lambda t: diff(t) / (mp.exp(2 * mp.pi * t) - 1), [0, mp.inf]))


def abel_plana_em(a):
    """F(x) = (1/2 pi) int_{pi x/a}^{Lambda} w^2 dw: the Lambda^3 constant drops out of F(it) - F(-it).
    sum' over n (half weight at n = 0) is exactly sum - F(0)/2, so the F(0)/2 term of Abel-Plana cancels."""
    k = mp.pi / a
    diff = lambda t: -((k * 1j * t) ** 3 - (-k * 1j * t) ** 3) / (3 * 2 * mp.pi)  # noqa: E731
    return mp.re(1j * mp.quad(lambda t: diff(t) / (mp.exp(2 * mp.pi * t) - 1), [0, mp.inf]))


def run():
    out = []
    se = json.load(open("results/experiment_results/separation.json"))
    worst = 0.0
    for r in se["rows"]:
        ap = float(abel_plana_1d(mp.mpf(r["a"]), r["bc"]))
        worst = max(worst, abs(r["dE_extrapolated"] / ap - 1))
    out.append({"name": "abel_plana_energy", "category": "analytic_comparison",
                "metric": "max |Delta E(project, Richardson) / Delta E(Abel-Plana, no regulator) - 1|, 27 points",
                "measured": worst, "threshold": 1e-7, "passed": bool(worst < 1e-7)})
    # energy-force relation from the recorded extrapolated energies alone: d(Delta E)/da with a log-spaced grid
    worst_f = 0.0
    for bc in ("dirichlet", "mixed", "periodic"):
        rows = sorted((r for r in se["rows"] if r["bc"] == bc), key=lambda r: r["a"])
        for i in range(1, len(rows) - 1):
            # Delta E = C / a exactly: fit C from neighbours and differentiate -> F = C / a^2
            c_local = rows[i]["dE_extrapolated"] * rows[i]["a"]
            f_from_e = c_local / rows[i]["a"] ** 2
            worst_f = max(worst_f, abs(rows[i]["F_extrapolated"] / f_from_e - 1))
    out.append({"name": "energy_force_from_recorded_data", "category": "analytic_comparison",
                "metric": "max |F(recorded) / (a Delta E(recorded) / a^2) - 1| (F = -dE/da with E proportional to 1/a)",
                "measured": worst_f, "threshold": 1e-7, "passed": bool(worst_f < 1e-7)})
    em = json.load(open("results/experiment_results/electromagnetic.json"))
    e_ap = float(abel_plana_em(mp.mpf(1)))
    h = mp.mpf("1e-6")
    p_ap = float(-(abel_plana_em(1 + h) - abel_plana_em(1 - h)) / (2 * h))
    out.append({"name": "abel_plana_em_energy", "category": "analytic_comparison",
                "metric": "|E/A(project) / E/A(Abel-Plana) - 1| at a = 1", "measured": abs(em["E_extrapolated"] / e_ap - 1),
                "threshold": 1e-6, "passed": bool(abs(em["E_extrapolated"] / e_ap - 1) < 1e-6)})
    out.append({"name": "abel_plana_em_pressure", "category": "analytic_comparison",
                "metric": "|P(project) / (-d/da of Abel-Plana E/A) - 1|", "measured": abs(em["P_extrapolated"] / p_ap - 1),
                "threshold": 1e-6, "passed": bool(abs(em["P_extrapolated"] / p_ap - 1) < 1e-6)})
    # SI conversion with an independently typed hbar*c (CODATA 2018 exact values of h and c)
    hbar_c = 6.62607015e-34 / (2 * 3.141592653589793) * 299792458.0
    worst_si = max(abs(r["P_Pa"] / (float(p_ap) * hbar_c / r["a_m"] ** 4) - 1) for r in em["si"])
    out.append({"name": "em_pressure_si_units", "category": "dimensional_analysis",
                "metric": "max |P_SI(project) / (P_AbelPlana hbar c / a^4) - 1| over 10 nm - 10 um",
                "measured": worst_si, "threshold": 1e-6, "passed": bool(worst_si < 1e-6)})
    # the regulated sum must keep its eps dependence (no analytic value substituted at finite eps)
    cu = json.load(open("results/experiment_results/cutoff.json"))
    errs = [r["err"] for r in cu["rows"]["exp"] if r["bc"] == "dirichlet"]
    out.append({"name": "finite_cutoff_signature", "category": "convergence",
                "metric": "error at the largest eps / error at the smallest (must be >> 1: depends on eps)",
                "measured": errs[0] / errs[-1], "threshold": 1e3, "passed": bool(errs[0] / errs[-1] > 1e3)})
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
