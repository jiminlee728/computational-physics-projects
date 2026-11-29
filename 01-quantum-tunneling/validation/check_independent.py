"""Independent cross-checks. Imports nothing from src/: the stationary problem is re-solved with
Numerov integration (a different algorithm from the transfer-matrix method used in the project) and compared
with the measured packet transmissions and the measured resonance lifetime."""

import json

import numpy as np


def numerov_t(e, v_func, x_left, x_right, h=1e-3):
    """|t|^2 by integrating psi'' = 2 (V - E) psi from the right, starting from the outgoing wave e^{ikx}."""
    k = np.sqrt(2 * e)
    xs = np.arange(x_right, x_left - h, -h)
    f = 2 * (v_func(xs) - e)
    psi = np.empty(len(xs), complex)
    psi[0], psi[1] = np.exp(1j * k * xs[0]), np.exp(1j * k * xs[1])
    c = h * h / 12
    for i in range(1, len(xs) - 1):
        psi[i + 1] = (2 * psi[i] * (1 + 5 * c * f[i]) - psi[i - 1] * (1 - c * f[i - 1])) / (1 - c * f[i + 1])
    # In the free region on the left psi = A e^{ikx} + B e^{-ikx}; with t = 1 on the right, T = 1/|A|^2.
    x0, x1 = xs[-1], xs[-2]
    m = np.array([[np.exp(1j * k * x0), np.exp(-1j * k * x0)], [np.exp(1j * k * x1), np.exp(-1j * k * x1)]])
    a, _ = np.linalg.solve(m, [psi[-1], psi[-2]])
    return 1 / abs(a) ** 2


def box(height, width, center):
    return lambda x: np.where(np.abs(x - center) < width / 2, height, 0.0)


def packet_avg(k0, sigma, tfun, n=48):
    # Gauss-Hermite quadrature over the Gaussian momentum distribution (independent of the project's trapezoid)
    z, w = np.polynomial.hermite_e.hermegauss(n)
    ks = k0 + z / (2 * sigma)
    return float(np.sum(w * np.array([tfun(kk**2 / 2) for kk in ks])) / np.sum(w))


def run():
    out = []
    sweep = np.load("results/experiment_results/single_barrier_sweep.npz")["rows"]
    meta = json.load(open("results/experiment_results/single_barrier_sweep.json"))
    sigma = meta["config"]["sigma"]
    devs = []
    for width, k0, _e0, t_flux, *_ in sweep[::3]:  # every third run keeps the Numerov cost modest
        v = box(1.0, width, 0.0)
        devs.append(abs(t_flux - packet_avg(k0, sigma, lambda e, v=v, w=width: numerov_t(e, v, -w / 2 - 1, w / 2 + 1))))
    out.append({"name": "numerov_packet_average_single", "category": "analytic_comparison",
                "metric": "max |T_packet - Numerov bandwidth average| (single barrier, subset)",
                "measured": max(devs), "threshold": 3e-3, "passed": max(devs) < 3e-3})
    d = json.load(open("results/experiment_results/double_barrier.json"))
    b = d["barrier"]
    c = b["separation"] / 2 + b["width"] / 2
    vd = lambda x: box(b["height"], b["width"], -c)(x) + box(b["height"], b["width"], c)(x)  # noqa: E731
    lo, hi = -c - b["width"] / 2 - 1, c + b["width"] / 2 + 1
    e_res = d["resonances"][1]["energy"]
    es = np.linspace(e_res - 0.05, e_res + 0.05, 801)
    ts = np.array([numerov_t(e, vd, lo, hi, h=2e-3) for e in es])
    p = int(np.argmax(ts))
    half = ts[p] / 2
    left = np.interp(half, ts[: p + 1], es[: p + 1])
    right = np.interp(half, ts[p:][::-1], es[p:][::-1])
    fwhm = right - left
    out.append({"name": "numerov_resonance_energy", "category": "analytic_comparison",
                "metric": "|E_res(Numerov) - E_res(TMM)| / Gamma", "measured": abs(es[p] - e_res) / fwhm,
                "threshold": 0.05, "passed": abs(es[p] - e_res) / fwhm < 0.05})
    out.append({"name": "numerov_width_vs_measured_decay", "category": "analytic_comparison",
                "metric": "|Gamma_decay(simulation) / FWHM(Numerov) - 1|", "measured": abs(d["gamma_fit"] / fwhm - 1),
                "threshold": 0.1, "passed": abs(d["gamma_fit"] / fwhm - 1) < 0.1})
    k_res = np.sqrt(2 * e_res)
    widest = d["runs"][-1]
    t_num = packet_avg(k_res, widest["sigma"], lambda e: numerov_t(e, vd, lo, hi, h=2e-3), n=64)
    out.append({"name": "numerov_narrowband_packet", "category": "analytic_comparison",
                "metric": f"|T_packet - Numerov average| for sigma = {widest['sigma']} at E2",
                "measured": abs(widest["T_flux"] - t_num), "threshold": 5e-3, "passed": abs(widest["T_flux"] - t_num) < 5e-3})
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, default=lambda o: o.item()))
