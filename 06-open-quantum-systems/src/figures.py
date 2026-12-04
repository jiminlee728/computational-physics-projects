"""Figures for Project 06 (PNG and SVG) and figures/figure_questions.json."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 130,
                     "savefig.bbox": "tight", "legend.frameon": False})
CM = plt.get_cmap("viridis")
QUESTIONS: dict[str, str] = {}


def _save(fig, out: Path, name: str, q: str) -> None:
    for ext in ("png", "svg"):
        fig.savefig(out / f"{name}.{ext}")
    plt.close(fig)
    QUESTIONS[f"{name}.png"] = q


def _c(i, n):
    return CM(0.1 + 0.8 * i / max(n - 1, 1))


def amplitude_damping(d, out):
    t = np.array(d["t"])
    fig, axs = plt.subplots(1, 3, figsize=(10.5, 2.7))
    axs[0].plot(t, d["p_excited"], color="k", lw=1.2, label="excited population")
    axs[0].plot(t, d["coherence_abs"], color="C3", lw=1.2, label="|coherence|")
    axs[0].plot(t, d["p_excited"][0] * np.exp(-t / d["T1_exact"]), "--", color="0.5", lw=0.8, label="e^{-t/T1}, e^{-t/2T1}")
    axs[0].plot(t, d["coherence_abs"][0] * np.exp(-t / (2 * d["T1_exact"])), "--", color="0.5", lw=0.8)
    axs[0].set_xlabel("t (1/gamma_1)")
    axs[0].legend(fontsize=7)
    axs[1].plot(t, d["purity"], color="k")
    axs[1].set_ylabel("purity Tr rho^2")
    axs[1].set_xlabel("t")
    axs[2].plot(t, d["entropy"], color="k")
    axs[2].axhline(np.log(2), color="0.6", lw=0.7, ls=":", label="ln 2")
    axs[2].set_ylabel("von Neumann entropy")
    axs[2].set_xlabel("t")
    axs[2].legend(fontsize=7)
    _save(fig, out, "amplitude_damping", "Why does the coherence of a decaying qubit vanish at half the rate of the "
          "population, and why are purity and entropy not monotonic?")


def dephasing(d, out):
    t = np.array(d["t"])
    fig, axs = plt.subplots(1, 2, figsize=(9, 2.8))
    r = next(r for r in d["rows"] if r["ramsey_x"] is not None)
    axs[0].plot(t, r["ramsey_x"], color="k", lw=0.8)
    env = np.exp(-t / r["T2_pred"])
    axs[0].plot(t, env, "--", color="C3", lw=0.8, label=f"+-exp(-t/T2), T2 = {r['T2_pred']:.2f}")
    axs[0].plot(t, -env, "--", color="C3", lw=0.8)
    axs[0].set_xlabel("t")
    axs[0].set_ylabel("<X> (Ramsey signal)")
    axs[0].set_title(f"gamma_1 = {r['gamma1']}, gamma_phi = {r['gamma_phi']}", fontsize=8)
    axs[0].legend(fontsize=7)
    g1s = sorted({x["gamma1"] for x in d["rows"]})
    for i, g1 in enumerate(g1s):
        rr = [x for x in d["rows"] if x["gamma1"] == g1]
        x = [1 / x_["Tphi"] if np.isfinite(x_["Tphi"]) else 0 for x_ in rr]
        axs[1].plot(x, [1 / x_["T2_fit"] for x_ in rr], "o", color=_c(i, len(g1s)), mfc="none", label=f"1/T1 = {g1}")
        xs = np.linspace(0, max(x), 20)
        axs[1].plot(xs, g1 / 2 + xs, color=_c(i, len(g1s)), lw=0.8)
    axs[1].set_xlabel("1/T_phi = 2 gamma_phi")
    axs[1].set_ylabel("1/T2 (fitted)")
    axs[1].set_title("lines: 1/T2 = 1/(2 T1) + 1/T_phi", fontsize=8)
    axs[1].legend(fontsize=7)
    _save(fig, out, "dephasing_T2", "How do energy relaxation and pure dephasing combine into the coherence time T2, "
          "and why can T2 never exceed 2 T1?")


def rabi(d, out):
    t = np.array(d["t"])
    fig, axs = plt.subplots(1, 2, figsize=(10, 2.9))
    for i, c in enumerate(d["cases"][:5]):
        axs[0].plot(t, c["p_excited"], lw=0.9, color=_c(i, 5),
                    label=f"Omega={c['Omega']}, Delta={c['Delta']}, g1={c['gamma1']}, gphi={c['gamma_phi']}")
        if c["pee_ss_analytic"] is not None:
            axs[0].axhline(c["pee_ss_analytic"], color=_c(i, 5), lw=0.6, ls=":")
    axs[0].set_xlim(0, 20)
    axs[0].set_xlabel("t")
    axs[0].set_ylabel("excited population")
    axs[0].legend(fontsize=6, loc="upper right")
    c = d["cases"][3]
    b = np.array(c["bloch"])
    axs[1].plot(b[:, 1], b[:, 2], color="k", lw=0.7)
    th = np.linspace(0, 2 * np.pi, 200)
    axs[1].plot(np.cos(th), np.sin(th), color="0.7", lw=0.6)
    axs[1].set_aspect("equal")
    axs[1].set_xlabel("<Y>")
    axs[1].set_ylabel("<Z>")
    axs[1].set_title("Bloch vector spirals into the interior (resonant, gamma_phi > 0)", fontsize=8)
    _save(fig, out, "rabi", "How do damping and dephasing turn Rabi oscillations into a mixed steady state, and how "
          "does detuning change the oscillation?")


def two_qubit(d, out):
    t = np.array(d["t"])
    fig, axs = plt.subplots(1, 3, figsize=(11, 2.8))
    axs[0].plot(t, d["dephasing"]["C"], color="k", label="Phi+, local dephasing")
    keys = sorted(d["amplitude_damping"], key=float)
    for i, k in enumerate(keys):
        s = d["amplitude_damping"][k]
        axs[0].plot(t, s["C"], color=_c(i, len(keys)), label=f"|a|^2 = {k}, local damping")
        axs[0].plot(t, s["C_analytic"], ":", color="C3", lw=0.8)
        if s["t_esd_analytic"]:
            axs[0].axvline(s["t_esd_analytic"], color=_c(i, len(keys)), lw=0.6, ls="--")
    axs[0].set_xlabel("t")
    axs[0].set_ylabel("concurrence")
    axs[0].legend(fontsize=6)
    for i, k in enumerate(keys):
        s = d["amplitude_damping"][k]
        axs[1].plot(t, s["mutual_information"], color=_c(i, len(keys)), label=f"|a|^2 = {k}")
        axs[2].plot(t, s["entropy_A"], color=_c(i, len(keys)))
    axs[1].set_xlabel("t")
    axs[1].set_ylabel("mutual information I(A:B) (nats)")
    axs[1].legend(fontsize=7)
    axs[2].set_xlabel("t")
    axs[2].set_ylabel("S(rho_A) (nats)")
    _save(fig, out, "entanglement", "Why can entanglement vanish in finite time while correlations decay smoothly, "
          "and which initial states show sudden death?")


def channels(d, out):
    fig, ax = plt.subplots(figsize=(5.5, 2.9))
    gens = sorted({r["generator"] for r in d["rows"]})
    for i, g in enumerate(gens):
        rr = [r for r in d["rows"] if r["generator"] == g]
        ax.plot([r["t"] for r in rr], [r["choi_min_eig"] for r in rr], "o-", ms=3, lw=0.8, color="C3" if "invalid" in g else _c(i, len(gens)), label=g)
    ax.axhline(0, color="0.5", lw=0.6)
    ax.set_xlabel("t")
    ax.set_ylabel("min eigenvalue of the Choi matrix")
    ax.legend(fontsize=7)
    _save(fig, out, "complete_positivity", "Which generators produce completely positive maps, and how does the Choi "
          "matrix expose a generator with a negative rate?")


def non_markovian(d, out):
    fig, axs = plt.subplots(1, 3, figsize=(11, 2.8))
    for i, r in enumerate(d["rows"]):
        t = np.array(r["t"])
        col = "k" if r["regime"] == "weak" else "C3"
        lab = f"{r['regime']}: gamma0={r['gamma0']}, lambda={r['lambda']}"
        axs[0].plot(t, r["p_excited"], color=col, label=lab)
        axs[0].plot(t, r["markov_p_excited"], ":", color=col, lw=0.8)
        rate = np.array(r["rate"])
        axs[1].plot(t[1:], np.clip(rate, -5, 5), color=col, lw=0.8, label=lab)
        axs[2].plot(t, r["trace_distance"], color=col, lw=0.9)
    axs[0].set_xlabel("t")
    axs[0].set_ylabel("excited population (dotted: Markov)")
    axs[0].legend(fontsize=7)
    axs[1].axhline(0, color="0.5", lw=0.6)
    axs[1].set_xlabel("t")
    axs[1].set_ylabel("gamma(t) (clipped to +-5 for display)")
    axs[2].set_xlabel("t")
    axs[2].set_ylabel("trace distance D(rho_e, rho_g)")
    _save(fig, out, "non_markovian", "When does a reservoir with memory make the decay rate negative, and how does "
          "information flow back into the qubit?")


def numerics(d, out):
    fig, ax = plt.subplots(figsize=(4.5, 2.9))
    dt = [r["dt"] for r in d["rk4"]]
    err = [r["err"] for r in d["rk4"]]
    ax.loglog(dt, err, "o-", color="k", ms=4)
    ax.loglog(dt, err[0] * (np.array(dt) / dt[0]) ** 4, "--", color="C3", lw=0.8, label="slope 4")
    ax.set_xlabel("RK4 time step")
    ax.set_ylabel("max |rho_RK4 - rho_expm|")
    ax.legend(fontsize=7)
    _save(fig, out, "rk4_convergence", "Does the RK4 integrator converge to the exact propagator at fourth order?")


def make_all(data, out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    amplitude_damping(data["amplitude_damping"], out)
    dephasing(data["dephasing"], out)
    rabi(data["rabi"], out)
    two_qubit(data["two_qubit"], out)
    channels(data["channels"], out)
    non_markovian(data["non_markovian"], out)
    numerics(data["numerics"], out)
    (out / "figure_questions.json").write_text(json.dumps(QUESTIONS, indent=1))
