"""Figures for Project 05 (PNG and SVG) and figures/figure_questions.json."""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

import exact  # noqa: E402

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 130,
                     "savefig.bbox": "tight", "legend.frameon": False})
COLORS = plt.get_cmap("viridis")
TC = exact.TC
QUESTIONS: dict[str, str] = {}


def _save(fig, out: Path, name: str, question: str) -> None:
    for ext in ("png", "svg"):
        fig.savefig(out / f"{name}.{ext}")
    plt.close(fig)
    QUESTIONS[f"{name}.png"] = question


def _lc(i: int, n: int):
    return COLORS(0.1 + 0.8 * i / max(n - 1, 1))


def exact_comparison(d: dict, out: Path) -> None:
    fig, axs = plt.subplots(1, 4, figsize=(11, 2.6))
    T = np.array(d["T_curve"])
    for i, (L, c) in enumerate(sorted(d["curves"].items(), key=lambda x: int(x[0]))):
        for ax, q in zip(axs, ("e", "c", "abs_m", "binder")):
            ax.plot(T, c[q], color=_lc(i, 3), lw=1.2, label=f"exact L={L}")
    for algo, mk in (("metropolis", "o"), ("wolff", "s")):
        rr = [r for r in d["mc_vs_exact"] if r["algo"] == algo]
        for ax, q in zip(axs, ("e", "c", "abs_m", "binder")):
            ax.errorbar([r["T"] for r in rr], [r[q] for r in rr], [r[q + "_err"] for r in rr], fmt=mk, ms=3.5,
                        mfc="none", color="k" if algo == "metropolis" else "C3", label=f"MC L=4 {algo}")
    for ax, lab in zip(axs, ("energy per spin", "specific heat", "<|m|>", "Binder U")):
        ax.set_xlabel("T")
        ax.set_title(lab, fontsize=9)
        ax.axvline(TC, color="0.8", lw=0.7, zorder=0)
    axs[0].legend(fontsize=7)
    _save(fig, out, "exact_comparison", "Do both samplers reproduce exact enumeration of the 4x4 lattice within "
          "their error bars, and how strongly do tiny lattices round off the transition?")


def detailed_balance(d: dict, out: Path, probs: dict) -> None:
    fig, axs = plt.subplots(1, len(d["detailed_balance"]), figsize=(11, 2.7))
    for ax, h in zip(axs, d["detailed_balance"]):
        p, f = probs[(h["T"], h["h"], h["algo"])]
        ax.loglog(p, np.maximum(f, 1e-8), ".", ms=2, color="k")
        lim = [p[p > 0].min(), p.max()]
        ax.plot(lim, lim, color="C3", lw=0.8)
        ax.set_title(f"{h['algo']}, T={h['T']}, h={h['h']}\np = {h['p_value']:.2f}", fontsize=8)
        ax.set_xlabel("Boltzmann probability")
    axs[0].set_ylabel("visited frequency")
    _save(fig, out, "detailed_balance", "Are the 512 states of a 3x3 lattice visited with their Boltzmann "
          "probabilities, including in a field and with cluster updates?")


def onsager(d: dict, out: Path) -> None:
    fig, axs = plt.subplots(1, 2, figsize=(8, 2.8))
    T = np.linspace(1.2, 4.2, 400)
    axs[0].plot(T, [exact.onsager_energy(t) for t in T], color="C0", lw=1, label="Onsager (L = inf)")
    axs[1].plot(T, [exact.yang_magnetization(t) for t in T], color="C0", lw=1, label="Yang (L = inf)")
    rr = d["rows"]
    axs[0].errorbar([r["T"] for r in rr], [r["e"] for r in rr], [r["e_err"] for r in rr], fmt="o", ms=3.5, mfc="none",
                    color="k", label=f"Wolff L={d['L']}")
    axs[1].errorbar([r["T"] for r in rr], [r["abs_m"] for r in rr], [r["abs_m_err"] for r in rr], fmt="o", ms=3.5,
                    mfc="none", color="k", label=f"Wolff L={d['L']}")
    for ax, lab in zip(axs, ("energy per spin", "<|m|>")):
        ax.set_xlabel("T")
        ax.set_ylabel(lab)
        ax.axvline(TC, color="0.8", lw=0.7, zorder=0)
    axs[1].legend(fontsize=7)
    _save(fig, out, "onsager", "How close is a 64x64 lattice to the exact infinite-lattice energy and "
          "spontaneous magnetization, and where does the finite size show?")


def autocorrelation(d: dict, out: Path) -> None:
    fig, axs = plt.subplots(1, 3, figsize=(11, 2.8))
    for algo, c in d["acf"].items():
        rho = np.array(c)
        cut = int(np.argmax(rho < 0.02)) or len(rho)  # stop where the estimate reaches its noise floor
        axs[0].semilogy(np.arange(cut), rho[:cut], lw=1, label=algo)
    axs[0].set_xlabel("lag (sweeps)")
    axs[0].set_ylabel("autocorrelation of |m|")
    axs[0].set_title("L = 32, T = T_c", fontsize=9)
    axs[0].legend(fontsize=7)
    for algo, mk in (("metropolis", "o"), ("wolff", "s")):
        rr = [r for r in d["rows"] if r["algo"] == algo]
        L = np.array([r["L"] for r in rr])
        tau = np.array([r["tau_abs_m"] for r in rr])
        f = d["fits"][f"{algo}_abs_m"]
        axs[1].errorbar(L, tau, [r["tau_abs_m_err"] for r in rr], fmt=mk, ms=4, mfc="none",
                        label=f"{algo}: z = {f['z']:.2f} +- {f['z_err']:.2f}")
        Lf = np.array(f["L"], float)
        i0 = list(L).index(f["L"][0])
        axs[1].plot(Lf, tau[i0] * (Lf / Lf[0]) ** f["z"], lw=0.8, color="0.4")
    axs[1].set_xscale("log")
    axs[1].set_yscale("log")
    axs[1].set_xlabel("L")
    axs[1].set_ylabel("tau_int(|m|) (sweeps)")
    axs[1].legend(fontsize=7, loc="upper left")
    b = d["blocking"]
    bs, err = zip(*b["curve"])
    axs[2].semilogx(bs, err, "o-", ms=3, color="k", lw=0.8)
    axs[2].axhline(b["tau_error"], color="C3", lw=0.8, ls="--", label="naive x sqrt(2 tau_int)")
    axs[2].set_xlabel("block length (sweeps)")
    axs[2].set_ylabel("error of <|m|>")
    axs[2].set_title("blocking, Metropolis L = 32", fontsize=9)
    axs[2].legend(fontsize=7)
    _save(fig, out, "autocorrelation", "How do the autocorrelation times of local and cluster updates grow "
          "with L at T_c, and does blocking give the same error as the integrated autocorrelation time?")


def fss_observables(d: dict, out: Path) -> None:
    fig, axs = plt.subplots(1, 4, figsize=(12, 2.8))
    Ls = sorted(d["grid"], key=int)
    for i, L in enumerate(Ls):
        g = d["grid"][L]
        T = [r["T"] for r in g]
        for ax, q in zip(axs, ("binder", "chi_conn", "c", "abs_m")):
            ax.errorbar(T, [r[q] for r in g], [r[q + "_err"] for r in g], fmt="o-", ms=2.5, lw=0.8, color=_lc(i, len(Ls)),
                        label=f"L={L}")
    for ax, lab in zip(axs, ("Binder U", "chi' = beta N (<m^2> - <|m|>^2)", "specific heat", "<|m|>")):
        ax.axvline(TC, color="0.7", lw=0.7, ls="--", zorder=0)
        ax.set_xlabel("T")
        ax.set_title(lab, fontsize=9)
    axs[1].set_yscale("log")
    axs[0].legend(fontsize=7)
    _save(fig, out, "fss_observables", "How do the Binder cumulant, susceptibility, specific heat and "
          "magnetization sharpen with system size near T_c (dashed line: exact T_c)?")


def binder_crossing(d: dict, out: Path) -> None:
    fig, axs = plt.subplots(1, 2, figsize=(8.5, 2.9))
    scan = np.array(d["scan"])
    Ls = sorted(d["binder_scan"], key=int)
    for i, L in enumerate(Ls):
        axs[0].plot(scan, d["binder_scan"][L], color=_lc(i, len(Ls)), lw=1, label=f"L={L} (reweighted)")
    axs[0].axvline(TC, color="0.5", lw=0.7, ls="--")
    axs[0].set_xlim(TC - 0.03, TC + 0.03)
    axs[0].set_ylim(0.5, 0.67)
    axs[0].set_xlabel("T")
    axs[0].set_ylabel("U")
    axs[0].legend(fontsize=7)
    c = d["crossings"]
    axs[1].errorbar([1 / x["L"] for x in c], [x["T_cross"] for x in c], [x["T_cross_err"] for x in c], fmt="o",
                    ms=4, mfc="none", color="k")
    axs[1].axhline(TC, color="C3", lw=0.8, label="2/ln(1+sqrt 2)")
    axs[1].set_xlabel("1/L  (crossing of L and 2L)")
    axs[1].set_ylabel("T_cross")
    axs[1].legend(fontsize=7)
    _save(fig, out, "binder_crossing", "Where do Binder cumulants of successive sizes cross, and do the crossings "
          "approach the exact critical temperature as L grows?")


def scaling_at_tc(d: dict, out: Path) -> None:
    fig, axs = plt.subplots(1, 4, figsize=(12, 2.8))
    at = d["at_tc"]
    L = np.array([r["L"] for r in at], float)
    e = d["exponents"]["16"]
    for ax, q, slope, lab in ((axs[0], "chi", e["gamma_over_nu"], "gamma/nu"),
                              (axs[1], "abs_m", -e["beta_over_nu"], "-beta/nu"),
                              (axs[2], "binder_slope", e["one_over_nu"], "1/nu")):
        y = np.array([r[q] for r in at])
        ax.errorbar(L, y, [r[q + "_err"] for r in at], fmt="o", ms=4, mfc="none", color="k")
        sel = L >= 16
        a = np.exp(np.mean(np.log(y[sel]) - slope * np.log(L[sel])))
        ax.plot(L, a * L**slope, color="C3", lw=0.8, label=f"fit L>=16: {lab} = {slope:.3f}")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("L")
        ax.legend(fontsize=7)
    axs[0].set_ylabel("chi = beta N <m^2> at T_c")
    axs[1].set_ylabel("<|m|> at T_c")
    axs[2].set_ylabel("-dU/dT at T_c")
    y = np.array([r["c"] for r in at])
    axs[3].errorbar(np.log(L), y, [r["c_err"] for r in at], fmt="o", ms=4, mfc="none", color="k")
    k8 = 8 / math.pi * exact.KC**2
    sel = L >= 16
    axs[3].plot(np.log(L), np.mean(y[sel] - k8 * np.log(L[sel])) + k8 * np.log(L), color="C0", lw=0.8,
                label=f"slope (8/pi)K_c^2 = {k8:.3f}")
    axs[3].set_xlabel("ln L")
    axs[3].set_ylabel("C at T_c")
    axs[3].legend(fontsize=7)
    _save(fig, out, "scaling_at_tc", "Do the susceptibility, magnetization and Binder slope at T_c follow power laws "
          "in L, and does the specific heat grow logarithmically (alpha = 0)?")


def collapse(d: dict, out: Path) -> None:
    e = d["exponents"]["16"]
    nu, gn = 1 / e["one_over_nu"], e["gamma_over_nu"]
    fig, axs = plt.subplots(1, 2, figsize=(8.5, 2.9))
    Ls = sorted(d["grid"], key=int)
    for i, L in enumerate(Ls):
        g = d["grid"][L]
        x = (np.array([r["T"] for r in g]) - TC) / TC * int(L) ** (1 / nu)
        axs[0].plot(x, [r["binder"] for r in g], "o", ms=3, mfc="none", color=_lc(i, len(Ls)), label=f"L={L}")
        axs[1].plot(x, np.array([r["chi_conn"] for r in g]) * int(L) ** (-gn), "o", ms=3, mfc="none",
                    color=_lc(i, len(Ls)))
    for ax in axs:
        ax.set_xlabel("t L^(1/nu),  t = (T - T_c)/T_c")
        ax.set_xlim(-4, 4)
    axs[0].set_ylabel("U")
    axs[1].set_ylabel("chi' L^(-gamma/nu)")
    axs[0].legend(fontsize=7)
    fig.suptitle(f"collapse with the measured exponents nu = {nu:.3f}, gamma/nu = {gn:.3f} and exact T_c", fontsize=8)
    _save(fig, out, "data_collapse", "Do data for all sizes fall on one curve when T and chi are rescaled with "
          "the measured exponents, and where does the collapse fail?")


def rg_flow(d: dict, out: Path) -> None:
    fig, axs = plt.subplots(1, 2, figsize=(8.5, 3.0))
    for i, f in enumerate([f for f in d["flows"] if f["observable"] == "nn"]):
        axs[0].plot(f["T"], f["T_prime"], "o-", ms=2.5, lw=0.8, color=_lc(i, 5),
                    label=f"L={f['L_big']} (n={f['level_big']}) vs L={f['L_small']} (n={f['level_small']})")
    lim = [2.15, 2.4]
    axs[0].plot(lim, lim, color="0.5", lw=0.7, ls=":")
    axs[0].axvline(TC, color="C3", lw=0.6, ls="--")
    axs[0].set_xlim(*lim)
    axs[0].set_ylim(*lim)
    axs[0].set_xlabel("T")
    axs[0].set_ylabel("T' (matched temperature)")
    axs[0].legend(fontsize=6)
    for i, (T, traj) in enumerate(sorted(d["trajectories"].items())):
        axs[1].plot(range(len(traj)), traj, "o-", ms=3, color=_lc(i, len(d["trajectories"])), label=f"T = {T}")
    axs[1].set_xlabel("block level n (b = 2)")
    axs[1].set_ylabel("nearest-neighbour correlation")
    axs[1].set_title(f"L = {d['L_max']}", fontsize=9)
    axs[1].legend(fontsize=7)
    _save(fig, out, "rg_flow", "Under majority-rule blocking, which temperatures flow toward order or disorder, "
          "and where is the unstable fixed point of the measured map T -> T'?")


def snapshots(d: dict, out: Path) -> None:
    cfgs = d["configs"]
    keys = sorted(cfgs, key=float)
    tc_key = min(keys, key=lambda k: abs(float(k) - TC))
    fig, axs = plt.subplots(2, 4, figsize=(10, 5.2))
    for ax, k in zip(axs[0, :3], keys):
        ax.imshow(np.array(cfgs[k][0]), cmap="gray", vmin=-1, vmax=1, interpolation="nearest")
        ax.set_title(f"T = {float(k):.3f}" + ("  (T_c)" if k == tc_key else ""), fontsize=9)
    axs[0, 3].axis("off")
    for n, ax in enumerate(axs[1]):
        ax.imshow(np.array(cfgs[tc_key][n]), cmap="gray", vmin=-1, vmax=1, interpolation="nearest")
        ax.set_title(f"T_c, block level {n} ({len(cfgs[tc_key][n])}^2)", fontsize=8)
    for ax in axs.flat:
        ax.set_xticks([])
        ax.set_yticks([])
    _save(fig, out, "snapshots", "What do typical configurations look like below, at and above T_c, and why does "
          "the critical configuration look statistically similar after each blocking step?")


def field(d: dict, out: Path) -> None:
    fig, axs = plt.subplots(1, 2, figsize=(8.5, 2.9))
    Ts = sorted({r["T"] for r in d["rows"]})
    for i, T in enumerate(Ts):
        rr = [r for r in d["rows"] if r["T"] == T]
        axs[0].errorbar([r["h"] for r in rr], [r["m"] for r in rr], [r["m_err"] for r in rr], fmt="o-", ms=2.5, lw=0.8,
                        color=_lc(i, len(Ts)), label=f"T = {T}")
    axs[0].set_xlabel("h")
    axs[0].set_ylabel("<m>")
    axs[0].legend(fontsize=7)
    for i, h in enumerate(d["hysteresis"]):
        axs[1].plot(h["h"], h["m"], "-", lw=0.9, color=_lc(i, len(d["hysteresis"])), label=f"T = {h['T']}")
    axs[1].set_xlabel("h (swept)")
    axs[1].set_ylabel("m")
    axs[1].legend(fontsize=7)
    _save(fig, out, "field", "How does a field destroy the transition's symmetry, and why does the low-temperature "
          "magnetization lag behind a swept field (metastability)?")


def equilibration(d: dict, out: Path) -> None:
    Ts = sorted({r["T"] for r in d["runs"]})
    fig, axs = plt.subplots(1, len(Ts), figsize=(11, 2.7), sharey=False)
    for ax, T in zip(axs, Ts):
        for r in [r for r in d["runs"] if r["T"] == T]:
            t = np.arange(len(r["abs_m_series"])) * r["stride"]
            ax.plot(t, r["abs_m_series"], lw=0.7, color="C3" if r["start"] == "hot" else "C0", alpha=0.8)
        ax.set_title(f"T = {T}, L = {d['L']}  (red: random start, blue: ordered start)", fontsize=8)
        ax.set_xlabel("sweep")
        ax.set_xscale("symlog", linthresh=10)
    axs[0].set_ylabel("|m|")
    _save(fig, out, "equilibration", "How long do Metropolis chains take to forget their initial state, and what "
          "happens when a random start is quenched below T_c?")


def make_all(data: dict, out: Path, probs: dict) -> None:
    out.mkdir(parents=True, exist_ok=True)
    es = data["exact_small"]
    exact_comparison(es, out)
    detailed_balance(es, out, probs)
    onsager(data["onsager"], out)
    autocorrelation(data["autocorrelation"], out)
    fss_observables(data["finite_size_scaling"], out)
    binder_crossing(data["finite_size_scaling"], out)
    scaling_at_tc(data["finite_size_scaling"], out)
    collapse(data["finite_size_scaling"], out)
    rg_flow(data["rg_flow"], out)
    snapshots(data["snapshots"], out)
    field(data["field"], out)
    equilibration(data["equilibration"], out)
    (out / "figure_questions.json").write_text(json.dumps(QUESTIONS, indent=1))
