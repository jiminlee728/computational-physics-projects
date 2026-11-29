"""Figures for Project 02. Every figure answers one stated question (FIGURE_QUESTIONS)."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8,
                     "figure.dpi": 110, "savefig.dpi": 200, "axes.spines.top": False, "axes.spines.right": False,
                     "lines.linewidth": 1.2, "font.family": "DejaVu Sans"})
C = ["#1f4e79", "#c0504d", "#4f8a3c", "#8064a2", "#d08a1d"]

FIGURE_QUESTIONS = {
    "bands.png": "How do the two bands change with v/w, and where and when does the gap close?",
    "winding_loops.png": "What distinguishes the two gapped phases if their bulk spectra are identical?",
    "phase_diagram.png": "Which region of the (v, w) plane is topological, and do two formulas for nu agree?",
    "zak_conventions.png": "Is the Zak phase a property of the band alone, or does it depend on conventions?",
    "spectrum_flow.png": "How do open and periodic spectra differ as the chain is tuned through the transition?",
    "edge_states.png": "Where do the zero modes live, on which sublattice, and how fast do they decay?",
    "localization_length.png": "Does the edge-state decay length follow 1/ln(w/v) up to the critical point?",
    "edge_splitting.png": "How does a finite chain lift the edge-mode degeneracy, and how large is the splitting?",
    "disorder_spectra.png": "Which kind of disorder moves the edge modes away from zero energy?",
    "disorder_winding.png": "Does strong chiral disorder destroy the topological phase, or is the loss a finite-size effect?",
}


def _save(fig: Any, out: Path, name: str) -> None:
    fig.tight_layout()
    fig.savefig(out / name)
    plt.close(fig)


def make_all(d: dict[str, Any], out: Path) -> None:
    b, wd, z, sp, ed, spl, dis = (d[k] for k in ("bands_and_gap", "winding", "zak", "spectra", "edge_states",
                                                   "splitting", "disorder"))
    # bands
    fig, ax = plt.subplots(1, 2, figsize=(8, 3))
    k = np.array(b["k"])
    for i, (r, e) in enumerate(b["curves"].items()):
        e = np.array(e)
        ax[0].plot(k, e[:, 0], color=C[i % 5], label=f"v/w = {r}")
        ax[0].plot(k, e[:, 1], color=C[i % 5])
    ax[0].set(xlabel="k", ylabel="E / w", title="Bloch bands $E = \\pm|v + w e^{ik}|$", xticks=[-np.pi, 0, np.pi],
              xticklabels=["$-\\pi$", "0", "$\\pi$"])
    ax[0].legend(frameon=False, fontsize=7)
    ax[1].plot(b["v"], b["gap"], color=C[0], label="numerical min over k")
    ax[1].plot(b["v"], 2 * np.abs(np.array(b["v"]) - 1), "k--", lw=0.7, label="$2|v - w|$")
    ax[1].set(xlabel="v / w", ylabel="bulk gap / w", title="Gap closes only at v = w (at k = $\\pi$)")
    ax[1].legend(frameon=False)
    _save(fig, out, "bands.png")
    # winding loops
    fig, ax = plt.subplots(1, 3, figsize=(9, 3), sharex=True, sharey=True)
    for a, (v, (x, y)) in zip(ax, wd["loops"].items(), strict=True):
        a.plot(x, y, color=C[0])
        a.plot([0], [0], "o", color=C[1])
        a.arrow(x[100], y[100], x[105] - x[100], y[105] - y[100], head_width=0.08, color=C[0])
        nu = 1 if float(v) < 1 else (0 if float(v) > 1 else None)
        a.set(title=f"v/w = {v}: " + ("$\\nu$ = %d" % nu if nu is not None else "gapless"), xlabel="$d_x$",
              aspect="equal")
    ax[0].set_ylabel("$d_y$")
    _save(fig, out, "winding_loops.png")
    # phase diagram
    g = np.array(wd["grid"])
    fig, ax = plt.subplots(1, 2, figsize=(8, 3.4))
    for a, key, t in ((ax[0], "phase", "accumulated phase"), (ax[1], "integral", "contour integral")):
        im = a.pcolormesh(g, g, np.array(wd[key]), cmap="cividis", shading="auto", vmin=0, vmax=1)
        a.plot(g, g, "w--", lw=0.8)
        a.set(xlabel="v", ylabel="w", title=f"winding number ({t})", aspect="equal")
    fig.colorbar(im, ax=ax[1], label="$\\nu$")
    _save(fig, out, "phase_diagram.png")
    # zak
    fig, ax = plt.subplots(figsize=(6, 3.2))
    for i, (dd, ys) in enumerate(z["sweep"].items()):
        ax.plot(z["sweep_v"], np.array(ys) / np.pi, "o-", ms=2.5, color=C[i], label=f"B at position d = {dd}")
    ax.axvline(1, color="0.6", lw=0.7)
    ax.set(xlabel="v / w", ylabel="$\\gamma_{Zak} / \\pi$", title="Zak phase: jump of $\\pi$ at v = w in every convention")
    ax.legend(frameon=False)
    _save(fig, out, "zak_conventions.png")
    # spectrum flow
    fig, ax = plt.subplots(1, 2, figsize=(8, 3.2), sharey=True)
    v = np.array(sp["v"])
    for a, key, t in ((ax[0], "obc", "open chain"), (ax[1], "pbc", "periodic chain")):
        e = np.array(sp[key])
        a.plot(v, e, color=C[0], lw=0.4)
        a.set(xlabel="v / w", title=f"{t}, N = {len(e[0]) // 2} cells")
    e = np.array(sp["obc"])
    zm = np.argsort(np.abs(e), axis=1)[:, :2]
    ax[0].plot(v, np.take_along_axis(e, zm, 1), color=C[1], lw=1.4)
    ax[0].set_ylabel("E / w")
    _save(fig, out, "spectrum_flow.png")
    # edge states
    n = ed["n_cells"]
    fig, ax = plt.subplots(1, 2, figsize=(8.5, 3.2))
    for i, (vv, p) in enumerate(ed["profiles"].items()):
        psi = np.array(p["left"])
        ax[0].bar(np.arange(n) + (i - 1) * 0.27, psi[0::2] ** 2, width=0.27, color=C[i], label=f"v/w = {vv} (A sites)")
        ax[1].semilogy(np.arange(n), np.abs(psi[0::2]) ** 2 + 1e-34, "o", ms=3, color=C[i], label=f"v/w = {vv}")
        ax[1].semilogy(np.arange(n), (float(vv) ** 2) ** np.arange(n) * psi[0] ** 2, "-", color=C[i], lw=0.7)
    ax[0].set(xlabel="cell n", ylabel="$|\\psi_{A,n}|^2$", xlim=(-0.6, 12), title="left zero mode (B weight $< 10^{-12}$)")
    ax[0].legend(frameon=False)
    ax[1].set(xlabel="cell n", ylabel="$|\\psi_{A,n}|^2$", ylim=(1e-32, 2), title="markers: numerics; lines: $(v/w)^{2n}$")
    _save(fig, out, "edge_states.png")
    # localization length
    xi = np.array(ed["xi"])
    fig, ax = plt.subplots(figsize=(5.5, 3.2))
    vv = np.linspace(0.05, 0.99, 200)
    ax.loglog(1 - vv, 1 / np.log(1 / vv), "k-", lw=0.8, label="$1/\\ln(w/v)$")
    ax.loglog(1 - xi[:, 0], xi[:, 1], "o", color=C[1], label="fit to eigenvector (N = 800)")
    ax.set(xlabel="distance to transition $1 - v/w$", ylabel="$\\xi$ [cells]", title="Divergence $\\xi \\approx 1/(1 - v/w)$")
    ax.legend(frameon=False)
    _save(fig, out, "localization_length.png")
    # splitting
    fig, ax = plt.subplots(figsize=(5.5, 3.3))
    for i, (vv, rows) in enumerate(spl["rows"].items()):
        r = np.array(rows)
        ax.semilogy(r[:, 0], r[:, 1], "o", ms=3.5, color=C[i], label=f"v/w = {vv}")
        ax.semilogy(r[:, 0], r[:, 2], "-", color=C[i], lw=0.8)
    ax.axhline(2.2e-16, color="0.6", lw=0.6, ls=":")
    ax.set(xlabel="N (cells)", ylabel="|E| of the edge pair", ylim=(1e-17, 2),
           title="Splitting; lines: $(w^2 - v^2)/w\\,(v/w)^N$")
    ax.legend(frameon=False)
    _save(fig, out, "edge_splitting.png")
    # disorder spectra
    fs = dis["figure_spectra"]
    fig, ax = plt.subplots(1, 2, figsize=(8.5, 3.2))
    for i, key in enumerate(("clean", "hopping", "onsite")):
        e = np.sort(fs[key])
        ax[0].plot(np.arange(len(e)), e, "o", ms=2.2, color=C[i], label=key)
    ax[0].set(xlabel="eigenvalue index", ylabel="E / w", title=f"one realization, W = {dis['figure_strength']}",
              xlim=(len(e) / 2 - 12, len(e) / 2 + 12), ylim=(-1.2, 1.2))
    ax[0].legend(frameon=False)
    W = [r["W"] for r in dis["hopping"]]
    ax[1].semilogy(W, [max(r["E_min_median"], 1e-17) for r in dis["hopping"]], "o-", color=C[1], label="hopping (chiral)")
    ax[1].semilogy(W, [max(r["E_min_median"], 1e-17) for r in dis["onsite"]], "s-", color=C[2], label="on-site (breaks chiral)")
    ax[1].set(xlabel="disorder strength W", ylabel="median min |E|", title="edge-mode energy, N = 60, 200 realizations")
    ax[1].legend(frameon=False)
    _save(fig, out, "disorder_spectra.png")
    # disorder winding
    fig, ax = plt.subplots(1, 2, figsize=(8.5, 3.2))
    ax[0].errorbar(W, [r["nu_mean"] for r in dis["hopping"]], yerr=[r["nu_std"] for r in dis["hopping"]], fmt="o-",
                   ms=3, color=C[0], capsize=2, label="$\\langle\\nu\\rangle \\pm$ std, N = 60")
    ax0b = ax[0].twinx()
    ax0b.plot(W, dis["inv_xi0"], "--", color=C[1], lw=0.9)
    ax0b.set_ylabel("$1/\\xi_0 = \\langle\\ln|w|\\rangle - \\langle\\ln|v|\\rangle$", color=C[1])
    ax0b.spines["right"].set_visible(True)
    ax[0].set(xlabel="W", ylabel="real-space winding", title="hopping disorder")
    ax[0].legend(frameon=False, loc="lower left")
    for i, wv in enumerate(sorted({r["W"] for r in dis["finite_size"]})):
        rr = [r for r in dis["finite_size"] if r["W"] == wv]
        ax[1].semilogx([r["N"] / r["n_star"] for r in rr], [r["nu_mean"] for r in rr], "o-", color=C[i],
                       label=f"W = {wv} ($N^*$ = {rr[0]['n_star']:.0f})")
    ax[1].axvline(10, color="0.6", lw=0.7, ls=":")
    ax[1].set(xlabel="$N / N^*$", ylabel="$\\langle\\nu\\rangle$", ylim=(0, 1.1), title="finite-size crossover (40 realizations)")
    ax[1].legend(frameon=False)
    _save(fig, out, "disorder_winding.png")
    (out / "figure_questions.json").write_text(json.dumps(FIGURE_QUESTIONS, indent=1))
