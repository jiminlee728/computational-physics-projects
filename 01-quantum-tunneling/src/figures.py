"""Figures for Project 01. Every figure answers one stated question (see FIGURE_QUESTIONS)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from stationary import transmission_rect  # noqa: E402

plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8,
                     "figure.dpi": 110, "savefig.dpi": 200, "axes.spines.top": False, "axes.spines.right": False,
                     "lines.linewidth": 1.2, "font.family": "DejaVu Sans"})
C = ["#1f4e79", "#c0504d", "#4f8a3c", "#8064a2", "#d08a1d"]
XL, TL, EL = "x  [$l_0$]", "t  [$m l_0^2/\\hbar$]", "E  [$\\hbar^2/m l_0^2$]"

FIGURE_QUESTIONS = {
    "free_propagation.png": "Do the two solvers reproduce the exact spreading of a free Gaussian packet?",
    "wavefunction_components.png": "What do Re psi, Im psi, |psi| and the phase look like while the packet is "
                                   "split by the barrier?",
    "single_barrier_carpet.png": "How does probability density flow through and away from a single barrier?",
    "momentum_space.png": "How does scattering redistribute the momentum distribution?",
    "transmission_single.png": "How does finite-bandwidth packet transmission differ from the monochromatic T(E)?",
    "packet_vs_average.png": "Does the measured packet transmission equal the bandwidth-averaged T(E), and do the "
                             "flux and region measures agree?",
    "double_barrier_T.png": "Where are the resonances of the double barrier, and how sharp are they?",
    "resonance_heatmap.png": "How do resonance energies move with the well width?",
    "bandwidth_resonance.png": "When does wavepacket transmission approach the monochromatic value at resonance?",
    "resonance_scan.png": "How does the packet transmission line shape around a resonance depend on bandwidth?",
    "resonance_decay.png": "Does the probability trapped between the barriers decay at the rate Gamma/hbar set by "
                           "the resonance width?",
    "convergence.png": "Do both solvers converge at their theoretical orders, and how does a sharp barrier limit "
                       "spectral accuracy?",
    "solver_comparison.png": "Do two independent discretizations give the same density and transmission?",
    "boundary_wraparound.png": "What does a periodic grid do to outgoing waves without absorption?",
}


def save(fig: Any, out: Path, name: str) -> None:
    fig.tight_layout()
    fig.savefig(out / name)
    plt.close(fig)


def free_propagation(r: dict[str, Any], out: Path) -> None:
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.2))
    x = r["x"]
    win = (x > -100) & (x < 80)
    for i, (t, s) in enumerate(r["snapshots"].items()):
        ax[0].plot(x[win], np.abs(s["exact"][win]) ** 2, color=C[i], lw=2.4, alpha=0.35,
                   label=f"exact, t={t[1:]}")
        ax[0].plot(x[win], np.abs(s["split"][win]) ** 2, color=C[i], ls="-", lw=0.9)
        ax[0].plot(x[win], np.abs(s["cn"][win]) ** 2, color=C[i], ls=":", lw=1.2)
    ax[0].set(xlabel=XL, ylabel="$|\\psi|^2$", title="Free packet: exact (wide), split-operator (solid), CN (dotted)")
    ax[0].legend(frameon=False)
    tab = r["table"]
    ax[1].semilogy(tab[1:, 0], tab[1:, 1], "o-", color=C[0], label="split-operator (spectral)")
    ax[1].semilogy(tab[1:, 0], tab[1:, 2], "s-", color=C[1], label="Crank-Nicolson (FD)")
    ax[1].set(xlabel=TL, ylabel="$\\|\\psi - \\psi_{exact}\\|_2$", title="Error against the exact solution")
    ax[1].legend(frameon=False)
    save(fig, out, "free_propagation.png")


def components(r: dict[str, Any], b: dict[str, Any], out: Path) -> None:
    x, v = r["x"], r["v"]
    t = list(r["snapshots"])[2]
    psi = r["snapshots"][t]
    win = (x > -40) & (x < 40)
    fig, ax = plt.subplots(2, 1, figsize=(8, 4.6), sharex=True)
    ax[0].plot(x[win], psi.real[win], color=C[0], label="Re $\\psi$")
    ax[0].plot(x[win], psi.imag[win], color=C[1], lw=0.9, label="Im $\\psi$")
    ax[0].plot(x[win], np.abs(psi[win]), color="k", lw=1.0, label="$|\\psi|$")
    ax[0].fill_between(x[win], 0, v[win] / b["height"] * np.abs(psi[win]).max(), color="0.85", label="barrier (scaled)")
    ax[0].set(ylabel="amplitude", title=f"Wavefunction at t = {t} (k0 = 1.3, E0 = 0.845 < V0 = {b['height']})")
    ax[0].legend(frameon=False, ncol=4)
    phase = np.angle(psi[win])
    ax[1].plot(x[win], phase, ".", ms=1.2, color=C[3])
    ax[1].set(xlabel=XL, ylabel="arg $\\psi$  [rad]",
              title="Phase: winding at ~k0 in the incident/transmitted waves, standing-wave structure on the left")
    save(fig, out, "wavefunction_components.png")


def carpet(rx: np.ndarray, rt: np.ndarray, data: np.ndarray, out: Path, name: str, title: str,
           lines: list[float] | None = None) -> None:
    fig, ax = plt.subplots(figsize=(7.5, 3.6))
    im = ax.pcolormesh(rx, rt, np.log10(data + 1e-8), shading="auto", cmap="cividis", vmin=-6)
    for xl in lines or []:
        ax.axvline(xl, color="w", lw=0.6, ls="--")
    ax.set(xlabel=XL, ylabel=TL, title=title)
    fig.colorbar(im, ax=ax, label="$\\log_{10}|\\psi|^2$")
    save(fig, out, name)


def momentum(r: dict[str, Any], out: Path) -> None:
    fig, ax = plt.subplots(figsize=(6.5, 3.2))
    for i, (t, (k, pk)) in enumerate(r["momentum"].items()):
        m = (k > -2.2) & (k < 2.2)
        ax.plot(k[m], pk[m], color=C[i], label=f"t = {t}")
    ax.set(xlabel="k  [$1/l_0$]", ylabel="$|\\phi(k)|^2$",
           title=f"Momentum density: reflected weight appears at -k (T = {r['T_momentum_final']:.4f} for k > 0)")
    ax.legend(frameon=False)
    save(fig, out, "momentum_space.png")


def transmission_single(sw: dict[str, Any], b: dict[str, Any], out: Path) -> None:
    fig, ax = plt.subplots(figsize=(7, 3.8))
    e = np.linspace(0.05, 2.3, 800)
    for i, width in enumerate(sw["widths"]):
        runs = [x for x in sw["runs"] if x["width"] == width]
        ax.plot(e, transmission_rect(e, b["height"], width), color=C[i], lw=0.9, label=f"T(E), a = {width}")
        ax.plot([x["E0"] for x in runs], [x["T_avg_continuum"] for x in runs], ls="--", color=C[i], lw=0.8)
        ax.plot([x["E0"] for x in runs], [x["T_flux"] for x in runs], "o", color=C[i], ms=3.5,
                label=f"packet (sigma = 10), a = {width}")
    ax.axvline(b["height"], color="0.5", lw=0.6, ls=":")
    ax.set(xlabel="$E_0 = k_0^2/2$  " + EL[2:], ylabel="transmission",
           title="Monochromatic T(E) (lines), bandwidth average (dashed), measured packets (markers); V0 = 1")
    ax.legend(frameon=False, fontsize=7, ncol=2)
    save(fig, out, "transmission_single.png")


def packet_vs_average(sw: dict[str, Any], out: Path) -> None:
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.2))
    for i, width in enumerate(sw["widths"]):
        runs = [x for x in sw["runs"] if x["width"] == width]
        e0 = [x["E0"] for x in runs]
        ax[0].plot(e0, [x["T_flux"] - x["T_avg_sampled"] for x in runs], "o-", color=C[i], ms=3,
                   label=f"vs sampled-potential average, a = {width}")
        ax[0].plot(e0, [x["T_flux"] - x["T_avg_continuum"] for x in runs], "x:", color=C[i], ms=3)
        ax[1].plot(e0, [abs(x["T_flux"] - x["T_region"]) for x in runs], "o-", color=C[i], ms=3, label=f"a = {width}")
    ax[0].axhline(0, color="0.6", lw=0.6)
    ax[0].set(xlabel="$E_0$", ylabel="$T_{packet} - \\bar T$",
              title="Packet minus bandwidth average (x: continuum barrier)")
    ax[0].legend(frameon=False, fontsize=7)
    ax[1].set_yscale("log")
    ax[1].set(xlabel="$E_0$", ylabel="$|T_{flux} - T_{region}|$", title="Two transmission measures (continuity check)")
    ax[1].legend(frameon=False, fontsize=7)
    save(fig, out, "packet_vs_average.png")


def double_T(d: dict[str, Any], db: dict[str, Any], out: Path) -> None:
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.4), gridspec_kw={"width_ratios": [1.6, 1]})
    ax[0].semilogy(d["energy"], d["T"], color=C[0])
    for r in d["resonances"]:
        ax[0].axvline(r["energy"], color="0.7", lw=0.5, ls=":")
    tgt = d["target"]
    g = tgt["fwhm"]
    lor = (g / 2) ** 2 / ((d["energy"] - tgt["energy"]) ** 2 + (g / 2) ** 2)
    m = np.abs(d["energy"] - tgt["energy"]) < 6 * g
    ax[0].semilogy(d["energy"][m], lor[m], "--", color=C[1], lw=0.9, label="Lorentzian with TMM FWHM")
    ax[0].set(xlabel=EL, ylabel="T(E)", ylim=(1e-8, 2),
              title="Double barrier: resonant transmission (V0 = 2, b = 0.8, w = 6)")
    ax[0].legend(frameon=False)
    x = np.linspace(-8, 8, 2000)
    from wavepacket import double_barrier

    ax[1].plot(x, double_barrier(x, db["height"], db["width"], db["separation"]), color="k")
    for i, r in enumerate(d["resonances"]):
        ax[1].hlines(r["energy"], -db["separation"] / 2, db["separation"] / 2, color=C[i % 5], lw=1.0,
                     label=f"$E_{i + 1}$ = {r['energy']:.4f},  $\\Gamma$ = {r['fwhm']:.2e}")
    ax[1].set(xlabel=XL, ylabel="V(x), E", title="Potential and resonance energies")
    ax[1].legend(frameon=False, fontsize=6.5, loc="upper right")
    save(fig, out, "double_barrier_T.png")


def heatmap(d: dict[str, Any], out: Path) -> None:
    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    im = ax.pcolormesh(d["sep_scan"], d["e_scan"], np.log10(d["heatmap"].T + 1e-12), shading="auto", cmap="cividis",
                       vmin=-6, vmax=0)
    s = d["sep_scan"]
    for n in (1, 2, 3, 4):
        ax.plot(s, (n * np.pi) ** 2 / (2 * s**2), color="w", lw=0.7, ls="--")
    ax.set(xlabel="barrier separation w  [$l_0$]", ylabel=EL, ylim=(d["e_scan"][0], d["e_scan"][-1]),
           title="log10 T(E, w); dashed: infinite-well levels $(n\\pi)^2/2w^2$")
    fig.colorbar(im, ax=ax, label="$\\log_{10} T$")
    save(fig, out, "resonance_heatmap.png")


def bandwidth(d: dict[str, Any], out: Path) -> None:
    fig, ax = plt.subplots(figsize=(6.2, 3.4))
    g = d["gamma_tmm"]
    xs = [r["sigma_E"] / g for r in d["runs"]]
    ax.semilogx(xs, [r["T_flux"] for r in d["runs"]], "o", color=C[0], ms=5, label="measured packet transmission")
    ax.semilogx(xs, [r["T_avg_continuum"] for r in d["runs"]], "-", color=C[1], label="bandwidth average of T(E)")
    ax.axhline(1, color="0.5", ls=":", lw=0.8, label="monochromatic T(E_res) = 1")
    for r, xv in zip(d["runs"], xs, strict=True):
        ax.annotate(f"$\\sigma$={r['sigma']}", (xv, r["T_flux"]), textcoords="offset points", xytext=(4, -10), fontsize=7)
    ax.set(xlabel="$\\sigma_E / \\Gamma$  (energy spread of the packet / resonance width)", ylabel="transmission",
           ylim=(0, 1.05), title=f"Packets centred on the resonance $E_2$ = {d['target']['energy']:.4f}")
    ax.legend(frameon=False, loc="lower left")
    save(fig, out, "bandwidth_resonance.png")


def scan(d: dict[str, Any], out: Path) -> None:
    fig, ax = plt.subplots(figsize=(6.5, 3.4))
    tgt = d["target"]
    m = np.abs(d["energy"] - tgt["energy"]) < 0.09
    ax.plot(d["energy"][m], d["T"][m], color="0.3", lw=0.9, label="T(E)")
    for i, (sg, rows) in enumerate(d["k0_scans"].items()):
        ax.plot(rows[:, 1], rows[:, 2], "o", color=C[i], ms=4, label=f"packet, sigma = {sg}")
        ax.plot(rows[:, 1], rows[:, 4], "-", color=C[i], lw=0.9, alpha=0.7, label=f"bandwidth average, sigma = {sg}")
    ax.set(xlabel="$E_0$  [$\\hbar^2/m l_0^2$]", ylabel="transmission", title="Line shape around $E_2$")
    ax.legend(frameon=False, fontsize=7)
    save(fig, out, "resonance_scan.png")


def decay(d: dict[str, Any], out: Path) -> None:
    run = next(r for r in d["runs"] if r["sigma"] == d["lifetime_run_sigma"])
    fig, ax = plt.subplots(figsize=(6.2, 3.3))
    ax.semilogy(run["times"], run["p_well"], color=C[0], label="P(between barriers)")
    t0, t1 = d["lifetime_fit_window"]
    tt = np.linspace(t0, t1, 50)
    ax.semilogy(tt, np.exp(d["fit_intercept"] - d["gamma_fit"] * tt), "--", color=C[1],
                label=f"fit: rate = {d['gamma_fit']:.4e}")
    ax.semilogy(tt, np.exp(d["fit_intercept"] - d["gamma_fit"] * t0 - d["gamma_tmm"] * (tt - t0)), ":", color="k",
                label=f"$\\Gamma/\\hbar$ from T(E) FWHM = {d['gamma_tmm']:.4e}")
    ax.set(xlabel=TL, ylabel="probability", ylim=(1e-7, 1),
           title=f"Decay of the quasi-bound state (sigma = {run['sigma']})")
    ax.legend(frameon=False)
    save(fig, out, "resonance_decay.png")


def convergence(cv: dict[str, Any], out: Path) -> None:
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.2))
    dt = np.array(cv["split_dt"]["dt"])
    ax[0].loglog(dt, cv["split_dt"]["err"], "o-", color=C[0], label=f"split, smooth barrier, p = {cv['split_dt']['order']:.2f}")
    ax[0].loglog(dt, cv["split_dt_sharp"]["err"], "^:", color=C[3], label=f"split, sharp barrier, p = {cv['split_dt_sharp']['order']:.2f}")
    ax[0].loglog(dt, cv["cn_dt"]["err"], "s-", color=C[1], label=f"CN, sharp barrier, p = {cv['cn_dt']['order']:.2f}")
    ax[0].loglog(dt, cv["split_dt"]["err"][-1] * (dt / dt[-1]) ** 2, "k:", lw=0.8, label="slope 2")
    ax[0].set(xlabel="dt", ylabel="$\\|\\psi_{dt} - \\psi_{ref}\\|_2$", title="Time step (barrier, t = 30)")
    ax[0].legend(frameon=False, fontsize=7)
    for key, col, lab in (("split_dx_sharp", C[0], "split, sharp barrier"), ("split_dx_smooth", C[2], "split, tanh edges (0.3)")):
        ax[1].loglog(cv[key]["dx"], cv[key]["err"], "o-", color=col, label=lab)
    ax[1].loglog(cv["cn_dx"]["dx"], cv["cn_dx"]["err"], "s-", color=C[1], label=f"CN, free packet, p = {cv['cn_dx']['order']:.2f}")
    dx = np.array(cv["cn_dx"]["dx"])
    ax[1].loglog(dx, cv["cn_dx"]["err"][-1] * (dx / dx[-1]) ** 2, "k:", lw=0.8, label="slope 2")
    ax[1].set(xlabel="dx", ylabel="$L_2$ error", title="Grid spacing (split: same dt on all grids)")
    ax[1].legend(frameon=False, fontsize=6.5)
    tv = cv["T_vs_dt"]
    ax[2].plot([r["dt"] for r in tv], [r["T"] for r in tv], "o-", color=C[0])
    ax[2].set(xlabel="dt", ylabel="packet transmission", title="Transmission vs time step")
    ax[2].ticklabel_format(useOffset=False)
    save(fig, out, "convergence.png")


def solvers(sv: dict[str, Any], out: Path) -> None:
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.2))
    r = sv["runs"][-1]
    m = (r["x"] > -40) & (r["x"] < 30)
    ax[0].plot(r["x"][m], r["rho_split"][m], color=C[0], label="split-operator")
    ax[0].plot(r["x"][m], r["rho_cn"][m], "--", color=C[1], label="Crank-Nicolson")
    ax[0].set(xlabel=XL, ylabel="$|\\psi|^2$", title=f"t = 40, dx = {r['dx']:.3f} (split dt = {r['dt_split']:.2e})")
    ax[0].legend(frameon=False)
    dxs = [x["dx"] for x in sv["runs"]]
    ax[1].loglog(dxs, [x["density_l2"] for x in sv["runs"]], "o-", color=C[0], label="density difference")
    ax[1].loglog(dxs, [abs(x["T_split"] - x["T_cn"]) for x in sv["runs"]], "s-", color=C[1], label="|T_split - T_CN|")
    ax[1].set(xlabel="dx", ylabel="difference", title="Independent solvers converge to each other")
    ax[1].legend(frameon=False)
    save(fig, out, "solver_comparison.png")


def wraparound(bd: dict[str, Any], out: Path) -> None:
    carpet(bd["carpet_x"], bd["carpet_t"], bd["carpet"], out, "boundary_wraparound.png",
           "Periodic grid without absorption: the packet leaves at x = 100 and re-enters at x = -100")
