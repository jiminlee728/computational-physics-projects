"""Figures for Project 03. Every figure answers one stated question (FIGURE_QUESTIONS). G = c = M = 1."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from geodesics import deflection_weak_field  # noqa: E402

plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8,
                     "figure.dpi": 110, "savefig.dpi": 200, "axes.spines.top": False, "axes.spines.right": False,
                     "lines.linewidth": 1.2, "font.family": "DejaVu Sans"})
C = ["#1f4e79", "#c0504d", "#4f8a3c", "#8064a2", "#d08a1d"]

FIGURE_QUESTIONS = {
    "effective_potentials.png": "Where are circular orbits possible, which are stable, and where is the photon sphere?",
    "orbit_stability.png": "Do perturbed circular orbits oscillate or run away, and at the predicted rates?",
    "precessing_orbit.png": "How does a relativistic bound orbit differ from the Newtonian ellipse with the same turning points?",
    "precession.png": "How large is the periapsis advance, and how fast does it approach 6 pi M/p?",
    "deflection.png": "How does the bending angle depend on the impact parameter from weak to strong field?",
    "strong_deflection.png": "How does the bending diverge as b approaches the critical impact parameter?",
    "ray_paths.png": "What do light rays look like near the photon sphere, and which are captured?",
    "lensing_image.png": "What does a point mass do to the image of a background pattern?",
    "infall.png": "What happens to a radially falling particle at r = 2M in different coordinates?",
    "convergence.png": "Are the integrators converging at their design order, and are the invariants conserved?",
}


def _save(fig: Any, out: Path, name: str) -> None:
    fig.tight_layout()
    fig.savefig(out / name)
    plt.close(fig)


def make_all(d: dict[str, Any], out: Path) -> None:
    po, st, pr, de, le, ho, nu = (d[k] for k in ("potentials", "stability", "precession_study", "deflection_study",
                                                   "lensing", "horizon", "numerics"))
    # potentials
    r = np.array(po["r"])
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.3))
    for i, (el, v) in enumerate(po["curves"].items()):
        ax[0].plot(r, v, color=C[i % 5], label=f"L = {float(el):.3f} M")
    ax[0].axvline(6, color="0.6", ls=":", lw=0.8)
    ax[0].text(6.2, 0.86, "ISCO 6M", fontsize=7)
    ax[0].axhline(1, color="0.8", lw=0.6)
    ax[0].set(xlabel="r / M", ylabel="$V(r) = (1 - 2M/r)(1 + L^2/r^2)$", xlim=(2, 30), ylim=(0.8, 1.15),
              title="timelike: $\\dot r^2 + V = E^2$")
    ax[0].legend(frameon=False, fontsize=7)
    ax[1].plot(r, np.array(po["W"]) * 27, color=C[0])
    ax[1].axvline(3, color="0.6", ls=":", lw=0.8)
    ax[1].set(xlabel="r / M", ylabel="$27 M^2 (1 - 2M/r)/r^2$", xlim=(2, 15),
              title="null: maximum at the photon sphere r = 3M ($b_c = 3\\sqrt{3}M$)")
    _save(fig, out, "effective_potentials.png")
    # stability
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.2))
    for i, x in enumerate(st["stable"]):
        lam = np.array(x["lam"])
        rr = np.array(x["r_t"])
        ax[0].plot(lam * x["omega_theory"] / (2 * np.pi), (rr - x["r"]) / x["r"] * 1e4, color=C[i], lw=0.9,
                   label=f"r = {x['r']:g}M: $\\omega_r$ err {x['rel_err']:.1e}")
    ax[0].set(xlabel="proper time / epicyclic period", ylabel="$10^4 (r - r_0)/r_0$", title="stable (r > 6M)")
    ax[0].legend(frameon=False, fontsize=7)
    for i, x in enumerate(st["unstable"]):
        ax[1].semilogy(np.array(x["lam"]) * x["rate_theory"], np.maximum(np.array(x["dev"]) / x["r"], 1e-12), color=C[i],
                       label=f"r = {x['r']:g}M: rate err {x['rel_err']:.1e}")
    xs = np.linspace(0, 12, 50)
    ax[1].semilogy(xs, 1e-7 * np.exp(xs) / 2, "k--", lw=0.7, label="$\\propto e^{\\lambda\\tau}$, predicted $\\lambda$")
    ax[1].set(xlabel="$\\lambda\\tau$", ylabel="$|r - r_0|/r_0$", ylim=(1e-8, 1), title="unstable (3M < r < 6M)")
    ax[1].legend(frameon=False, fontsize=7)
    _save(fig, out, "orbit_stability.png")
    # orbit picture
    pic = pr["picture"]
    fig, ax = plt.subplots(figsize=(4.8, 4.6))
    ax.plot(pic["x"], pic["y"], color=C[0], lw=0.9, label="Schwarzschild, 3 radial periods")
    ax.plot(pic["xn"], pic["yn"], "--", color=C[1], lw=0.9, label="Newtonian ellipse, same $r_p$, $r_a$")
    ax.add_patch(plt.Circle((0, 0), 2, color="k"))
    ax.set(aspect="equal", xlabel="x / M", ylabel="y / M", title=f"$r_p$ = {pic['r_p']:g}M, $r_a$ = {pic['r_a']:g}M")
    ax.legend(frameon=False, fontsize=7, loc="upper right")
    _save(fig, out, "precessing_orbit.png")
    # precession
    rows = pr["rows"]
    p = np.array([x["p"] for x in rows])
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.2))
    ax[0].loglog(p, [x["closed_form"] for x in rows], "o", color=C[0], label="closed form (elliptic K)")
    ax[0].loglog(p, [x["measured"] for x in rows], "+", ms=9, color=C[1], label="integrated orbits")
    pp = np.geomspace(p.min(), p.max(), 100)
    ax[0].loglog(pp, 6 * np.pi / pp, "k--", lw=0.7, label="$6\\pi M/p$")
    ax[0].set(xlabel="semi-latus rectum p / M", ylabel="$\\Delta\\phi$ per radial period [rad]")
    ax[0].legend(frameon=False)
    ax[1].loglog(p, [x["closed_form"] / x["weak_field"] - 1 for x in rows], "o-", color=C[0], label="exact / weak field - 1")
    ax[1].loglog(pp, 4.5 / pp, "k--", lw=0.7, label="$\\approx 4.5 M/p$ (next order)")
    ax[1].set(xlabel="p / M", ylabel="relative correction", title=f"Mercury: {pr['mercury']['arcsec_per_century']:.3f} arcsec/century")
    ax[1].legend(frameon=False)
    _save(fig, out, "precession.png")
    # deflection
    dr = de["rows"]
    b = np.array([x["b"] for x in dr])
    al = np.array([x["alpha"] for x in dr])
    bb = np.geomspace(5.2, 1e4, 300)
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.2))
    ax[0].loglog(b, al, "o", color=C[0], label="exact")
    ax[0].loglog(bb, [deflection_weak_field(x, 1, 1) for x in bb], "k--", lw=0.7, label="4M/b")
    ax[0].loglog(bb, 2 / bb, ":", color=C[1], label="Newtonian 2M/b")
    ax[0].set(xlabel="b / M", ylabel="$\\alpha$ [rad]")
    ax[0].legend(frameon=False)
    ax[1].loglog(b, np.abs(al * b / 4 - 1), "o", color=C[0], label="|$\\alpha b/4M - 1$|")
    ax[1].loglog(b, np.abs(al * b / 4 - 1 - 15 * np.pi / 16 / b), "s", color=C[2], label="after the $(15\\pi/4)M^2/b^2$ term")
    ax[1].loglog(bb, 15 * np.pi / 16 / bb, "k--", lw=0.6)
    ax[1].loglog(bb, 32 / 3 / bb**2, "k:", lw=0.6)
    ax[1].set(xlabel="b / M", ylabel="relative deviation from 4M/b", title="weak-field series")
    ax[1].legend(frameon=False)
    _save(fig, out, "deflection.png")
    # strong deflection
    s = de["strong"]
    x = np.array(s["x"])
    fig, ax = plt.subplots(figsize=(5.5, 3.2))
    ax.semilogx(x, s["alpha"], "o", color=C[0], label="exact")
    xx = np.geomspace(1e-7, 1e-3, 50)
    bbar = np.log(216 * (7 - 4 * np.sqrt(3))) - np.pi
    ax.semilogx(xx, -np.log(xx) + bbar, "k--", lw=0.7, label=f"$-\\ln(b/b_c - 1) {bbar:+.4f}$")
    ax.set(xlabel="$b/b_c - 1$", ylabel="$\\alpha$ [rad]", title=f"fit: slope {s['slope']:.5f}, intercept {s['intercept']:.4f}")
    ax.legend(frameon=False)
    _save(fig, out, "strong_deflection.png")
    # ray paths (recomputed here from the same integrator for display)
    from geodesics import integrate, null_state
    fig, ax = plt.subplots(figsize=(5, 5))
    for i, fac in enumerate((0.95, 0.999, 1.0005, 1.01, 1.2, 2.0, 4.0)):
        y0 = null_state(30.0, fac * 3 * np.sqrt(3), 1.0)

        def stop(_, y, *a):
            return (y[1] - 2.0001) * (y[1] - 31.0)
        stop.terminal = True
        lam, ys, _ = integrate(y0, 1.0, 400, 4001, rtol=1e-10, events=[stop])
        ax.plot(ys[:, 1] * np.cos(ys[:, 2]), ys[:, 1] * np.sin(ys[:, 2]), lw=0.9, color=C[i % 5] if fac > 1 else "0.4",
                label=f"b = {fac:g} $b_c$")
    ax.add_patch(plt.Circle((0, 0), 2, color="k"))
    ax.add_patch(plt.Circle((0, 0), 3, fill=False, ls=":", color="0.5"))
    ax.set(aspect="equal", xlim=(-12, 32), ylim=(-22, 22), xlabel="x / M", ylabel="y / M", title="null geodesics (grey: captured)")
    ax.legend(frameon=False, fontsize=6.5, loc="lower right")
    _save(fig, out, "ray_paths.png")
    # lensing
    img = np.array(le["image"])
    fov = le["fov"] / le["theta_E_weak"]
    fig, ax = plt.subplots(figsize=(4.8, 4.4))
    ax.imshow(img, extent=(-fov, fov, -fov, fov), origin="lower", cmap="inferno", vmin=0, vmax=1)
    ax.add_patch(plt.Circle((0, 0), le["rings"][0]["theta"] / le["theta_E_weak"], fill=False, color="w", ls="--", lw=0.6))
    tp, tm = (t / le["theta_E_weak"] for t in le["images_exact"])
    ax.plot([tp, -tm], [0, 0], "c+", ms=9, mew=1.2, label="exact images of the disk centre")
    ax.legend(frameon=False, fontsize=7, loc="lower right", labelcolor="w")
    ax.set(xlabel="$\\theta_x / \\theta_E$", ylabel="$\\theta_y / \\theta_E$",
           title=f"observer and source at {le['r_o']:g}M from the lens; dashed: Einstein ring")
    _save(fig, out, "lensing_image.png")
    # infall
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.2))
    ax[0].plot(ho["cycloid"]["tau"], ho["cycloid"]["r"], color="0.7", lw=3, label="cycloid (exact)")
    ax[0].plot(ho["ef"]["tau"], ho["ef"]["r"], color=C[0], lw=1, label="EF coordinates (integrated)")
    ax[0].axhline(2, color="k", lw=0.6, ls=":")
    ax[0].set(xlabel="proper time $\\tau$ / M", ylabel="r / M", title=f"fall from rest at r = {ho['r0']:g}M")
    ax[0].legend(frameon=False)
    ax[1].plot(ho["schw"]["r"], ho["schw"]["t"], color=C[1], label="Schwarzschild t (diverges)")
    ax[1].plot(ho["ef"]["r"], ho["ef"]["v"], color=C[0], label="EF v (finite)")
    ax[1].axvline(2, color="k", lw=0.6, ls=":")
    ax[1].set(xlabel="r / M", ylabel="coordinate time / M", xlim=(0, ho["r0"]), ylim=(0, 80))
    ax[1].invert_xaxis()
    ax[1].legend(frameon=False)
    _save(fig, out, "infall.png")
    # convergence
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.2))
    n = np.array(nu["rk4_steps"])
    ax[0].loglog(n, nu["rk4_err"], "o-", color=C[0], label=f"RK4, order {nu['rk4_order']:.2f}")
    ax[0].loglog(n, nu["rk4_err"][0] * (n / n[0]) ** -4.0, "k--", lw=0.6, label="slope -4")
    tol = np.array(nu["tol"])
    ax0b = ax[0].twiny()
    ax0b.loglog(tol[:, 0], tol[:, 1], "s-", color=C[1])
    ax0b.set_xlabel("RK45 rtol (red squares)", color=C[1])
    ax[0].set(xlabel="RK4 steps per radial period", ylabel="error in r, phi after one period")
    ax[0].legend(frameon=False, loc="lower left")
    ax[1].plot(nu["long"]["lam"], nu["long"]["norm_err"], color=C[0], lw=0.6)
    ax[1].set(xlabel="proper time / M", ylabel="$g(u,u) + 1$", title="constraint over 20 radial periods (RK45, rtol $10^{-12}$)")
    _save(fig, out, "convergence.png")
    (out / "figure_questions.json").write_text(json.dumps(FIGURE_QUESTIONS, indent=1))
