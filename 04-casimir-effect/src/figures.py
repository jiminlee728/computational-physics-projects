"""Figures for Project 04. Convention: computed values are drawn as markers (or solid lines labelled
'computed'); analytical results are thin dashed grey lines labelled 'analytic'."""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "legend.fontsize": 8, "axes.spines.top": False,
                     "axes.spines.right": False, "figure.dpi": 110, "savefig.dpi": 200, "lines.linewidth": 1.3,
                     "font.family": "DejaVu Serif", "mathtext.fontset": "dejavuserif"})
COL = {"dirichlet": "#1f5f8b", "neumann": "#6a51a3", "mixed": "#b5541c", "periodic": "#2c7a4b",
       "exp": "#1f5f8b", "gauss": "#b5541c", "sharp": "#777777"}
AN = {"color": "0.45", "ls": "--", "lw": 0.9}
QUESTIONS: dict[str, str] = {}


def save(fig: plt.Figure, out: Path, name: str, question: str) -> None:
    fig.tight_layout()
    fig.savefig(out / f"{name}.png")
    fig.savefig(out / f"{name}.svg")
    plt.close(fig)
    QUESTIONS[f"{name}.png"] = question


def make_all(d: dict, out: Path) -> None:
    mo, dv, cu, se, me, pr, em = (d[k] for k in ("modes", "divergence", "cutoff", "separation", "methods",
                                                 "precision", "electromagnetic"))
    # 1. normal modes
    fig, axs = plt.subplots(1, 4, figsize=(9, 2.3), sharey=True)
    x = np.array(mo["x"])
    for ax, bc in zip(axs, ("dirichlet", "neumann", "mixed", "periodic"), strict=True):
        for n, u in enumerate(mo["shapes"][bc]):
            ax.plot(x, np.array(u) + 0 * n, color=plt.cm.viridis(n / 4), label=f"mode {n + 1}")
        ax.axhline(0, color="0.85", lw=0.6)
        ax.set(title=bc, xlabel="$x/a$")
    axs[0].set_ylabel(r"$u_n(x)\,\sqrt{a}$")
    axs[-1].legend(frameon=False, loc="lower left", fontsize=7)
    save(fig, out, "normal_modes", "What do the lowest normal modes look like under each boundary condition?")

    # 2. spectrum and mode density
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(8, 3))
    for s, w in mo["spectra"].items():
        a1.plot(np.arange(1, len(w) + 1), w, "o", ms=3.5, label=f"$a = {float(s):g}$")
    a1.set(xlabel="mode index $n$", ylabel=r"$\omega_n$ (Dirichlet)", title="confinement raises the spectrum")
    a1.legend(frameon=False)
    om = np.array(mo["omega"])
    for bc in ("dirichlet", "mixed", "periodic"):
        a2.step(om, mo["counting"][bc], where="post", color=COL[bc], label=bc)
    a2.plot(om, mo["weyl"], **AN, label=r"continuum $a\omega/\pi$")
    a2.set(xlabel=r"$\omega a$", ylabel=r"$N(\omega)$", xlim=(0, om[-1]), title="mode counting, $a = 1$")
    a2.legend(frameon=False)
    save(fig, out, "mode_density", "How does confinement change the spectrum and the number of modes below a "
         "frequency, compared with the continuum?")

    # 3. divergence and reference subtraction
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(8, 3.1))
    a1.loglog(dv["n"], dv["E_truncated"], "o", ms=3, color=COL["dirichlet"], label="computed $E_N$")
    n = np.array(dv["n"], float)
    a1.loglog(n, np.pi / 4 * n**2, **AN, label=r"$\pi N^2/4a$")
    a1.set(xlabel="modes included $N$", ylabel=r"$E_N\,a$", title=f"no regulator: slope {dv['truncated_slope']:.4f}")
    a1.legend(frameon=False)
    r = dv["regulated"]
    eps = np.array([x["eps"] for x in r])
    a2.loglog(eps, [x["E_modes"] for x in r], "o", ms=3, color=COL["dirichlet"], label=r"mode sum $E(\epsilon)$")
    a2.loglog(eps, [x["E_ref"] for x in r], "s", ms=3, mfc="none", color=COL["mixed"], label=r"continuum $E_{\rm ref}(\epsilon)$")
    a2.loglog(eps, [abs(x["dE"]) for x in r], "^", ms=3.5, color="k", label=r"$|E - E_{\rm ref}|$")
    a2.axhline(np.pi / 24, **AN)
    a2.set(xlabel=r"$\epsilon / a$", ylabel=r"energy $\times\,a$", title="exponential regulator, Dirichlet")
    a2.legend(frameon=False, fontsize=7)
    save(fig, out, "divergence_and_subtraction", "Does the bare zero-point sum have a limit, and what survives "
         "when a regulated continuum with the same regulator is subtracted?")

    # 4. cutoff convergence and number of modes
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(8, 3.1))
    for reg, mk in (("exp", "o"), ("gauss", "s")):
        for bc in ("dirichlet", "mixed", "periodic"):
            rr = [x for x in cu["rows"][reg] if x["bc"] == bc]
            a1.loglog([x["eps"] for x in rr], [x["err"] for x in rr], mk, ms=3, color=COL[bc],
                      mfc=COL[bc] if reg == "exp" else "none", label=f"{reg}, {bc}")
    e = np.logspace(-3, -0.5, 10)
    a1.loglog(e, 0.03 * e**2, **AN, label=r"$\propto\epsilon^2$")
    a1.set(xlabel=r"$\epsilon/a$", ylabel=r"$|\Delta E(\epsilon) - \Delta E_{\rm analytic}|\,a$",
           title="regulator removal")
    a1.legend(frameon=False, fontsize=6, ncol=2)
    t = cu["truncation"]
    a2.loglog([x["n_modes"] for x in t["rows"]], [max(x["err_vs_full"], 1e-30) for x in t["rows"]], "o-", ms=3,
              color=COL["dirichlet"])
    a2.axvline(1 / (np.pi * t["eps"]), **AN)
    a2.text(1.15 / (np.pi * t["eps"]), 1e-3, r"$n = a/\pi\epsilon$", fontsize=7, color="0.4")
    a2.set(xlabel="modes included", ylabel=r"$|\Delta E_{N} - \Delta E|\,a$", title=f"truncation at $\\epsilon/a = {t['eps']:g}$")
    save(fig, out, "cutoff_convergence", "How fast does the regulated energy difference approach its limit as "
         "the cutoff is removed, and how many modes must be summed at fixed cutoff?")

    # 5. sharp cutoff
    fig, ax = plt.subplots(figsize=(5.5, 3))
    s = cu["sharp"]
    ax.plot([x["eps"] for x in s], [x["dE"] for x in s], ".", ms=2.5, color=COL["sharp"], label="sharp cutoff (computed)")
    ex = [x for x in cu["rows"]["exp"] if x["bc"] == "dirichlet"]
    ax.plot([x["eps"] for x in ex], [x["dE"] for x in ex], "o", ms=3, color=COL["exp"], label="exponential (computed)")
    ax.axhline(-np.pi / 24, **AN, label=r"$-\pi/24a$")
    ax.set(xscale="log", xlabel=r"$\epsilon/a = 1/(\Lambda a)$", ylabel=r"$\Delta E\, a$", ylim=(-40, 40),
           title="a sharp cutoff does not converge")
    ax.legend(frameon=False)
    save(fig, out, "sharp_cutoff", "Does the subtraction work with a sharp frequency cutoff, or does the result "
         "depend on where the last mode falls relative to the cutoff?")

    # 6-7. energy and force vs separation
    for key, an, kind, name, ylab, q in (
            ("dE_extrapolated", "dE_analytic", "energy", "casimir_energy_separation", r"$|\Delta E|$",
             "How does the extrapolated Casimir energy scale with the separation a?"),
            ("F_extrapolated", "F_analytic", "force", "casimir_force_separation", r"$|F|$",
             "How does the Casimir force, computed from the mode-by-mode derivative, scale with a, and is it "
             "attractive or repulsive?")):
        fig, ax = plt.subplots(figsize=(5.5, 3.3))
        for bc in ("dirichlet", "mixed", "periodic"):
            rr = [x for x in se["rows"] if x["bc"] == bc]
            aa = np.array([x["a"] for x in rr])
            v = np.array([x[key] for x in rr])
            ax.loglog(aa, np.abs(v), "o", ms=4, color=COL[bc],
                      label=f"{bc} ({'attractive' if v[0] < 0 else 'repulsive'}), computed")
            ax.loglog(aa, np.abs([x[an] for x in rr]), **AN)
        ax.plot([], [], **AN, label="analytic")
        ax.set(xlabel="separation $a$", ylabel=ylab, title="log-log slopes: " + ", ".join(f"{b[:3]} {v[kind]:.5f}" for b, v in se["slopes"].items()))
        ax.legend(frameon=False, fontsize=7)
        save(fig, out, name, q)

    # 8. method comparison
    fig, ax = plt.subplots(figsize=(6.5, 3.2))
    meths = [("exp_at_eps", r"exp, $\epsilon=0.05a$"), ("exp_richardson", "exp, Richardson"),
             ("gauss_richardson", "Gauss, Richardson"), ("exp_euler_maclaurin", "Euler-Maclaurin (exp)"),
             ("zeta", r"zeta $\zeta(-1,\theta)$")]
    for i, row in enumerate(me["rows"]):
        for j, (k, lab) in enumerate(meths):
            dev = max(abs(row[k] / row["analytic"] - 1), 1e-17)
            ax.semilogy(i + 0.13 * (j - 2), dev, "osD^v"[j], ms=5, color=plt.cm.tab10(j), label=lab if i == 0 else None)
    ax.set(xticks=range(len(me["rows"])), xticklabels=[r["bc"] for r in me["rows"]],
           ylabel=r"$|\Delta E / \Delta E_{\rm analytic} - 1|$", title="methods (zeta: analytic continuation)")
    ax.axhline(2.2e-16, color="0.8", lw=0.6)
    ax.legend(frameon=False, fontsize=7, ncol=2)
    save(fig, out, "method_comparison", "Do exponential and Gaussian regulators, Euler-Maclaurin and zeta "
         "continuation give the same finite energy for each boundary condition?")

    # 9. Euler-Maclaurin terms
    fig, ax = plt.subplots(figsize=(5.5, 3))
    ks = sorted({t["k"] for r in me["em_vs_eps"] for t in r["terms"]})
    for k in ks:
        ee = [r["eps"] for r in me["em_vs_eps"]]
        vv = [abs(next((t["value"] for t in r["terms"] if t["k"] == k), 0)) for r in me["em_vs_eps"]]
        ax.loglog(ee, np.maximum(vv, 1e-30), "o-", ms=3, label=f"$B_{{{k}}}$ term")
    ax.set(xlabel=r"$\epsilon/a$", ylabel="|term| $a$", title="Euler-Maclaurin terms, Dirichlet, exponential")
    ax.legend(frameon=False)
    save(fig, out, "euler_maclaurin_terms", "Which Euler-Maclaurin terms survive as the regulator is removed?")

    # 10. cancellation
    fig, ax = plt.subplots(figsize=(5.8, 3.3))
    r = pr["rows"]
    ee = np.array([x["eps"] for x in r])
    ax.loglog(ee, [x["err32"] for x in r], "v", ms=4, color="#b5541c", label="float32")
    ax.loglog(ee, [x["err64"] for x in r], "o", ms=4, color="#1f5f8b", label="float64")
    m = [x for x in r if "err_mp" in x]
    ax.loglog([x["eps"] for x in m], [max(x["err_mp"], 1e-60) for x in m], "s", ms=4, color="#2c7a4b",
              label="mpmath, 40 digits")
    ax.loglog(ee, 1e-40 * np.array([x["E_ref"] for x in r]), color="#2c7a4b", ls=":", lw=0.8, label=r"$10^{-40} E_{\rm ref}$")
    ax.loglog(ee, 2.0**-53 * np.array([x["E_ref"] for x in r]), **AN, label=r"$2^{-53} E_{\rm ref}$")
    ax.loglog(ee, 2.0**-24 * np.array([x["E_ref"] for x in r]), color="0.65", ls=":", lw=0.9, label=r"$2^{-24} E_{\rm ref}$")
    ax.set(xlabel=r"$\epsilon/a$", ylabel=r"error in $\Delta E$ (vs 60-digit identity)", title="cancellation error")
    ax.legend(frameon=False, fontsize=7)
    save(fig, out, "cancellation", "How large is the round-off error from subtracting two numbers of size "
         "1/eps^2, and does extended precision remove it?")

    # 11. EM convergence
    fig, ax = plt.subplots(figsize=(5.5, 3.2))
    rr = em["rows"]
    ax.loglog([x["eps"] for x in rr], [x["errP"] for x in rr], "o", ms=4, color="#1f5f8b", label="pressure, mpmath")
    ax.loglog([x["eps"] for x in rr], [x["errP_float64"] for x in rr], "x", ms=4, color="#b5541c", label="pressure, float64")
    ax.loglog([x["eps"] for x in rr], [x["errE"] for x in rr], "s", ms=3.5, mfc="none", color="#2c7a4b", label="energy, mpmath")
    ax.set(xlabel=r"$\epsilon/a$", ylabel="|computed - analytic| (units of $a$)",
           title=f"EM plates: observed order {em['order_P']:.3f}")
    ax.legend(frameon=False)
    save(fig, out, "em_convergence", "How does the regulated electromagnetic energy and pressure between ideal "
         "plates converge, and where does float64 fail?")

    # 12. EM pressure in SI
    fig, ax = plt.subplots(figsize=(5.5, 3.3))
    si = em["si"]
    am = np.array([x["a_m"] for x in si])
    ax.loglog(am * 1e9, [-x["P_Pa"] for x in si], "o", ms=4, color="#1f5f8b", label="computed (Richardson)")
    ax.loglog(am * 1e9, [-x["P_analytic_Pa"] for x in si], **AN, label=r"$\pi^2\hbar c/240a^4$")
    ax.set(xlabel="plate separation $a$ (nm)", ylabel="attractive pressure $|P|$ (Pa)",
           title=f"ideal plates, T = 0: slope {em['si_slope']:.6f}")
    ax.legend(frameon=False)
    save(fig, out, "em_pressure_si", "What pressure do ideal parallel plates feel between 10 nm and 10 um?")

    (out / "figure_questions.json").write_text(json.dumps(QUESTIONS, indent=1))
    _ = math
