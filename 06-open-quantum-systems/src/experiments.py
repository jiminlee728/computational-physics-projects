"""Experiments E1-E9 of Project 06 (hbar = 1, rates in units of a reference rate, times in its inverse).
Basis |0> = ground, |1> = excited; Z = diag(1, -1), so <Z> = +1 in the ground state."""

from __future__ import annotations

import math
import time

import numpy as np

import lindblad as lb
import nonmarkov as nm

try:  # QuTiP is the external comparison only; nothing in the simulator depends on it
    import qutip

    QUTIP_VERSION = qutip.__version__
except ImportError:  # pragma: no cover
    qutip = None
    QUTIP_VERSION = None


def _qutip_mesolve(rho0, H, Ls, rates, times):
    """Same problem through qutip.mesolve (c_ops = sqrt(rate) L), tight tolerances. Returns (n, d, d) or None."""
    if qutip is None:
        return None
    d = rho0.shape[0]
    c_ops = [qutip.Qobj(np.sqrt(g) * L) for g, L in zip(rates, Ls) if g > 0]
    opts = {"atol": 1e-13, "rtol": 1e-11, "nsteps": 100000}
    if int(QUTIP_VERSION.split(".")[0]) >= 5:
        res = qutip.mesolve(qutip.Qobj(H), qutip.Qobj(rho0), times, c_ops=c_ops, options=opts)
    else:  # pragma: no cover  (qutip 4 API)
        res = qutip.mesolve(qutip.Qobj(H), qutip.Qobj(rho0), times, c_ops, [], options=qutip.Options(**opts))
    return np.array([s.full() for s in res.states]).reshape(len(times), d, d)


def _fit_exp_rate(t: np.ndarray, y: np.ndarray) -> float:
    """Decay rate from a least-squares fit of ln y against t (y > 0)."""
    sel = y > 1e-12
    return float(-np.polyfit(t[sel], np.log(y[sel]), 1)[0])


# ---------------------------------------------------------------- E1 amplitude damping, four routes
def amplitude_damping(cfg: dict) -> dict:
    g1 = cfg["gamma1"]
    t = np.linspace(0, cfg["t_max"], cfg["n_t"])
    rho0 = np.array(cfg["rho0"], complex)
    H = -0.5 * cfg["omega"] * lb.SZ
    ex = lb.evolve(rho0, H, [lb.SM], [g1], t)
    pe = rho0[1, 1].real * np.exp(-g1 * t)
    coh = rho0[0, 1] * np.exp(-0.5 * g1 * t + 1j * cfg["omega"] * t)
    kr = np.array([lb.apply_kraus(lb.amplitude_damping_kraus(1 - math.exp(-g1 * tt)), rho0) for tt in t])
    U = np.array([np.diag([np.exp(1j * cfg["omega"] * tt / 2), np.exp(-1j * cfg["omega"] * tt / 2)]) for tt in t])
    kr = np.array([u @ k @ lb.dag(u) for u, k in zip(U, kr)])  # Kraus map is in the rotating frame; add H
    rk = lb.evolve_rk4(rho0, H, [lb.SM], [g1], cfg["t_max"], cfg["rk4_steps"])[:: cfg["rk4_steps"] // (cfg["n_t"] - 1)]
    qt = _qutip_mesolve(rho0, H, [lb.SM], [g1], t)
    T1_fit = 1 / _fit_exp_rate(t, ex[:, 1, 1].real)
    return {"t": t.tolist(), "p_excited": ex[:, 1, 1].real.tolist(), "coherence_abs": np.abs(ex[:, 0, 1]).tolist(),
            "err_population": float(np.max(np.abs(ex[:, 1, 1].real - pe))),
            "err_coherence": float(np.max(np.abs(ex[:, 0, 1] - coh))),
            "err_kraus": float(np.max(np.abs(ex - kr))), "err_rk4": float(np.max(np.abs(ex - rk))),
            "err_qutip": float(np.max(np.abs(ex - qt))) if qt is not None else None,
            "T1_fit": T1_fit, "T1_exact": 1 / g1,
            "purity": [lb.purity(r) for r in ex], "entropy": [lb.entropy(r) for r in ex],
            "trace_err": float(np.max(np.abs(np.trace(ex, axis1=1, axis2=2) - 1)))}


# ---------------------------------------------------------------- E2 dephasing and the T1-T2 relation
def dephasing(cfg: dict) -> dict:
    rows = []
    t = np.linspace(0, cfg["t_max"], cfg["n_t"])
    plus = lb.ket2dm(np.array([1, 1]) / np.sqrt(2))
    H = -0.5 * cfg["detuning"] * lb.SZ
    for g1 in cfg["gamma1"]:
        for gphi in cfg["gamma_phi"]:
            r = lb.evolve(plus, H, [lb.SM, lb.SZ], [g1, gphi], t)
            env = np.abs(r[:, 0, 1])
            # Ramsey signal: <X>(t) = 2 Re rho_01 oscillates at the detuning inside the envelope
            T2_fit = 1 / _fit_exp_rate(t, env)
            T2_pred = 1 / (g1 / 2 + 2 * gphi)
            Tphi = 1 / (2 * gphi) if gphi > 0 else math.inf
            rows.append({"gamma1": g1, "gamma_phi": gphi, "T1": 1 / g1, "T2_fit": T2_fit, "T2_pred": T2_pred,
                         "Tphi": Tphi, "rel_err": abs(T2_fit / T2_pred - 1), "T2_le_2T1": T2_fit <= 2 / g1 * (1 + 1e-9),
                         "ramsey_x": (2 * r[:, 0, 1].real).tolist() if (g1, gphi) == tuple(cfg["show"]) else None})
    return {"t": t.tolist(), "rows": rows}


# ---------------------------------------------------------------- E3 driven, damped Rabi oscillations
def rabi(cfg: dict) -> dict:
    out = []
    t = np.linspace(0, cfg["t_max"], cfg["n_t"])
    g0 = lb.ket2dm(lb.KET0)
    for case in cfg["cases"]:
        Om, De, g1, gp = case["Omega"], case["Delta"], case["gamma1"], case["gamma_phi"]
        H = -0.5 * De * lb.SZ + 0.5 * Om * lb.SX
        Ls, rates = [lb.SM, lb.SZ], [g1, gp]
        r = lb.evolve(g0, H, Ls, rates, t)
        G1, G2 = g1, g1 / 2 + 2 * gp
        sp = Om**2 * G2 / (G1 * (De**2 + G2**2)) if G1 > 0 else math.inf
        pee_ss_analytic = 0.5 * sp / (1 + sp) if math.isfinite(sp) else None
        ss = lb.steady_state(H, Ls, rates) if g1 > 0 else None
        ev = np.linalg.eigvals(lb.liouvillian(H, Ls, rates))
        row = {**case, "p_excited": r[:, 1, 1].real.tolist(), "bloch": [lb.bloch(x).tolist() for x in r[:: max(1, len(t) // 400)]],
               "purity": [lb.purity(x) for x in r], "pee_ss_analytic": pee_ss_analytic,
               "pee_ss_numeric": float(ss[1, 1].real) if ss is not None else None,
               "pee_long_time": float(r[-1, 1, 1].real)}
        if De == 0:  # exact eigenvalues of the (v, w) Bloch block: -(G1+G2)/2 +- sqrt((G1-G2)^2/4 - Om^2)
            pred = np.array([-(G1 + G2) / 2 + s * np.sqrt(complex((G1 - G2) ** 2 / 4 - Om**2)) for s in (1, -1)] + [-G2, 0])
            row["eig_err"] = float(max(np.min(np.abs(ev - p_)) for p_ in pred))
            row["torrey_rate"], row["torrey_freq"] = (G1 + G2) / 2, float(np.sqrt(complex(Om**2 - (G1 - G2) ** 2 / 4)).real)
        if g1 == 0 and gp == 0:  # closed system: Rabi formula
            W = math.hypot(Om, De)
            row["rabi_formula_err"] = float(np.max(np.abs(r[:, 1, 1].real - (Om / W) ** 2 * np.sin(W * t / 2) ** 2)))
            row["purity_drift"] = float(np.max(np.abs(np.array(row["purity"]) - 1)))
        qt = _qutip_mesolve(g0, H, Ls, rates, t)
        row["err_qutip"] = float(np.max(np.abs(r - qt))) if qt is not None else None
        out.append(row)
    return {"t": t.tolist(), "cases": out}


# ---------------------------------------------------------------- E4 two-qubit entanglement dynamics
def two_qubit(cfg: dict) -> dict:
    t = np.linspace(0, cfg["t_max"], cfg["n_t"])
    sm1, sm2 = lb.on(lb.SM, 0), lb.on(lb.SM, 1)
    z1, z2 = lb.on(lb.SZ, 0), lb.on(lb.SZ, 1)
    H0 = np.zeros((4, 4), complex)
    phi_plus = lb.ket2dm(np.array([1, 0, 0, 1]) / np.sqrt(2))
    res = {"t": t.tolist()}
    g, gp = cfg["gamma1"], cfg["gamma_phi"]
    # local dephasing on Phi+: coherence rho_{00,11} decays as e^{-4 gp t}, C = e^{-4 gp t}
    r = lb.evolve(phi_plus, H0, [z1, z2], [gp, gp], t)
    C = np.array([lb.concurrence(x) for x in r])
    res["dephasing"] = {"C": C.tolist(), "err": float(np.max(np.abs(C - np.exp(-4 * gp * t))))}
    # local amplitude damping on a|00> + b|11>: C = 2 (1-p) |b| max(0, |a| - |b| p), p = 1 - e^{-g t}
    states = {}
    for a2 in cfg["alpha_sq"]:
        a, b = math.sqrt(a2), math.sqrt(1 - a2)
        rho0 = lb.ket2dm(np.array([a, 0, 0, b]))
        r = lb.evolve(rho0, H0, [sm1, sm2], [g, g], t)
        p = 1 - np.exp(-g * t)
        Ca = 2 * (1 - p) * b * np.maximum(0, a - b * p)
        Cn = np.array([lb.concurrence(x) for x in r])
        t_esd = -math.log(1 - a / b) / g if b > a else None
        first_zero = float(t[np.argmax(Cn < 1e-12)]) if np.any(Cn < 1e-12) else None
        rA = [lb.partial_trace(x, (2, 2), 0) for x in r]
        rB = [lb.partial_trace(x, (2, 2), 1) for x in r]
        mi = [lb.entropy(x) + lb.entropy(y) - lb.entropy(z) for x, y, z in zip(rA, rB, r)]
        states[f"{a2:.3f}"] = {"C": Cn.tolist(), "C_analytic": Ca.tolist(), "err": float(np.max(np.abs(Cn - Ca))),
                               "t_esd_analytic": t_esd, "t_first_zero_numeric": first_zero,
                               "mutual_information": mi, "purity_A": [lb.purity(x) for x in rA],
                               "entropy_A": [lb.entropy(x) for x in rA]}
    res["amplitude_damping"] = states
    # partial trace checks on the initial Bell state
    rA = lb.partial_trace(phi_plus, (2, 2), 0)
    res["bell_reduced_entropy"] = lb.entropy(rA)
    res["bell_reduced_err"] = float(np.max(np.abs(rA - np.eye(2) / 2)))
    prod = np.kron(lb.ket2dm(np.array([0.6, 0.8j])), np.diag([0.3, 0.7]).astype(complex))
    res["product_partial_trace_err"] = float(max(np.max(np.abs(lb.partial_trace(prod, (2, 2), 0) - lb.ket2dm(np.array([0.6, 0.8j])))),
                                                 np.max(np.abs(lb.partial_trace(prod, (2, 2), 1) - np.diag([0.3, 0.7])))))
    # QuTiP on the ESD case
    a2 = cfg["alpha_sq"][0]
    rho0 = lb.ket2dm(np.array([math.sqrt(a2), 0, 0, math.sqrt(1 - a2)]))
    qt = _qutip_mesolve(rho0, H0, [sm1, sm2], [g, g], t)
    res["err_qutip"] = float(np.max(np.abs(lb.evolve(rho0, H0, [sm1, sm2], [g, g], t) - qt))) if qt is not None else None
    return res


# ---------------------------------------------------------------- E5 channel-level complete positivity
def channels(cfg: dict) -> dict:
    gens = {"amplitude_damping": ([lb.SM], [1.0]), "dephasing": ([lb.SZ], [1.0]),
            "depolarizing": ([lb.SX, lb.SY, lb.SZ], [1 / 3] * 3), "thermal": ([lb.SM, lb.dag(lb.SM)], [1.0, 0.4]),
            "invalid_negative_rate": ([lb.SM], [-0.3])}
    H = -0.5 * cfg["omega"] * lb.SZ + 0.5 * cfg["drive"] * lb.SX
    rows = []
    for name, (Ls, rates) in gens.items():
        S = lb.liouvillian(H, Ls, rates)
        for t in cfg["times"]:
            E = lb.channel_from_liouvillian(S, t)
            dg = lb.channel_diagnostics(E, 2)
            row = {"generator": name, "t": t, "choi_min_eig": dg["choi_min_eig"],
                   "trace_preservation_error": dg["trace_preservation_error"]}
            if dg["choi_min_eig"] > -1e-12:
                Ks = lb.kraus_from_choi(lb.choi(E, 2), 2)
                rho = lb.ket2dm(np.array([0.6, 0.8]))
                row["kraus_count"] = len(Ks)
                row["kraus_reproduction_err"] = float(np.max(np.abs(lb.apply_kraus(Ks, rho) - lb.unvec(E @ lb.vec(rho), 2))))
                row["kraus_completeness_err"] = float(np.max(np.abs(sum(lb.dag(K) @ K for K in Ks) - lb.I2)))
            else:
                # the map is not CP: show a state it sends outside the state space (no clipping anywhere)
                rho = lb.ket2dm(lb.KET1)
                out = lb.unvec(E @ lb.vec(rho), 2)
                row["image_min_eig"] = float(lb.eigvals(out).min())
            rows.append(row)
    return {"rows": rows}


# ---------------------------------------------------------------- E6 non-Markovian extension
def non_markovian(cfg: dict) -> dict:
    out = []
    rho0 = np.array(cfg["rho0"], complex)
    for g0, lam in cfg["regimes"]:
        t = np.linspace(0, cfg["t_max"], cfg["n_t"])
        ex = nm.exact_map(rho0, t, g0, lam)
        pm = nm.pseudomode(rho0, t, g0, lam)
        pm3 = nm.pseudomode(rho0, t, g0, lam, n_mode=3)
        rates = nm.rate(t[1:], g0, lam)
        blp = nm.blp_measure(t, g0, lam)
        full = min(lb.channel_diagnostics(nm.channel(tt, g0, lam), 2)["choi_min_eig"] for tt in t[1::5])
        inter = []
        for tt in t[2::5]:
            try:
                inter.append(lb.channel_diagnostics(nm.intermediate_map(tt, tt - cfg["divisibility_step"], g0, lam), 2)["choi_min_eig"])
            except np.linalg.LinAlgError:
                pass
        row = {"gamma0": g0, "lambda": lam, "regime": "weak" if g0 < lam / 2 else "strong", "t": t.tolist(),
               "p_excited": ex[:, 1, 1].real.tolist(), "rate": rates.tolist(),
               "markov_p_excited": (rho0[1, 1].real * np.exp(-g0 * t)).tolist(),
               "err_pseudomode": float(np.max(np.abs(ex - pm))), "err_pseudomode_3": float(np.max(np.abs(ex - pm3))),
               "min_rate": float(rates.min()), "negative_rate_fraction": float(np.mean(rates < 0)),
               "blp_N": blp["N"], "trace_distance": blp["D"], "min_choi_full": full, "min_choi_intermediate": min(inter)}
        if g0 < lam / 2:
            r = nm.tcl_rk4(rho0, cfg["t_max"], cfg["tcl_steps"], g0, lam)[:: cfg["tcl_steps"] // (cfg["n_t"] - 1)]
            row["err_tcl"] = float(np.max(np.abs(ex - r)))
        out.append(row)
    return {"rows": out}


# ---------------------------------------------------------------- E7 numerics: RK4 order, generator consistency
def numerics(cfg: dict) -> dict:
    rng = np.random.default_rng(cfg["seed"])
    d = 3
    A = rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))
    H = 0.5 * (A + lb.dag(A))
    Ls = list(rng.standard_normal((2, d, d)) + 1j * rng.standard_normal((2, d, d)))
    rates = [0.4, 0.2]
    a = rng.standard_normal((d, 2)) + 1j * rng.standard_normal((d, 2))
    rho0 = a @ lb.dag(a)
    rho0 /= np.trace(rho0)
    T = cfg["t_end"]
    ref = lb.evolve(rho0, H, Ls, rates, [0, T])[-1]
    errs = []
    for n in cfg["rk4_steps"]:
        t0 = time.time()
        r = lb.evolve_rk4(rho0, H, Ls, rates, T, n)[-1]
        errs.append({"n": n, "dt": T / n, "err": float(np.max(np.abs(r - ref))), "seconds": time.time() - t0})
    orders = [math.log(errs[i]["err"] / errs[i + 1]["err"]) / math.log(errs[i]["dt"] / errs[i + 1]["dt"]) for i in range(len(errs) - 1)]
    # superoperator vs matrix right-hand side on random inputs
    S = lb.liouvillian(H, Ls, rates)
    X = rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))
    gen_err = float(np.max(np.abs(lb.unvec(S @ lb.vec(X), d) - lb.rhs(X, H, Ls, rates))))
    qt = _qutip_mesolve(rho0, H, Ls, rates, np.linspace(0, T, 11))
    qerr = float(np.max(np.abs(lb.evolve(rho0, H, Ls, rates, np.linspace(0, T, 11)) - qt))) if qt is not None else None
    return {"rk4": errs, "rk4_orders": orders, "generator_consistency": gen_err, "err_qutip_random_d3": qerr,
            "qutip_version": QUTIP_VERSION}
