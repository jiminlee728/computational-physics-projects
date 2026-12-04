"""Builds notebooks/main.ipynb. Run it from the project root, then execute the notebook."""

from pathlib import Path

import nbformat
from nbformat.v4 import new_code_cell as code
from nbformat.v4 import new_markdown_cell as md

cells = [
md("""# Decoherence, dissipation and entanglement dynamics in open quantum systems

Executable study notebook for Project 06. Theory and derivations are in `theory.md` and `derivation.md`; the full
analysis is in `writeup.md`. Every cell runs in seconds. Cells marked **stored** read the full run in
`results/`, the rest compute afresh. Conventions: $\\hbar = 1$, $|0\\rangle$ = ground, $|1\\rangle$ = excited,
$\\sigma_- = |0\\rangle\\langle1|$, $Z = \\mathrm{diag}(1,-1)$, and
$\\dot\\rho = -i[H,\\rho] + \\sum_k\\gamma_k(L_k\\rho L_k^\\dagger - \\frac12\\{L_k^\\dagger L_k,\\rho\\})$.

**Learning objectives.**
1. Build the Lindblad generator as a matrix and propagate density matrices exactly.
2. Derive and verify $T_1$, $T_2$ and the relation $1/T_2 = 1/(2T_1) + 1/T_\\phi$.
3. Understand the steady state of a driven, damped qubit.
4. Compute concurrence, partial traces and entropies, and observe entanglement sudden death.
5. Test complete positivity on the map, and recognise non-Markovian dynamics.

**Prerequisites.** Dirac notation, Pauli matrices, tensor products, matrix exponentials."""),
code("""import json, sys
import numpy as np
import matplotlib.pyplot as plt
sys.path.insert(0, "src")
import lindblad as lb, nonmarkov as nm
plt.rcParams.update({"figure.dpi": 110, "font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
R = lambda name: json.load(open(f"results/experiment_results/{name}.json"))
checks = json.load(open("results/checks.json"))
print(sum(c["passed"] for c in checks), "of", len(checks), "recorded checks passed")"""),

md("""## 1. The generator as a matrix

With column stacking, $\\mathrm{vec}(AXB) = (B^T\\otimes A)\\mathrm{vec}X$ turns the master equation into
$\\dot{\\vec\\rho} = \\mathcal L\\vec\\rho$ (derivation.md, Section 1). The cell checks the identity and the trace preservation of
$\\mathcal L$: the row vector $\\mathrm{vec}(I)^\\dagger$ is a left eigenvector with eigenvalue 0."""),
code("""rng = np.random.default_rng(1)
A, X, B = (rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)) for _ in range(3))
print("vec identity error:", np.abs(lb.vec(A @ X @ B) - np.kron(B.T, A) @ lb.vec(X)).max())
S = lb.liouvillian(-0.5 * lb.SZ + 0.4 * lb.SX, [lb.SM, lb.SZ], [0.3, 0.1])
print("vec(I)^+ L =", np.round(lb.vec(np.eye(2)).conj() @ S, 15))
print("eigenvalues of L:", np.round(np.linalg.eigvals(S), 6))"""),

md("""## 2. Amplitude damping (stored and live)"""),
code("""ad = R("amplitude_damping")
for k in ("err_population", "err_coherence", "err_kraus", "err_rk4", "err_qutip", "trace_err"):
    print(f"{k:16s} {ad[k]:.2e}")
print("fitted T1 =", ad["T1_fit"], " exact", ad["T1_exact"])
t = np.array(ad["t"])
fig, ax = plt.subplots(1, 2, figsize=(8, 2.8))
ax[0].plot(t, ad["p_excited"], label="P_e"); ax[0].plot(t, ad["coherence_abs"], label="|rho_01|")
ax[0].plot(t, np.exp(-t), "k:", lw=1); ax[0].plot(t, 0.5 * np.exp(-t / 2), "k:", lw=1); ax[0].legend(); ax[0].set_xlabel("t")
ax[1].plot(t, ad["purity"], label="purity"); ax[1].plot(t, ad["entropy"], label="entropy (nats)"); ax[1].legend(); ax[1].set_xlabel("t")
plt.tight_layout()"""),
md("""Purity first falls and then rises again: the channel drives every state to the pure ground state. A non-unital
channel can increase purity, which is why purity alone does not measure "how much noise has acted".

**Try:** change the initial state to $|1\\rangle$ and to $|+\\rangle$. Which one has non-monotonic entropy, and why?"""),

md("""## 3. Dephasing and $T_2$ (stored)

$T_2$ is fitted from the decay of $|\\rho_{01}(t)|$, the envelope of a Ramsey signal, and compared with
$1/T_2 = \\gamma_1/2 + 2\\gamma_\\phi$."""),
code("""dp = R("dephasing")
print(" gamma1  gamma_phi    T1      T2 fit     T2 pred   T2 <= 2T1")
for r in dp["rows"]:
    print(f"{r['gamma1']:6.2f} {r['gamma_phi']:9.2f} {r['T1']:7.2f} {r['T2_fit']:10.5f} {r['T2_pred']:10.5f}   {r['T2_le_2T1']}")"""),

md("""## 4. Driven qubit: Rabi oscillations and the steady state (live)"""),
code("""def driven(Om, De, g1, gp, t):
    H = -De / 2 * lb.SZ + Om / 2 * lb.SX
    return lb.evolve(lb.ket2dm(lb.KET0), H, [lb.SM, lb.SZ], [g1, gp], t), H
t = np.linspace(0, 30, 1501)
fig, ax = plt.subplots(figsize=(7, 2.8))
for Om, g1, gp in [(2, 0, 0), (2, 0.2, 0), (2, 0.2, 0.2), (2, 1.0, 0)]:
    r, H = driven(Om, 0, g1, gp, t)
    ax.plot(t, r[:, 1, 1].real, lw=1, label=f"Omega={Om}, g1={g1}, gphi={gp}")
    if g1 > 0:
        G2 = g1 / 2 + 2 * gp; s = Om**2 * G2 / (g1 * G2**2)
        ss = lb.steady_state(H, [lb.SM, lb.SZ], [g1, gp])[1, 1].real
        print(f"g1={g1}, gphi={gp}: steady P_e numeric {ss:.10f}, optical Bloch {0.5 * s / (1 + s):.10f}")
ax.legend(fontsize=7); ax.set_xlabel("t"); ax.set_ylabel("P_e"); plt.tight_layout()"""),
md("""**Try:** increase $\\Omega$ to 20. The steady excited population approaches 1/2 from below and never crosses it.
derivation.md, Section 5, shows why from $s/(2(1+s))$."""),

md("""## 5. Two qubits: concurrence and sudden death (live)"""),
code("""def two_qubit_damping(a2, t, g1=1.0):
    psi = np.sqrt(a2) * np.kron(lb.KET0, lb.KET0) + np.sqrt(1 - a2) * np.kron(lb.KET1, lb.KET1)
    ops = [lb.on(lb.SM, 0, 2), lb.on(lb.SM, 1, 2)]
    return lb.evolve(np.outer(psi, psi.conj()), np.zeros((4, 4)), ops, [g1, g1], t)
t = np.linspace(0, 3, 601)
fig, ax = plt.subplots(figsize=(6, 2.8))
for a2 in (0.2, 0.5, 0.8):
    rs = two_qubit_damping(a2, t)
    C = [lb.concurrence(r) for r in rs]
    a, b = np.sqrt(a2), np.sqrt(1 - a2)
    p = 1 - np.exp(-t)
    ax.plot(t, C, label=f"|a|^2={a2}"); ax.plot(t, 2 * (1 - p) * b * np.maximum(0, a - b * p), "k:", lw=1)
    if b > a:
        print(f"|a|^2={a2}: first zero of C at t = {t[np.argmax(np.array(C) < 1e-12)]:.3f},  formula {-np.log(1 - a / b):.4f}")
ax.legend(); ax.set_xlabel("t (units of 1/gamma_1)"); ax.set_ylabel("concurrence"); plt.tight_layout()
rhoA = lb.partial_trace(two_qubit_damping(0.2, np.array([0.0]))[0], (2, 2), keep=0)
print("rho_A at t=0:", np.round(rhoA.real, 3).tolist(), " entropy", round(lb.entropy(rhoA), 4))"""),
md("""Each qubit's coherence still decays exponentially when the entanglement has already vanished. **Try:** apply local
dephasing instead (jump operator $Z$ on each qubit) to $|\\Phi^+\\rangle$ and compare with $e^{-4\\gamma_\\phi t}$."""),

md("""## 6. Complete positivity on the map (live)

The Choi matrix of the map $e^{\\mathcal Lt}$ is positive semidefinite for every valid generator. A negative rate is
detected here, on the map, before any state is evolved. Nothing is clipped."""),
code("""for name, rates in [("valid, gamma = +0.3", [0.3]), ("invalid, gamma = -0.3", [-0.3])]:
    E = lb.channel_from_liouvillian(lb.liouvillian(np.zeros((2, 2)), [lb.SM], rates), 1.0)
    d = lb.channel_diagnostics(E, 2)
    rho = lb.unvec(E @ lb.vec(lb.ket2dm(lb.KET1)), 2)
    print(f"{name:24s} min Choi eigenvalue {d['choi_min_eig']:+.4f}   eigenvalues of E(|1><1|): {np.round(np.linalg.eigvalsh(rho), 4)}")
E = lb.channel_from_liouvillian(lb.liouvillian(np.zeros((2, 2)), [lb.SM], [0.3]), 1.0)
K = lb.kraus_from_choi(lb.choi(E, 2), 2)
print("Kraus operators reconstructed:", len(K), "  completeness error", np.abs(sum(k.conj().T @ k for k in K) - np.eye(2)).max())"""),

md("""## 7. Non-Markovian dynamics (stored and live)

The Lorentzian reservoir is solved exactly; derivation.md, Section 9, gives three constructions that agree. In the
strong-coupling regime the time-local rate turns negative and the population revives."""),
code("""nmk = R("non_markovian")
for r in nmk["rows"]:
    tcl = f"TCL err {r['err_tcl']:.1e}" if "err_tcl" in r else "TCL not integrated (rate has poles)"
    print(f"{r['regime']:8s} gamma0={r['gamma0']}, lambda={r['lambda']}: min rate {r['min_rate']:+.3f}, "
          f"BLP N = {r['blp_N']:.4f}, pseudomode err {r['err_pseudomode']:.1e}, {tcl}, "
          f"min Choi of Phi(t) {r['min_choi_full']:+.1e}, of Phi(t,s) {r['min_choi_intermediate']:+.3f}")
t = np.linspace(0, 15, 601)
fig, ax = plt.subplots(figsize=(6, 2.8))
for g0, lam in [(1, 10), (1, 0.2)]:
    ax.plot(t, np.abs(nm.G(t, g0, lam))**2, label=f"lambda={lam}")
ax.plot(t, np.exp(-t), "k:", lw=1, label="Markov"); ax.legend(); ax.set_xlabel("t"); ax.set_ylabel("P_e"); plt.tight_layout()"""),
md("""**Try:** find the critical width $\\lambda = 2\\gamma_0$ at which the revivals disappear, and check that $\\gamma(t)$ then
stays positive."""),

md("""## 8. Numerical method (stored)"""),
code("""num = R("numerics")
for r in num["rk4"]:
    print(f"RK4 n={r['n']:5d} dt={r['dt']:.4f} error {r['err']:.2e}")
print("observed orders:", np.round(num["rk4_orders"], 3), "  QuTiP", num["qutip_version"], "random 3-level generator:", f"{num['err_qutip_random_d3']:.1e}")"""),

md("""## Exercises

1. Show that $\\mathcal D[Z]$ and $\\mathcal D[|1\\rangle\\langle1|]$ give the same dynamics up to a rescaling of the rate, and find the factor.
2. Derive the Liouvillian eigenvalues of the resonantly driven qubit with $\\gamma_\\phi = 0$ and locate the transition from
   underdamped to overdamped Rabi oscillation.
3. Prove that $C(t)$ for $\\alpha|00\\rangle + \\beta|11\\rangle$ never vanishes in finite time when $|\\alpha| \\ge |\\beta|$.
4. For the Lorentzian model, show that the intermediate map $\\Phi(t,s)$ is CP if and only if $|G(t)| \\le |G(s)|$.
5. Replace $\\bar L\\otimes L$ by $L\\otimes L$ in `liouvillian` and find a jump operator for which the result is still correct.

Solutions are in `solutions.md`.

## References

Gorini, Kossakowski and Sudarshan (1976); Lindblad (1976); Kraus (1983); Wootters (1998); Yu and Eberly (2004, 2009);
Breuer and Petruccione (2002); Garraway (1997); Breuer, Laine and Piilo (2009); Rivas, Huelga and Plenio (2010);
Johansson, Nation and Nori (2012, QuTiP). Full entries in `references.bib`."""),
]

nb = nbformat.v4.new_notebook(cells=cells, metadata={"kernelspec": {"name": "python3", "display_name": "Python 3",
                                                                     "language": "python"}})
nbformat.write(nb, Path(__file__).resolve().parent / "main.ipynb")
