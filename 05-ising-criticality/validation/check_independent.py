"""Independent checks (validation role). Imports nothing from src/.

Kaufman (1949) gives the partition function of the L x L periodic Ising model exactly (Ferdinand and Fisher 1969):
    Z = 1/2 (2 sinh 2K)^{L^2/2} (Z1 + Z2 + Z3 + Z4),
    Z1 = prod_{r=0}^{L-1} 2 cosh(L g_{2r+1}/2),  Z2 = same with sinh,
    Z3 = prod_{r=0}^{L-1} 2 cosh(L g_{2r}/2),    Z4 = same with sinh,
    cosh g_l = cosh 2K coth 2K - cos(pi l / L) (g_l > 0),  g_0 = 2K + ln tanh K (signed).
Energy and specific heat follow from derivatives of ln Z in K, taken here at 50 digits. The formula is first
checked against brute-force enumeration (written here, not imported), then used as the exact finite-L reference for
the Monte Carlo data at T_c, a test that does not depend on any L -> infinity limit or scaling assumption."""

import itertools
import json
import math

import mpmath as mp

mp.mp.dps = 50
TC = 2 / math.log(1 + math.sqrt(2))


def log_z(K, L):
    K = mp.mpf(K)
    c = mp.cosh(2 * K) / mp.tanh(2 * K)

    def g(l_):
        return 2 * K + mp.log(mp.tanh(K)) if l_ == 0 else mp.acosh(c - mp.cos(mp.pi * l_ / L))

    odd = [g(2 * r + 1) for r in range(L)]
    even = [g(2 * r) for r in range(L)]
    z1 = mp.fprod(2 * mp.cosh(L * x / 2) for x in odd)
    z2 = mp.fprod(2 * mp.sinh(L * x / 2) for x in odd)
    z3 = mp.fprod(2 * mp.cosh(L * x / 2) for x in even)
    z4 = mp.fprod(2 * mp.sinh(L * x / 2) for x in even)
    return mp.log(mp.mpf(1) / 2) + (L * L / mp.mpf(2)) * mp.log(2 * mp.sinh(2 * K)) + mp.log(z1 + z2 + z3 + z4)


def kaufman(L, T):
    """(energy per spin, specific heat per spin) of the L x L torus at temperature T (J = k_B = 1)."""
    K = mp.mpf(1) / T
    d1 = mp.diff(lambda k: log_z(k, L), K)
    d2 = mp.diff(lambda k: log_z(k, L), K, 2)
    return float(-d1 / L**2), float(K**2 * d2 / L**2)


def brute(L, T):
    beta = 1 / T
    es = []
    for spins in itertools.product((-1, 1), repeat=L * L):
        s = [spins[i * L:(i + 1) * L] for i in range(L)]
        es.append(-sum(s[i][j] * (s[(i + 1) % L][j] + s[i][(j + 1) % L]) for i in range(L) for j in range(L)))
    w = [mp.exp(-beta * e) for e in es]
    z = mp.fsum(w)
    e1 = mp.fsum(wi * e for wi, e in zip(w, es)) / z
    e2 = mp.fsum(wi * e * e for wi, e in zip(w, es)) / z
    return float(e1 / L**2), float(beta**2 * (e2 - e1**2) / L**2), float(mp.log(z))


def run():
    out = []
    worst = 0.0
    for L in (3, 4):
        for T in (1.7, 2.5, 3.5):
            e_b, c_b, lz_b = brute(L, T)
            e_k, c_k = kaufman(L, T)
            worst = max(worst, abs(e_k / e_b - 1), abs(c_k / c_b - 1), abs(float(log_z(1 / mp.mpf(T), L)) / lz_b - 1))
    out.append({"name": "kaufman_vs_enumeration", "category": "analytic_comparison",
                "metric": "max relative difference of ln Z, e, C between Kaufman's formula and brute-force enumeration "
                          "(L = 3, 4; three temperatures)", "measured": worst, "threshold": 1e-12, "passed": worst < 1e-12})

    fss = json.load(open("results/experiment_results/finite_size_scaling.json"))
    ze, zc, rows = [], [], []
    for r in fss["at_tc"]:
        e_k, c_k = kaufman(r["L"], TC)
        ze.append((r["e"] - e_k) / r["e_err"])
        zc.append((r["c"] - c_k) / r["c_err"])
        rows.append({"L": r["L"], "e_exact": e_k, "c_exact": c_k, "z_e": ze[-1], "z_c": zc[-1]})
    out.append({"name": "mc_energy_vs_exact_finite_L", "category": "analytic_comparison",
                "metric": "max |z| of <e>(T_c, L) from Wolff runs vs Kaufman's exact finite-L energy, L = 8..128",
                "measured": max(map(abs, ze)), "threshold": 4.0, "passed": max(map(abs, ze)) < 4.0})
    out.append({"name": "mc_specific_heat_vs_exact_finite_L", "category": "mc_convergence",
                "metric": "max |z| of C(T_c, L) (jackknife errors) vs Kaufman's exact finite-L value, L = 8..128",
                "measured": max(map(abs, zc)), "threshold": 4.0, "passed": max(map(abs, zc)) < 4.0})
    # the ln L coefficient used as reference in the project's specific-heat check: exact finite-L values, L = 128..512
    c = [kaufman(L, TC)[1] for L in (128, 256, 512)]
    slope = (c[2] - c[1]) / math.log(2)
    ref = 8 / math.pi * (1 / TC) ** 2
    out.append({"name": "ferdinand_fisher_log_coefficient", "category": "limiting_case",
                "metric": "|[C(512) - C(256)]/ln 2 from the exact formula - (8/pi) K_c^2|",
                "measured": abs(slope - ref), "threshold": 1e-3, "passed": abs(slope - ref) < 1e-3})
    return out


if __name__ == "__main__":
    for c in run():
        print(c)
