import sys, math, time
sys.path.insert(0, "src")
import numpy as np, experiments as ex, exact, stats
from multiprocessing import get_context
ex.warm_up()
tasks = [{"L": 64, "T": exact.TC, "algo": "metropolis", "n_eq": 20000, "n": 600000, "seed": s} for s in (101, 202)]
with get_context("fork").Pool(2) as p:
    res = p.map(ex.chain_series, tasks)
b = 1 / exact.TC
for r in res:
    jk = ex.jackknife_derived(ex.rw_block_sums(r["E"], r["M"], b, b, 40), 64 * 64, b)
    tau, W = stats.tau_int(np.abs(r["M"]))
    print(f"seed {r['seed']}: tau|m| {tau:.0f}  e {jk['e'][0]:.5f}+-{jk['e'][1]:.5f}  U {jk['binder'][0]:.4f}+-{jk['binder'][1]:.4f}  chi {jk['chi'][0]:.1f}+-{jk['chi'][1]:.1f}  {r['runtime_s']:.0f}s")
    # thirds of the run, to see slow drift
    n = len(r["E"]); 
    for i in range(3):
        sl = slice(i * n // 3, (i + 1) * n // 3)
        j = ex.jackknife_derived(ex.rw_block_sums(r["E"][sl], r["M"][sl], b, b, 20), 4096, b)
        print(f"    third {i}: U {j['binder'][0]:.4f}+-{j['binder'][1]:.4f}  chi {j['chi'][0]:.1f}+-{j['chi'][1]:.1f}")
E = np.concatenate([r["E"] for r in res]); M = np.concatenate([r["M"] for r in res])
jk = ex.jackknife_derived(ex.rw_block_sums(E, M, b, b, 80), 4096, b)
print("pooled: e %.5f+-%.5f U %.4f+-%.4f chi %.1f+-%.1f" % (*jk['e'], *jk['binder'], *jk['chi']))
print("Wolff (prod. run 2, FSS): e -1.42525+-0.00077 U 0.61394+-0.00128 chi 705.4+-3.8 ; Kaufman e(64) = -1.42394")
