import sys
sys.path.insert(0, "src")
import numpy as np, experiments as ex, exact, stats
from multiprocessing import get_context
ex.warm_up()
tasks = [{"L": 128, "T": exact.TC, "algo": "metropolis", "n_eq": 40000, "n": 1200000, "seed": s} for s in (303, 404)]
with get_context("fork").Pool(2) as p:
    res = p.map(ex.chain_series, tasks)
b = 1 / exact.TC
for r in res:
    jk = ex.jackknife_derived(ex.rw_block_sums(r["E"], r["M"], b, b, 40), 128 * 128, b)
    tau, W = stats.tau_int(np.abs(r["M"]))
    print(f"seed {r['seed']}: tau|m| {tau:.0f}  e {jk['e'][0]:.5f}+-{jk['e'][1]:.5f}  U {jk['binder'][0]:.4f}+-{jk['binder'][1]:.4f}  chi {jk['chi'][0]:.0f}+-{jk['chi'][1]:.0f}  |m| {jk['abs_m'][0]:.4f}+-{jk['abs_m'][1]:.4f}  {r['runtime_s']:.0f}s")
E = np.concatenate([r["E"] for r in res]); M = np.concatenate([r["M"] for r in res])
jk = ex.jackknife_derived(ex.rw_block_sums(E, M, b, b, 80), 128 * 128, b)
print("pooled: e %.5f+-%.5f U %.4f+-%.4f chi %.0f+-%.0f |m| %.4f+-%.4f" % (*jk['e'], *jk['binder'], *jk['chi'], *jk['abs_m']))
print("reference: Wolff run 3 e -1.41914+-0.00032 U 0.6102+-0.0009 chi 2344+-9 |m| 0.5502+-0.0013; Kaufman e -1.41908")
