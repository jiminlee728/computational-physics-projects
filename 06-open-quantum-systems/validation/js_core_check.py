"""Compare the browser engine (interactive/lab_core.js, run in Node) with src/lindblad.py and src/nonmarkov.py.
    python validation/js_core_check.py   -> writes validation/js_core_check.json"""
import json, subprocess, sys
from pathlib import Path

import numpy as np

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "src"))
import lindblad as lb  # noqa: E402
import nonmarkov as nm  # noqa: E402

JS = r"""
const L = require(process.argv[1]);
const out = {};
function evolve(H, ops, r, T, dt) { const n = Math.round(T / dt); for (let i = 0; i < n; i++) r = L.rk4(r, H, ops, dt, null, 0); return r; }
const H = L.cm(2); for (let k = 0; k < 4; k++) H.re[k] = -0.5 * L.SZ.re[k] + 1.0 * L.SX.re[k];
const ops = L.makeOps([[L.SM, 0.3], [L.SZ, 0.1]]);
const r = evolve(H, ops, L.cset(L.cm(2), 1, 1, 1), 5, 0.01);
out.driven_rho_re = Array.from(r.re); out.driven_rho_im = Array.from(r.im);
out.choi_min_valid = L.choiMinEig((X) => evolve(H, ops, X, 1, 0.01));
const bad = L.makeOps([[L.SM, -0.3]]);
out.choi_min_negative_rate = L.choiMinEig((X) => evolve(L.cm(2), bad, X, 1, 0.01));
const two = L.makeOps([[L.ckron(L.SM, L.I2), 1], [L.ckron(L.I2, L.SM), 1]]);
const a = Math.sqrt(0.2), b = Math.sqrt(0.8), r2 = L.cm(4);
L.cset(r2, 0, 0, a * a); L.cset(r2, 3, 3, b * b); L.cset(r2, 0, 3, a * b); L.cset(r2, 3, 0, a * b);
out.concurrence = [0.2, 0.5, 1.0].map((t) => L.concurrenceX(evolve(L.cm(4), two, r2, t, 0.005)));
out.entropy_mixed = L.entropyOrNaN(L.cset(L.cset(L.cm(2), 0, 0, 0.3), 1, 1, 0.7));
out.G = [0.5, 3, 7].map((t) => L.Gnm(t, 1, 0.2)); out.G_weak = [0.5, 3].map((t) => L.Gnm(t, 1, 10));
console.log(JSON.stringify(out));
"""
js = json.loads(subprocess.run(["node", "-e", JS, str(root / "interactive" / "lab_core.js")], capture_output=True,
                               text=True, check=True).stdout)

checks = []
def chk(name, measured, thr):
    checks.append({"name": name, "measured": float(measured), "threshold": thr, "passed": bool(measured < thr)})

H = -0.5 * lb.SZ + 1.0 * lb.SX
rho = lb.evolve(lb.ket2dm(lb.KET1), H, [lb.SM, lb.SZ], [0.3, 0.1], np.array([0.0, 5.0]))[-1]
chk("driven_qubit_state", np.max(np.abs(np.array(js["driven_rho_re"]).reshape(2, 2) + 1j * np.array(js["driven_rho_im"]).reshape(2, 2) - rho)), 1e-8)
d = lb.channel_diagnostics(lb.channel_from_liouvillian(lb.liouvillian(H, [lb.SM, lb.SZ], [0.3, 0.1]), 1.0), 2)
chk("choi_min_eig_valid", abs(js["choi_min_valid"] - d["choi_min_eig"]), 1e-8)
d = lb.channel_diagnostics(lb.channel_from_liouvillian(lb.liouvillian(0 * lb.SZ, [lb.SM], [-0.3]), 1.0), 2)
chk("choi_min_eig_negative_rate", abs(js["choi_min_negative_rate"] - d["choi_min_eig"]), 1e-8)
psi = np.sqrt(0.2) * np.kron(lb.KET0, lb.KET0) + np.sqrt(0.8) * np.kron(lb.KET1, lb.KET1)
ops = [lb.on(lb.SM, 0, 2), lb.on(lb.SM, 1, 2)]
rs = lb.evolve(np.outer(psi, psi.conj()), np.zeros((4, 4)), ops, [1, 1], np.array([0, 0.2, 0.5, 1.0]))[1:]
chk("concurrence_two_qubit", max(abs(c - lb.concurrence(r)) for c, r in zip(js["concurrence"], rs)), 1e-7)
chk("entropy", abs(js["entropy_mixed"] - lb.entropy(np.diag([0.3, 0.7]))), 1e-12)
chk("G_strong", np.max(np.abs(np.array(js["G"]) - nm.G(np.array([0.5, 3, 7]), 1, 0.2))), 1e-12)
chk("G_weak", np.max(np.abs(np.array(js["G_weak"]) - nm.G(np.array([0.5, 3]), 1, 10))), 1e-12)
res = {"checks": checks, "all_passed": all(c["passed"] for c in checks)}
(root / "validation" / "js_core_check.json").write_text(json.dumps(res, indent=1))
print(json.dumps(res, indent=1))
