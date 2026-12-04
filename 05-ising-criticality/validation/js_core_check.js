// Checks the browser engine (interactive/lab_core.js) against exact enumeration of the 4x4 lattice and the Onsager /
// Yang formulas used in the page. Run from the project root: node validation/js_core_check.js
"use strict";
const { Ising, onsagerEnergy, yangM, TC } = require("../interactive/lab_core.js");

function exact4(T) {
  const L = 4, N = 16, beta = 1 / T;
  let Z = 0, E1 = 0, AM = 0;
  for (let c = 0; c < 1 << N; c++) {
    const s = []; for (let i = 0; i < N; i++) s.push((c >> i) & 1 ? 1 : -1);
    let e = 0, m = 0;
    for (let i = 0; i < N; i++) { const x = i % L, y = (i - x) / L; e -= s[i] * (s[y * L + ((x + 1) % L)] + s[((y + 1) % L) * L + x]); m += s[i]; }
    const w = Math.exp(-beta * e); Z += w; E1 += w * e; AM += w * Math.abs(m);
  }
  return { e: E1 / Z / N, am: AM / Z / N };
}
const out = { comparisons: [], ok: true };
for (const T of [1.8, 2.5, 3.5]) {
  const ex = exact4(T);
  for (const algo of ["metropolis", "wolff"]) {
    const sim = new Ising(4, 12345 + Math.round(T * 100)); sim.init("random");
    const beta = 1 / T;
    for (let i = 0; i < 2000; i++) algo === "wolff" ? sim.wolffCluster(beta) : sim.metropolisSweep(beta, 0);
    if (algo === "wolff") sim.calibrate(beta);
    const nb = 50, per = 4000, means = [];
    for (let b = 0; b < nb; b++) {
      let se = 0;
      for (let i = 0; i < per; i++) { algo === "wolff" ? sim.wolffSweep(beta) : sim.metropolisSweep(beta, 0); se += sim.measure()[0] / 16; }
      means.push(se / per);
    }
    const mu = means.reduce((a, c) => a + c, 0) / nb;
    const err = Math.sqrt(means.reduce((a, c) => a + (c - mu) ** 2, 0) / (nb - 1) / nb);
    const z = (mu - ex.e) / err;
    out.comparisons.push({ T, algo, e_js: mu, e_err: err, e_exact: ex.e, z });
    if (Math.abs(z) > 4) out.ok = false;
  }
}
// reference formulas used in the page vs values from the Python/mpmath side (exact.py): e(T_c) = -sqrt 2
out.onsager_at_tc_minus_sqrt2 = onsagerEnergy(TC) + Math.SQRT2;
out.onsager_T3 = onsagerEnergy(3.0);
out.yang_T2 = yangM(2.0);
if (Math.abs(out.onsager_at_tc_minus_sqrt2) > 1e-12) out.ok = false;
console.log(JSON.stringify(out, null, 1));
process.exit(out.ok ? 0 : 1);
