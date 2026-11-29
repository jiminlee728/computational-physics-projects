// Node check of interactive/lab_core.js; prints JSON consumed by the comparison in the session log.
const L = require("../interactive/lab_core.js");
const n = 30, r = L.rng(7), vs = [], ws = [], eps = [];
for (let i = 0; i < n; i++) { vs.push(0.5 + 0.6 * r()); ws.push(1 + 0.6 * r()); }
for (let i = 0; i < 2 * n; i++) eps.push(0.3 * r());
const open = L.eigh(L.hamiltonian(vs, ws.slice(0, n - 1), null, false));
const pbc = L.eigh(L.hamiltonian(Array(n).fill(0.6), Array(n).fill(1), null, true));
const ons = L.eigh(L.hamiltonian(Array(n).fill(0.5), Array(n - 1).fill(1), eps, false));
const clean = L.eigh(L.hamiltonian(Array(n * 2).fill(0.5), Array(n * 2 - 1).fill(1), null, false));
let resid = 0;  // |H u - E u| for the disordered open chain
const H = L.hamiltonian(vs, ws.slice(0, n - 1), null, false);
open.values.forEach((e, i) => { const u = open.vectors[i];
  for (let a = 0; a < 2 * n; a++) { let s = 0; for (let b = 0; b < 2 * n; b++) s += H[a][b] * u[b]; resid = Math.max(resid, Math.abs(s - e * u[a])); } });
console.log(JSON.stringify({ vs, ws, eps, open: open.values, pbc: pbc.values, onsite: ons.values, resid,
  winding: [L.winding(0.5, 1), L.winding(1, 0.5), L.winding(0.98, 1)],
  zak: [L.zak(0.5, 1, 0), L.zak(1.5, 1, 0), L.zak(0.5, 1, 0.5), L.zak(0.5, 1, 0.25)],
  rsw: [L.realSpaceWinding(clean, 2 * n), L.realSpaceWinding(open, n)] }));
