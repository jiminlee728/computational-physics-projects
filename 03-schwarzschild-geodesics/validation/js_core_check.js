// Node check of interactive/lab_core.js; output compared with src/geodesics.py in the session.
const L = require("../interactive/lab_core.js");
const bs = [5.25, 6, 10, 40, 1000], orbits = [[6.5, 8], [8, 20], [100, 300]];
const y0 = L.startAtApoapsis(8, 20, 1);
const tr = L.trace(y0, 1, 3000, { eps: 0.002 });
const last = tr.path[tr.path.length - 1];
console.log(JSON.stringify({ defl: bs.map((b) => L.deflection(b, 1)), prec: orbits.map(([p, a]) => L.precession(p, a, 1)),
  roots: L.photonRoots(10, 1), ellipK: [L.ellipK(0.3), L.ellipK(0.99)], ellipF: [L.ellipF(0.7, 0.5), L.ellipF(1.5, 0.999)],
  orbit_norm_drift: Math.abs(L.norm(last, 1) + 1), orbit_E_drift: Math.abs((1 - 2 / last[1]) * last[3] / ((1 - 2 / 20) * y0[3]) - 1) }));
