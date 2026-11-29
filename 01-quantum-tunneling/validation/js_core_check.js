// Runs the browser core under Node and writes reference numbers for comparison with the Python implementation.
const L = require("../interactive/lab_core.js");
const out = {};
const p1 = { type: "single", height: 1.0, width: 1.0 }, p2 = { type: "double", height: 2.0, width: 0.8, separation: 6.0 };
out.T_single = [0.3, 0.845, 1.0, 1.7].map((E) => L.transmission(E, ...Object.values(L.edgesOf(p1))));
out.T_double = [0.1, 0.39, 0.3919, 0.6].map((E) => L.transmission(E, ...Object.values(L.edgesOf(p2))));
out.avg_single = L.packetAverage(1.3, 10, ...Object.values(L.edgesOf(p1)));
const g = L.grid(2048, 0.1), v = L.potential(g, p1), psi = L.gaussian(g, -30, 4, 1.3);
const step = L.makeStepper(g, v, 0.01, 1e9, 0);  // no absorber: compare with src/interface.propagate
for (let i = 0; i < 3000; i++) step(psi);
out.psi_re = Array.from(psi.re); out.psi_im = Array.from(psi.im);
require("fs").writeFileSync(process.argv[2], JSON.stringify(out));
