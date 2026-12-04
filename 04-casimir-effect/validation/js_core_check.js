// Node check of interactive/lab_core.js; output compared with src/casimir.py.
const L = require("../interactive/lab_core.js");
const cases = [["dirichlet", 1, 0.05], ["mixed", 2, 0.1], ["periodic", 0.7, 0.03], ["neumann", 1.5, 0.2]];
console.log(JSON.stringify({
  dE: cases.map(([bc, a, e]) => L.energyDifference(a, e, bc, "exp")),
  dE_gauss: cases.map(([bc, a, e]) => L.energyDifference(a, e, bc, "gauss")),
  F: cases.map(([bc, a, e]) => L.forceMode(a, e, bc, "exp")),
  F_fd: cases.map(([bc, a, e]) => L.forceFD(a, e, bc, "exp")),
  em: cases.map(([bc, a, e]) => L.eulerMaclaurin(a, e, bc, "exp").total),
  zeta: cases.map(([bc, a]) => L.zetaEnergy(a, bc)),
  sharp: L.energyDifference(1, 0.0137, "dirichlet", "sharp"),
  emE: L.emEnergy(1, 0.05), emP: L.emPressure(1, 0.05),
  single: L.energyDifference(1, 0.01, "dirichlet", "exp", "single"),
}));
