// Reproduces the page's run() measurement without the DOM: packet transmission vs bandwidth average.
const L = require("../interactive/lab_core.js");
const N = 4096, DX = 0.1, DT = 0.01, CAP_START = 160, CAP_ETA = 0.001;
function measure(p, tmax) {
  const g = L.grid(N, DX), v = L.potential(g, p);
  const outer = p.type === "single" ? p.width / 2 : p.separation / 2 + p.width;
  const psi = L.gaussian(g, -(outer + 4 * p.sigma + 2), p.sigma, p.k0), step = L.makeStepper(g, v, DT, CAP_START, CAP_ETA);
  let absorbed = 0;
  for (let t = 0; t < tmax; t += DT) {
    let rate = 0;
    for (let j = 0; j < N; j++) if (g.x[j] > CAP_START) rate += CAP_ETA * (g.x[j] - CAP_START) ** 2 * (psi.re[j] ** 2 + psi.im[j] ** 2);
    absorbed += 2 * rate * DX * DT; step(psi);
  }
  const { edges, heights } = L.edgesOf(p);
  return { packet: L.regionProb(g, psi, outer + 1, 1e9) + absorbed, average: L.packetAverage(p.k0, p.sigma, edges, heights) };
}
const out = [measure({ type: "single", height: 1, width: 1, k0: 1.3, sigma: 8 }, 150),
             measure({ type: "double", height: 2, width: 0.8, separation: 6, k0: 0.885, sigma: 8 }, 600)];
console.log(JSON.stringify(out));
