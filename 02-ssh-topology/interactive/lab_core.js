// SSH chain: numerical core for the interactive lab (browser and Node). Same conventions as src/ssh.py.
// Verified against the Python implementation by validation/js_core_check.js.
(function (root) {
  "use strict";

  // Cyclic Jacobi eigensolver for a real symmetric matrix (array of Float64Array rows). Returns {values, vectors}
  // with vectors[i] the i-th eigenvector, sorted by eigenvalue.
  function eigh(a0) {
    const n = a0.length, a = a0.map((r) => Float64Array.from(r));
    const v = Array.from({ length: n }, (_, i) => { const r = new Float64Array(n); r[i] = 1; return r; });
    for (let sweep = 0; sweep < 60; sweep++) {
      let off = 0;
      for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) off += a[p][q] * a[p][q];
      if (off < 1e-30) break;
      for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) {
        const apq = a[p][q];
        if (Math.abs(apq) < 1e-300) continue;
        const theta = (a[q][q] - a[p][p]) / (2 * apq);
        const t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
        const c = 1 / Math.sqrt(t * t + 1), s = t * c;
        for (let k = 0; k < n; k++) {               // columns p, q
          const akp = a[k][p], akq = a[k][q];
          a[k][p] = c * akp - s * akq; a[k][q] = s * akp + c * akq;
        }
        for (let k = 0; k < n; k++) {               // rows p, q
          const apk = a[p][k], aqk = a[q][k];
          a[p][k] = c * apk - s * aqk; a[q][k] = s * apk + c * aqk;
        }
        for (let k = 0; k < n; k++) {
          const vkp = v[k][p], vkq = v[k][q];
          v[k][p] = c * vkp - s * vkq; v[k][q] = s * vkp + c * vkq;
        }
      }
    }
    const order = Array.from({ length: n }, (_, i) => i).sort((i, j) => a[i][i] - a[j][j]);
    return { values: order.map((i) => a[i][i]), vectors: order.map((i) => Float64Array.from(v, (row) => row[i])) };
  }

  // Open (pbc = false) or periodic chain; vs: N intracell hoppings, ws: N-1 (open) or N (periodic) intercell, eps: 2N
  function hamiltonian(vs, ws, eps, pbc) {
    const n = vs.length, m = 2 * n, h = Array.from({ length: m }, () => new Float64Array(m));
    for (let i = 0; i < n; i++) { h[2 * i][2 * i + 1] = h[2 * i + 1][2 * i] = vs[i]; }
    for (let i = 0; i < n - 1; i++) { h[2 * i + 1][2 * i + 2] = h[2 * i + 2][2 * i + 1] = ws[i]; }
    if (pbc) h[m - 1][0] = h[0][m - 1] = ws[n - 1];
    if (eps) for (let i = 0; i < m; i++) h[i][i] = eps[i];
    return h;
  }

  function bands(k, v, w) { const e = Math.sqrt(v * v + w * w + 2 * v * w * Math.cos(k)); return [-e, e]; }

  // winding of h*(k) = v + w e^{ik} by phase accumulation (same as ssh.winding_phase)
  function winding(v, w, nk) {
    nk = nk || 2001;
    let total = 0, prev = Math.atan2(w * Math.sin(-Math.PI), v + w * Math.cos(-Math.PI));
    for (let j = 1; j < nk; j++) {
      const k = -Math.PI + 2 * Math.PI * j / (nk - 1), ph = Math.atan2(w * Math.sin(k), v + w * Math.cos(k));
      let d = ph - prev;
      if (d > Math.PI) d -= 2 * Math.PI; else if (d < -Math.PI) d += 2 * Math.PI;
      total += d; prev = ph;
    }
    return total / (2 * Math.PI);
  }

  // Zak phase (Wilson loop) with analytic lower-band vectors u = (1, -e^{-i phi})/sqrt2 times a random phase per k,
  // B displaced by d inside the cell (h -> e^{ikd} h). Complex numbers as [re, im].
  function zak(v, w, d, nk) {
    nk = nk || 200;
    const us = [];
    for (let j = 0; j < nk; j++) {
      const k = -Math.PI + 2 * Math.PI * j / nk;
      const hr = v + w * Math.cos(k), hi = -w * Math.sin(k);           // h = v + w e^{-ik}
      const ph = Math.atan2(hi, hr) + k * d;                           // arg of e^{ikd} h
      const g = 2 * Math.PI * Math.random();                          // arbitrary gauge
      us.push([[Math.cos(g) / Math.SQRT2, Math.sin(g) / Math.SQRT2],
               [-Math.cos(g - ph) / Math.SQRT2, -Math.sin(g - ph) / Math.SQRT2]]);
    }
    const first = us[0], cl = [Math.cos(-2 * Math.PI * d), Math.sin(-2 * Math.PI * d)];
    us.push([first[0], [first[1][0] * cl[0] - first[1][1] * cl[1], first[1][0] * cl[1] + first[1][1] * cl[0]]]);
    let pr = 1, pi = 0;
    for (let j = 0; j < nk; j++) {
      const a = us[j], b = us[j + 1];
      const or = a[0][0] * b[0][0] + a[0][1] * b[0][1] + a[1][0] * b[1][0] + a[1][1] * b[1][1];
      const oi = a[0][0] * b[0][1] - a[0][1] * b[0][0] + a[1][0] * b[1][1] - a[1][1] * b[1][0];
      const nr = pr * or - pi * oi, ni = pr * oi + pi * or, m = Math.hypot(nr, ni);
      pr = nr / m; pi = ni / m;
    }
    return -Math.atan2(pi, pr);
  }

  // real-space winding number (central half), from a decomposition {values, vectors} of an open chain
  function realSpaceWinding(dec, n) {
    const m = 2 * n, q = Array.from({ length: m }, () => new Float64Array(m));
    dec.values.forEach((e, i) => {
      const s = Math.sign(e), u = dec.vectors[i];
      if (!s) return;
      for (let a = 0; a < m; a++) { const ua = s * u[a]; if (ua) for (let b = 0; b < m; b++) q[a][b] += ua * u[b]; }
    });
    const lo = Math.floor(n * 0.25), hi = n - lo;
    let tr = 0;
    for (let i = lo; i < hi; i++) {           // B index i: sum_j Q_BA[i][j] * (x_j - x_i) * Q_AB[j][i]
      for (let j = 0; j < n; j++) tr += q[2 * i + 1][2 * j] * (j - i) * q[2 * j][2 * i + 1];
    }
    return tr / (hi - lo);
  }

  // deterministic uniform random numbers in [-1/2, 1/2) (mulberry32) so that a disorder realization is reproducible
  function rng(seed) {
    let a = seed >>> 0;
    return () => { a |= 0; a = (a + 0x6D2B79F5) | 0; let t = Math.imul(a ^ (a >>> 15), 1 | a);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296 - 0.5; };
  }

  const api = { eigh, hamiltonian, bands, winding, zak, realSpaceWinding, rng };
  if (typeof module !== "undefined" && module.exports) module.exports = api; else Object.assign(root, api);
})(typeof window !== "undefined" ? window : this);
