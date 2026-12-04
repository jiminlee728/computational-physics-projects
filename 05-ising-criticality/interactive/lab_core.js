// Ising model engine for the interactive lab (Project 05). Same conventions as src/ising.py:
// H = -sum_<ij> s_i s_j - h sum_i s_i, J = k_B = 1, periodic L x L lattice, time in sweeps.
// Metropolis: N single-spin steps at random sites per sweep. Wolff: a FIXED number k of clusters per sweep, k = round(N / <C>)
// measured after each parameter change; stopping after "N spins flipped" would bias the measured averages.
"use strict";

const TC = 2 / Math.log(1 + Math.SQRT2);

function mulberry32(a) {
  return function () {
    a |= 0; a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

class Ising {
  constructor(L, seed) {
    this.rand = mulberry32(seed >>> 0);
    this.resize(L);
  }
  resize(L) {
    this.L = L; this.N = L * L;
    this.s = new Int8Array(this.N);
    this.stack = new Int32Array(this.N + 1);
    this.k = 1;
  }
  init(kind) {
    const s = this.s, L = this.L;
    for (let i = 0; i < this.N; i++) {
      if (kind === "up") s[i] = 1;
      else if (kind === "down") s[i] = -1;
      else if (kind === "stripes") s[i] = Math.floor((i % L) / (L / 2)) === 0 ? 1 : -1;
      else s[i] = this.rand() < 0.5 ? 1 : -1;
    }
  }
  nbSum(i) {
    const L = this.L, s = this.s, x = i % L, y = (i - x) / L;
    return s[y * L + ((x + 1) % L)] + s[y * L + ((x + L - 1) % L)] + s[((y + 1) % L) * L + x] + s[((y + L - 1) % L) * L + x];
  }
  metropolisSweep(beta, h) {
    // N steps at random sites (a fixed sweep order is not ergodic at h = 0: forced dE <= 0 moves create closed cycles)
    const s = this.s;
    let acc = 0;
    for (let n = 0; n < this.N; n++) {
      const i = Math.floor(this.rand() * this.N);
      const dE = 2 * s[i] * (this.nbSum(i) + h);
      if (dE <= 0 || this.rand() < Math.exp(-beta * dE)) { s[i] = -s[i]; acc++; }
    }
    return acc / this.N;
  }
  wolffCluster(beta) {
    const L = this.L, s = this.s, st = this.stack, p = 1 - Math.exp(-2 * beta);
    const i0 = Math.floor(this.rand() * this.N), s0 = s[i0];
    s[i0] = -s0; st[0] = i0;
    let top = 1, size = 1;
    while (top > 0) {
      const i = st[--top], x = i % L, y = (i - x) / L;
      const nb = [y * L + ((x + 1) % L), y * L + ((x + L - 1) % L), ((y + 1) % L) * L + x, ((y + L - 1) % L) * L + x];
      for (let q = 0; q < 4; q++) {
        const j = nb[q];
        if (s[j] === s0 && this.rand() < p) { s[j] = -s0; st[top++] = j; size++; }
      }
    }
    return size;
  }
  calibrate(beta) {
    // equilibration-style warm-up, then k = round(N / mean cluster size)
    let tot = 0;
    for (let c = 0; c < 100; c++) tot += this.wolffCluster(beta);
    this.k = Math.max(1, Math.round(this.N / (tot / 100)));
    return this.k;
  }
  wolffSweep(beta) {
    let f = 0;
    for (let c = 0; c < this.k; c++) f += this.wolffCluster(beta);
    return f / this.N;
  }
  measure() {
    const L = this.L, s = this.s;
    let e = 0, m = 0;
    for (let i = 0; i < this.N; i++) {
      const x = i % L, y = (i - x) / L;
      e -= s[i] * (s[y * L + ((x + 1) % L)] + s[((y + 1) % L) * L + x]);
      m += s[i];
    }
    return [e, m];
  }
}

function blockSpins(s, L, levels, rand) {
  // majority rule, b = 2, random sign for tied blocks; returns [array, size]
  let cur = s, n = L;
  for (let l = 0; l < levels && n >= 4; l++) {
    const m = n / 2, out = new Int8Array(m * m);
    for (let y = 0; y < m; y++)
      for (let x = 0; x < m; x++) {
        const t = cur[2 * y * n + 2 * x] + cur[2 * y * n + 2 * x + 1] + cur[(2 * y + 1) * n + 2 * x] + cur[(2 * y + 1) * n + 2 * x + 1];
        out[y * m + x] = t > 0 ? 1 : t < 0 ? -1 : rand() < 0.5 ? 1 : -1;
      }
    cur = out; n = m;
  }
  return [cur, n];
}

function ellipK(k) {
  // complete elliptic integral of the first kind K(k) by the arithmetic-geometric mean
  let a = 1, b = Math.sqrt(1 - k * k);
  for (let i = 0; i < 40 && Math.abs(a - b) > 1e-15; i++) { const t = (a + b) / 2; b = Math.sqrt(a * b); a = t; }
  return Math.PI / (2 * a);
}
function onsagerEnergy(T) {
  const K = 1 / T, t2 = Math.tanh(2 * K), kap = 2 * Math.sinh(2 * K) / Math.cosh(2 * K) ** 2;
  if (kap >= 1 - 1e-12) return -1 / t2;
  return -(1 / t2) * (1 + (2 / Math.PI) * (2 * t2 * t2 - 1) * ellipK(kap));
}
function yangM(T) { return T >= TC ? 0 : Math.pow(1 - Math.pow(Math.sinh(2 / T), -4), 0.125); }

function tauInt(x, c) {
  // integrated autocorrelation time with the automatic window W >= c tau (Sokal); returns NaN if too short
  const n = x.length;
  if (n < 50) return NaN;
  let mu = 0; for (const v of x) mu += v; mu /= n;
  let c0 = 0; for (const v of x) c0 += (v - mu) * (v - mu); c0 /= n;
  if (c0 <= 0) return 0.5;
  let tau = 0.5;
  for (let t = 1; t < n / 4; t++) {
    let ct = 0;
    for (let i = 0; i + t < n; i++) ct += (x[i] - mu) * (x[i + t] - mu);
    tau += ct / (n - t) / c0;
    if (t >= c * tau) return tau;
  }
  return NaN;
}

class Stats {
  // running sums for averages; standard errors from 32 batch means (valid once batches exceed tau)
  constructor() { this.reset(); }
  reset() { this.n = 0; this.sum = new Float64Array(6); this.series = { e: [], am: [] }; }
  add(E, M, N) {
    const am = Math.abs(M);
    const v = [E, E * E, am, M * M, M * M * M * M, M];
    for (let i = 0; i < 6; i++) this.sum[i] += v[i];
    this.n++;
    this.series.e.push(E / N); this.series.am.push(am / N);
  }
  batchErr(x) {
    const nb = 32, b = Math.floor(x.length / nb);
    if (b < 1) return NaN;
    const means = [];
    for (let i = 0; i < nb; i++) { let s = 0; for (let j = 0; j < b; j++) s += x[i * b + j]; means.push(s / b); }
    const mu = means.reduce((a, c) => a + c, 0) / nb;
    return Math.sqrt(means.reduce((a, c) => a + (c - mu) ** 2, 0) / (nb - 1) / nb);
  }
  summary(N, beta) {
    if (this.n < 64) return null;
    const [E, E2, AM, M2, M4] = Array.from(this.sum.slice(0, 5), (v) => v / this.n);
    return { e: E / N, e_err: this.batchErr(this.series.e), am: AM / N, am_err: this.batchErr(this.series.am),
      c: beta * beta * (E2 - E * E) / N, chi: beta * (M2 - AM * AM) / N, U: 1 - M4 / (3 * M2 * M2),
      tau_am: tauInt(this.series.am.slice(-4000), 6) };
  }
}

if (typeof module !== "undefined") module.exports = { Ising, Stats, blockSpins, onsagerEnergy, yangM, tauInt, TC, mulberry32 };
