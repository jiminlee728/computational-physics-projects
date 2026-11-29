// Numerical core of the interactive lab (hbar = m = 1). Same algorithms as src/: Strang split-operator with a
// quadratic absorbing potential, transfer-matrix T(E), bandwidth average. Tested against Python (validation/).
"use strict";

function fft(re, im, inverse) {
  const n = re.length;
  for (let i = 1, j = 0; i < n; i++) {
    let bit = n >> 1;
    for (; j & bit; bit >>= 1) j ^= bit;
    j ^= bit;
    if (i < j) { [re[i], re[j]] = [re[j], re[i]]; [im[i], im[j]] = [im[j], im[i]]; }
  }
  for (let len = 2; len <= n; len <<= 1) {
    const ang = (2 * Math.PI / len) * (inverse ? 1 : -1);
    const wr = Math.cos(ang), wi = Math.sin(ang);
    for (let i = 0; i < n; i += len) {
      let cr = 1, ci = 0;
      for (let j = 0; j < len / 2; j++) {
        const ar = re[i + j], ai = im[i + j];
        const br = re[i + j + len / 2] * cr - im[i + j + len / 2] * ci;
        const bi = re[i + j + len / 2] * ci + im[i + j + len / 2] * cr;
        re[i + j] = ar + br; im[i + j] = ai + bi;
        re[i + j + len / 2] = ar - br; im[i + j + len / 2] = ai - bi;
        const t = cr * wr - ci * wi; ci = cr * wi + ci * wr; cr = t;
      }
    }
  }
  if (inverse) for (let i = 0; i < n; i++) { re[i] /= n; im[i] /= n; }
}

function grid(n, dx) {
  const x = new Float64Array(n), k = new Float64Array(n);
  for (let j = 0; j < n; j++) {
    x[j] = (j - n / 2 + 0.5) * dx;
    const m = j < n / 2 ? j : j - n;
    k[j] = 2 * Math.PI * m / (n * dx);
  }
  return { x, k, dx, n };
}

function potential(g, p) {
  const v = new Float64Array(g.n);
  const inBox = (x, c, w) => Math.abs(x - c) < w / 2;
  for (let j = 0; j < g.n; j++) {
    const x = g.x[j];
    if (p.type === "single") v[j] = inBox(x, 0, p.width) ? p.height : 0;
    else {
      const c = p.separation / 2 + p.width / 2;
      v[j] = (inBox(x, -c, p.width) || inBox(x, c, p.width)) ? p.height : 0;
    }
  }
  return v;
}

function edgesOf(p) {
  if (p.type === "single") return { edges: [-p.width / 2, p.width / 2], heights: [p.height] };
  const s = p.separation / 2, w = p.width;
  return { edges: [-s - w, -s, s, s + w], heights: [p.height, 0, p.height] };
}

function gaussian(g, x0, sigma, k0) {
  const re = new Float64Array(g.n), im = new Float64Array(g.n);
  const a = Math.pow(2 * Math.PI * sigma * sigma, -0.25);
  for (let j = 0; j < g.n; j++) {
    const env = a * Math.exp(-((g.x[j] - x0) ** 2) / (4 * sigma * sigma));
    re[j] = env * Math.cos(k0 * g.x[j]); im[j] = env * Math.sin(k0 * g.x[j]);
  }
  return { re, im };
}

// One propagator object; the absorber enters the half-step factor as exp(-W dt/2) (V -> V - iW).
function makeStepper(g, v, dt, capStart, capStrength) {
  const hr = new Float64Array(g.n), hi = new Float64Array(g.n), kr = new Float64Array(g.n), ki = new Float64Array(g.n);
  for (let j = 0; j < g.n; j++) {
    const ax = Math.abs(g.x[j]);
    const w = ax > capStart ? capStrength * (ax - capStart) ** 2 : 0;
    const damp = Math.exp(-0.5 * w * dt);
    hr[j] = damp * Math.cos(-0.5 * v[j] * dt); hi[j] = damp * Math.sin(-0.5 * v[j] * dt);
    kr[j] = Math.cos(-0.5 * g.k[j] ** 2 * dt); ki[j] = Math.sin(-0.5 * g.k[j] ** 2 * dt);
  }
  const mul = (re, im, ar, ai) => {
    for (let j = 0; j < re.length; j++) {
      const r = re[j] * ar[j] - im[j] * ai[j];
      im[j] = re[j] * ai[j] + im[j] * ar[j]; re[j] = r;
    }
  };
  return function step(psi) {
    mul(psi.re, psi.im, hr, hi);
    fft(psi.re, psi.im, false); mul(psi.re, psi.im, kr, ki); fft(psi.re, psi.im, true);
    mul(psi.re, psi.im, hr, hi);
  };
}

function regionProb(g, psi, lo, hi) {
  let s = 0;
  for (let j = 0; j < g.n; j++) if (g.x[j] > lo && g.x[j] < hi) s += psi.re[j] ** 2 + psi.im[j] ** 2;
  return s * g.dx;
}

// complex helpers for the transfer matrix
const C = (r, i = 0) => ({ r, i });
const add = (a, b) => C(a.r + b.r, a.i + b.i);
const sub = (a, b) => C(a.r - b.r, a.i - b.i);
const mulc = (a, b) => C(a.r * b.r - a.i * b.i, a.r * b.i + a.i * b.r);
const divc = (a, b) => { const d = b.r * b.r + b.i * b.i; return C((a.r * b.r + a.i * b.i) / d, (a.i * b.r - a.r * b.i) / d); };
const expi = (z) => { const e = Math.exp(-z.i); return C(e * Math.cos(z.r), e * Math.sin(z.r)); }; // exp(i z)
const csqrt = (x) => (x >= 0 ? C(Math.sqrt(x)) : C(0, Math.sqrt(-x)));

function dmat(k, x) {
  if (k.r === 0 && k.i === 0) return [[C(1), C(x)], [C(0), C(1)]];
  const ep = expi(mulc(k, C(x))), em = expi(mulc(k, C(-x)));
  const ik = mulc(C(0, 1), k);
  return [[ep, em], [mulc(ik, ep), mulc(C(-1), mulc(ik, em))]];
}
function mm(a, b) {
  return [[add(mulc(a[0][0], b[0][0]), mulc(a[0][1], b[1][0])), add(mulc(a[0][0], b[0][1]), mulc(a[0][1], b[1][1]))],
          [add(mulc(a[1][0], b[0][0]), mulc(a[1][1], b[1][0])), add(mulc(a[1][0], b[0][1]), mulc(a[1][1], b[1][1]))]];
}
function inv(a) {
  const det = sub(mulc(a[0][0], a[1][1]), mulc(a[0][1], a[1][0]));
  return [[divc(a[1][1], det), divc(mulc(C(-1), a[0][1]), det)], [divc(mulc(C(-1), a[1][0]), det), divc(a[0][0], det)]];
}

function transmission(E, edges, heights) {
  const v = [0, ...heights, 0];
  const k = v.map((vj) => (Math.abs(E - vj) < 1e-14 ? C(0) : csqrt(2 * (E - vj))));
  let m = [[C(1), C(0)], [C(0), C(1)]];
  edges.forEach((xb, j) => { m = mm(m, mm(inv(dmat(k[j], xb)), dmat(k[j + 1], xb))); });
  return 1 / (m[0][0].r ** 2 + m[0][0].i ** 2);
}

function packetAverage(k0, sigma, edges, heights, nk = 801) {
  const sk = 1 / (2 * sigma);
  let num = 0, den = 0;
  for (let i = 0; i < nk; i++) {
    const kk = Math.max(k0 - 8 * sk, 1e-6) + (16 * sk) * i / (nk - 1);
    const w = Math.exp(-((kk - k0) ** 2) / (2 * sk * sk));
    num += w * transmission(kk * kk / 2, edges, heights); den += w;
  }
  return num / den;
}

if (typeof module !== "undefined") {
  module.exports = { fft, grid, potential, edgesOf, gaussian, makeStepper, regionProb, transmission, packetAverage };
}
