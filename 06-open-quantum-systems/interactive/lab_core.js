// Density-matrix engine for the interactive lab (Project 06). Same conventions as src/lindblad.py:
// hbar = 1, basis |0> = ground, |1> = excited, sigma_- = |0><1|, Z = diag(1, -1),
// d rho/dt = -i[H, rho] + sum_k g_k (L rho L^+ - {L^+ L, rho}/2).  Nothing is clipped: a negative rate gives a
// non-CP map, and the page reports the negative Choi eigenvalue and negative state eigenvalues as they are.
"use strict";

// complex matrices: {n, re: Float64Array(n*n), im: Float64Array(n*n)}, row-major
function cm(n) { return { n, re: new Float64Array(n * n), im: new Float64Array(n * n) }; }
function cset(A, i, j, re, im) { A.re[i * A.n + j] = re; A.im[i * A.n + j] = im || 0; return A; }
function cmul(A, B) {
  const n = A.n, C = cm(n);
  for (let i = 0; i < n; i++) for (let k = 0; k < n; k++) {
    const ar = A.re[i * n + k], ai = A.im[i * n + k];
    if (ar === 0 && ai === 0) continue;
    for (let j = 0; j < n; j++) {
      const br = B.re[k * n + j], bi = B.im[k * n + j];
      C.re[i * n + j] += ar * br - ai * bi; C.im[i * n + j] += ar * bi + ai * br;
    }
  }
  return C;
}
function cdag(A) { const n = A.n, C = cm(n); for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) { C.re[j * n + i] = A.re[i * n + j]; C.im[j * n + i] = -A.im[i * n + j]; } return C; }
function caxpy(C, A, s) { for (let k = 0; k < C.re.length; k++) { C.re[k] += s * A.re[k]; C.im[k] += s * A.im[k]; } return C; }
function ccopy(A) { return { n: A.n, re: Float64Array.from(A.re), im: Float64Array.from(A.im) }; }
function ckron(A, B) {
  const n = A.n * B.n, C = cm(n);
  for (let i = 0; i < A.n; i++) for (let j = 0; j < A.n; j++) for (let k = 0; k < B.n; k++) for (let l = 0; l < B.n; l++) {
    const ar = A.re[i * A.n + j], ai = A.im[i * A.n + j], br = B.re[k * B.n + l], bi = B.im[k * B.n + l];
    C.re[(i * B.n + k) * n + j * B.n + l] = ar * br - ai * bi; C.im[(i * B.n + k) * n + j * B.n + l] = ar * bi + ai * br;
  }
  return C;
}
function ctrace(A) { let r = 0, i = 0; for (let k = 0; k < A.n; k++) { r += A.re[k * A.n + k]; i += A.im[k * A.n + k]; } return [r, i]; }
function eye(n) { const A = cm(n); for (let k = 0; k < n; k++) A.re[k * n + k] = 1; return A; }

const SM = cset(cm(2), 0, 1, 1), SX = cset(cset(cm(2), 0, 1, 1), 1, 0, 1), SZ = cset(cset(cm(2), 0, 0, 1), 1, 1, -1);
const SY = cset(cset(cm(2), 0, 1, 0, -1), 1, 0, 0, 1), I2 = eye(2);

function lindbladRhs(rho, H, ops) {
  // ops: [{L, Ld, LdL, g}]
  const out = cm(rho.n);
  const Hr = cmul(H, rho), rH = cmul(rho, H);
  for (let k = 0; k < out.re.length; k++) { out.re[k] = Hr.im[k] - rH.im[k]; out.im[k] = -(Hr.re[k] - rH.re[k]); }
  for (const o of ops) {
    if (o.g === 0) continue;
    caxpy(out, cmul(cmul(o.L, rho), o.Ld), o.g);
    caxpy(out, cmul(o.LdL, rho), -0.5 * o.g);
    caxpy(out, cmul(rho, o.LdL), -0.5 * o.g);
  }
  return out;
}
function makeOps(list) { return list.map(([L, g]) => { const Ld = cdag(L); return { L, Ld, LdL: cmul(Ld, L), g }; }); }

function rk4(rho, H, ops, dt, rateFn, t) {
  // rateFn(t) optionally rescales op 0's rate (time-local non-Markovian rate)
  const at = (tt) => (rateFn ? ops.map((o, i) => (i === 0 ? { ...o, g: rateFn(tt) } : o)) : ops);
  const k1 = lindbladRhs(rho, H, at(t));
  const k2 = lindbladRhs(caxpy(ccopy(rho), k1, dt / 2), H, at(t + dt / 2));
  const k3 = lindbladRhs(caxpy(ccopy(rho), k2, dt / 2), H, at(t + dt / 2));
  const k4 = lindbladRhs(caxpy(ccopy(rho), k3, dt), H, at(t + dt));
  const out = ccopy(rho);
  caxpy(out, k1, dt / 6); caxpy(out, k2, dt / 3); caxpy(out, k3, dt / 3); caxpy(out, k4, dt / 6);
  return out;
}

// Hermitian eigenvalues via the real symmetric embedding [[A, -B], [B, A]] (each eigenvalue appears twice)
function jacobiSym(M, n) {
  const a = Float64Array.from(M);
  for (let sweep = 0; sweep < 60; sweep++) {
    let off = 0;
    for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) off += a[p * n + q] ** 2;
    if (off < 1e-30) break;
    for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) {
      const apq = a[p * n + q];
      if (Math.abs(apq) < 1e-300) continue;
      const th = (a[q * n + q] - a[p * n + p]) / (2 * apq);
      const t = Math.sign(th || 1) / (Math.abs(th) + Math.sqrt(th * th + 1));
      const c = 1 / Math.sqrt(t * t + 1), s = t * c;
      for (let k = 0; k < n; k++) {
        const akp = a[k * n + p], akq = a[k * n + q];
        a[k * n + p] = c * akp - s * akq; a[k * n + q] = s * akp + c * akq;
      }
      for (let k = 0; k < n; k++) {
        const apk = a[p * n + k], aqk = a[q * n + k];
        a[p * n + k] = c * apk - s * aqk; a[q * n + k] = s * apk + c * aqk;
      }
    }
  }
  const ev = []; for (let k = 0; k < n; k++) ev.push(a[k * n + k]);
  return ev.sort((x, y) => x - y);
}
function hermEig(A) {
  const n = A.n, m = 2 * n, M = new Float64Array(m * m);
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
    const r = 0.5 * (A.re[i * n + j] + A.re[j * n + i]), im = 0.5 * (A.im[i * n + j] - A.im[j * n + i]);
    M[i * m + j] = r; M[(i + n) * m + j + n] = r; M[i * m + j + n] = -im; M[(i + n) * m + j] = im;
  }
  const e = jacobiSym(M, m), out = [];
  for (let k = 0; k < m; k += 2) out.push(0.5 * (e[k] + e[k + 1]));
  return out;
}

function purity(r) { return ctrace(cmul(r, r))[0]; }
function entropyOrNaN(r) {
  const ev = hermEig(r);
  if (ev[0] < -1e-9) return NaN;  // not a density matrix: reported, not repaired
  return -ev.filter((x) => x > 1e-15).reduce((s, x) => s + x * Math.log(x), 0);
}
function bloch(r) { return [2 * r.re[1], -2 * r.im[1], r.re[0] - r.re[3]]; }  // <X> = 2 Re rho01, <Y> = -2 Im rho01 ... rho01 = (x - i y)/2
function concurrenceX(r) {
  // exact for X-shaped two-qubit states (nonzero only on diagonal and anti-diagonal), which local damping and
  // dephasing preserve: C = 2 max(0, |r03| - sqrt(r11 r22), |r12| - sqrt(r00 r33))
  const g = (i, j) => Math.hypot(r.re[i * 4 + j], r.im[i * 4 + j]);
  const d = (i) => Math.max(r.re[i * 4 + i], 0);
  return 2 * Math.max(0, g(0, 3) - Math.sqrt(d(1) * d(2)), g(1, 2) - Math.sqrt(d(0) * d(3)));
}
function partialTraceB(r) {  // 4x4 -> 2x2 keeping qubit A
  const out = cm(2);
  for (let i = 0; i < 2; i++) for (let k = 0; k < 2; k++) for (let j = 0; j < 2; j++) {
    out.re[i * 2 + k] += r.re[(2 * i + j) * 4 + 2 * k + j]; out.im[i * 2 + k] += r.im[(2 * i + j) * 4 + 2 * k + j];
  }
  return out;
}

// Lorentzian reservoir: exact amplitude G(t) and time-local rate gamma(t) (src/nonmarkov.py)
function Gnm(t, g0, lam) {
  const disc = lam * lam - 2 * g0 * lam;
  if (Math.abs(disc) < 1e-12) return Math.exp(-lam * t / 2) * (1 + lam * t / 2);
  if (disc > 0) { const d = Math.sqrt(disc); return 0.5 * (1 + lam / d) * Math.exp(-(lam - d) * t / 2) + 0.5 * (1 - lam / d) * Math.exp(-(lam + d) * t / 2); }
  const w = Math.sqrt(-disc); return Math.exp(-lam * t / 2) * (Math.cos(w * t / 2) + (lam / w) * Math.sin(w * t / 2));
}
function rateNm(t, g0, lam) { const h = 1e-6 * Math.max(1, t); return -2 * (Gnm(t + h, g0, lam) - Gnm(t - h, g0, lam)) / (2 * h) / Gnm(t, g0, lam); }

function choiMinEig(propagate) {
  // propagate(X) evolves an arbitrary 2x2 operator with the same (linear) dynamics
  const C = cm(4);
  for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) {
    const E = cset(cm(2), i, j, 1), out = propagate(E);
    for (let k = 0; k < 2; k++) for (let l = 0; l < 2; l++) {
      C.re[(2 * i + k) * 4 + 2 * j + l] = out.re[k * 2 + l]; C.im[(2 * i + k) * 4 + 2 * j + l] = out.im[k * 2 + l];
    }
  }
  return hermEig(C)[0];
}

if (typeof module !== "undefined") module.exports = { cm, cset, cmul, cdag, ckron, ctrace, eye, SM, SX, SY, SZ, I2, makeOps, rk4,
  hermEig, purity, entropyOrNaN, bloch, concurrenceX, partialTraceB, Gnm, rateNm, choiMinEig, lindbladRhs };
