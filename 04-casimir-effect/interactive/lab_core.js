// Casimir mode sums: numerical core for the interactive lab (browser and Node). hbar = c = 1.
// Same conventions as src/casimir.py (w = c (n + theta), multiplicity m); checked against Python by
// validation/js_core_check.js. Arithmetic: "double" (IEEE float64), "kahan" (float64 with compensated summation)
// or "single" (every operation rounded to float32 with Math.fround).
(function (root) {
  "use strict";

  function spectrum(a, bc) {
    if (bc === "dirichlet" || bc === "neumann") return { c: Math.PI / a, theta: 1, m: 1 };
    if (bc === "mixed") return { c: Math.PI / a, theta: 0.5, m: 1 };
    if (bc === "periodic") return { c: 2 * Math.PI / a, theta: 1, m: 2 };
    throw new Error("unknown bc " + bc);
  }

  const REG = {
    exp: { g: (u) => Math.exp(-u), dg: (u) => -Math.exp(-u), umax: 50 },
    gauss: { g: (u) => Math.exp(-u * u), dg: (u) => -2 * u * Math.exp(-u * u), umax: Math.sqrt(50) },
    sharp: { g: (u) => (u <= 1 ? 1 : 0), dg: null, umax: 1 },
  };

  function accumulator(prec) {
    const f = prec === "single" ? Math.fround : (x) => x;
    let s = 0, comp = 0;
    return {
      add(x) {
        x = f(x);
        if (prec === "kahan") { const y = x - comp, t = s + y; comp = (t - s) - y; s = t; } else s = f(s + x);
      },
      get value() { return s; },
      f,
    };
  }

  function nTerms(a, eps, bc, reg) {
    const { c, theta } = spectrum(a, bc);
    if (reg === "sharp") return Math.max(0, Math.floor(1 / (eps * c) - theta) + 1);
    return Math.ceil(REG[reg].umax / (eps * c)) + 2;
  }

  // (1/2) sum m w g(eps w), optionally truncated to nMax modes
  function modeSum(a, eps, bc, reg = "exp", prec = "double", nMax = null) {
    const { c, theta, m } = spectrum(a, bc), g = REG[reg].g, acc = accumulator(prec), f = acc.f;
    const n = nMax === null ? nTerms(a, eps, bc, reg) : nMax;
    for (let k = 0; k < n; k++) {
      const w = f(c * (k + theta));
      acc.add(f(0.5 * f(m * w)) * f(g(f(eps * w))));
    }
    return acc.value;
  }

  // J_g = int_0^inf (1/2) u g(u) du by composite Simpson on [0, umax] (computed, not inserted)
  function continuumIntegral(reg) {
    const g = REG[reg].g, U = REG[reg].umax, N = 20000, h = U / N;
    let s = 0;
    for (let i = 0; i <= N; i++) {
      const u = i * h, w = i === 0 || i === N ? 1 : i % 2 ? 4 : 2;
      s += w * 0.5 * u * g(u);
    }
    return s * h / 3;
  }
  const J = {};
  function jg(reg) { return J[reg] ?? (J[reg] = continuumIntegral(reg)); }

  function referenceEnergy(a, eps, bc, reg = "exp", prec = "double") {
    const { c, m } = spectrum(a, bc), f = prec === "single" ? Math.fround : (x) => x;
    return f(f(m / c) * f(jg(reg) / f(eps * eps)));
  }

  function energyDifference(a, eps, bc, reg = "exp", prec = "double", nMax = null) {
    const f = prec === "single" ? Math.fround : (x) => x;
    return f(modeSum(a, eps, bc, reg, prec, nMax) - referenceEnergy(a, eps, bc, reg, prec));
  }

  // F = (1/a) [ sum (1/2) m w (g + eps w g') + E_ref ]  (mode-by-mode derivative at fixed eps)
  function forceMode(a, eps, bc, reg = "exp") {
    if (!REG[reg].dg) return NaN;
    const { c, theta, m } = spectrum(a, bc), { g, dg } = REG[reg], n = nTerms(a, eps, bc, reg);
    let s = 0;
    for (let k = 0; k < n; k++) { const w = c * (k + theta), u = eps * w; s += 0.5 * m * w * (g(u) + u * dg(u)); }
    return (s + referenceEnergy(a, eps, bc, reg)) / a;
  }

  function forceFD(a, eps, bc, reg = "exp", h = 1e-3) {
    const e = [-2, -1, 1, 2].map((k) => energyDifference(a * (1 + k * h), eps, bc, reg));
    return -(e[0] - 8 * e[1] + 8 * e[2] - e[3]) / (12 * h * a);
  }

  function richardson(f, eps, levels = 3) {
    let row = [];
    for (let k = 0; k < levels; k++) row.push(f(eps / 2 ** k));
    for (let j = 1; j < levels; j++) {
      const r = 4 ** j;
      row = row.slice(0, -1).map((v, i) => (r * row[i + 1] - v) / (r - 1));
    }
    return row[0];
  }

  // Hurwitz zeta at s = -1: zeta(-1, theta) = -B_2(theta)/2 (analytic continuation, closed form)
  function zetaEnergy(a, bc) {
    const { c, theta, m } = spectrum(a, bc);
    return 0.5 * m * c * (-(theta * theta - theta + 1 / 6) / 2);
  }

  // Euler-Maclaurin: sum_{n>=0} F(n + theta) - int_0^inf F = -sum_k B_k(theta)/k! F^(k-1)(0),
  // F(x) = (1/2) m c x g(eps c x); derivatives at 0 from the Taylor series of x g(b x).
  const BERN = [1, -0.5, 1 / 6, 0, -1 / 30, 0, 1 / 42, 0, -1 / 30, 0, 5 / 66];
  function bernPoly(k, x) {
    let s = 0;
    for (let j = 0; j <= k; j++) s += binom(k, j) * BERN[j] * x ** (k - j);
    return s;
  }
  function binom(n, k) { let r = 1; for (let i = 1; i <= k; i++) r = r * (n - k + i) / i; return r; }
  function fact(n) { let r = 1; for (let i = 2; i <= n; i++) r *= i; return r; }
  function eulerMaclaurin(a, eps, bc, reg = "exp", order = 4) {
    const sp = spectrum(a, bc), th = bc === "mixed" ? 0.5 : 0, b = eps * sp.c, pre = 0.5 * sp.m * sp.c;
    const deriv = (j) => { // F^(j)(0)
      if (reg === "exp") return j === 0 ? 0 : pre * j * (-b) ** (j - 1);
      if (reg === "gauss") { if (j % 2 === 0) return 0; const q = (j - 1) / 2; return pre * (-b * b) ** q * fact(j) / fact(q); }
      return NaN;
    };
    const terms = [];
    for (let k = 1; k <= 2 * order; k++) {
      const B = bernPoly(k, th);
      if (Math.abs(B) < 1e-15) continue;
      terms.push({ k, value: -B / fact(k) * deriv(k - 1) });
    }
    return { terms, total: terms.reduce((s, t) => s + t.value, 0) };
  }

  // ideal plates: E/A = sum' (1/2pi) I(n pi/a), I(k) = e^{-eps k}(k^2/eps + 2k/eps^2 + 2/eps^3)
  function emInner(k, eps) { return Math.exp(-eps * k) * (k * k / eps + 2 * k / eps ** 2 + 2 / eps ** 3); }
  // (a/pi) int_0^inf I(k)/(2pi) dk; with u = eps k this is (a/pi)(1/2pi) K / eps^4, K = int e^-u (u^2 + 2u + 2) du
  // evaluated once by composite Simpson on [0, 60]
  let K = null;
  function emReference(a, eps) {
    if (K === null) {
      const N = 40000, h = 60 / N;
      let s = 0;
      for (let i = 0; i <= N; i++) { const u = i * h; s += (i === 0 || i === N ? 1 : i % 2 ? 4 : 2) * Math.exp(-u) * (u * u + 2 * u + 2); }
      K = s * h / 3;
    }
    return a / Math.PI * K / eps ** 4 / (2 * Math.PI);
  }
  function emEnergy(a, eps, prec = "double") {
    const acc = accumulator(prec), n = Math.ceil(50 / (eps * Math.PI / a)) + 2;
    for (let j = 0; j < n; j++) acc.add((j === 0 ? 0.5 : 1) * emInner(Math.PI * j / a, eps) / (2 * Math.PI));
    return acc.value - emReference(a, eps);
  }
  function emPressure(a, eps, prec = "double") {
    const acc = accumulator(prec), n = Math.ceil(50 / (eps * Math.PI / a)) + 2;
    for (let j = 1; j < n; j++) { const k = Math.PI * j / a; acc.add(k ** 3 * Math.exp(-eps * k) / (2 * Math.PI)); }
    return -(acc.value - emReference(a, eps)) / a;
  }

  function modeShape(x, a, n, bc) {
    const { c, theta } = spectrum(a, bc), k = c * (n + theta), A = Math.sqrt(2 / a);
    return bc === "neumann" || bc === "periodic" ? A * Math.cos(k * x) : A * Math.sin(k * x);
  }

  const ANALYTIC = { dirichlet: -Math.PI / 24, neumann: -Math.PI / 24, mixed: Math.PI / 48, periodic: -Math.PI / 6 };

  const api = { spectrum, nTerms, modeSum, continuumIntegral, referenceEnergy, energyDifference, forceMode, forceFD,
    richardson, zetaEnergy, eulerMaclaurin, emInner, emReference, emEnergy, emPressure, modeShape, ANALYTIC };
  if (typeof module !== "undefined" && module.exports) module.exports = api; else Object.assign(root, api);
})(typeof window !== "undefined" ? window : this);
