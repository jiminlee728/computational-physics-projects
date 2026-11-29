// Schwarzschild geodesics: numerical core for the interactive lab (browser and Node). G = c = 1.
// Same conventions as src/geodesics.py; verified against Python by validation/js_core_check.js.
(function (root) {
  "use strict";

  // geodesic equation in the equatorial plane; y = [t, r, phi, ut, ur, uphi]
  function rhs(y, m) {
    const r = y[1], ut = y[3], ur = y[4], up = y[5], f = 1 - 2 * m / r;
    return [ut, ur, up, -2 * m / (r * r * f) * ut * ur,
      -(m * f / (r * r) * ut * ut - m / (r * r * f) * ur * ur - (r - 2 * m) * up * up), -2 / r * ur * up];
  }

  function rk4Step(y, m, h) {
    const k1 = rhs(y, m), y2 = y.map((v, i) => v + 0.5 * h * k1[i]);
    const k2 = rhs(y2, m), y3 = y.map((v, i) => v + 0.5 * h * k2[i]);
    const k3 = rhs(y3, m), y4 = y.map((v, i) => v + h * k3[i]);
    const k4 = rhs(y4, m);
    return y.map((v, i) => v + h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]));
  }

  // integrate with a step proportional to r^1.5 (orbital time scale) until lamMax, r < rMin or r > rMax
  function trace(y0, m, lamMax, opts) {
    const o = Object.assign({ eps: 0.01, rMin: 2.001 * m, rMax: 1e9, maxSteps: 400000 }, opts || {});
    let y = y0.slice(), lam = 0, n = 0;
    const out = [y.slice()];
    while (lam < lamMax && n++ < o.maxSteps) {
      const h = Math.min(o.eps * Math.pow(y[1], 1.5) / Math.sqrt(m), lamMax - lam);
      y = rk4Step(y, m, h); lam += h;
      out.push(y.slice());
      if (y[1] < o.rMin) return { path: out, end: "captured" };
      if (y[1] > o.rMax) return { path: out, end: "escaped" };
    }
    return { path: out, end: "time" };
  }

  function norm(y, m) {
    const f = 1 - 2 * m / y[1];
    return -f * y[3] * y[3] + y[4] * y[4] / f + y[1] * y[1] * y[5] * y[5];
  }

  function boundOrbit(rp, ra, m) {
    const fp = 1 - 2 * m / rp, fa = 1 - 2 * m / ra;
    const l2 = (fa - fp) / (fp / (rp * rp) - fa / (ra * ra));
    return { E: Math.sqrt(fp * (1 + l2 / (rp * rp))), L: Math.sqrt(l2) };
  }

  function startAtApoapsis(rp, ra, m) {
    const o = boundOrbit(rp, ra, m);
    return [0, ra, 0, o.E / (1 - 2 * m / ra), 0, o.L / (ra * ra)];
  }

  function nullState(r0, b, m) {
    const f = 1 - 2 * m / r0;
    return [0, r0, 0, 1 / f, -Math.sqrt(Math.max(1 - f * b * b / (r0 * r0), 0)), b / (r0 * r0)];
  }

  // complete elliptic integral K(m = k^2) by the arithmetic-geometric mean
  function ellipK(mm) {
    let a = 1, g = Math.sqrt(1 - mm);
    for (let i = 0; i < 40 && Math.abs(a - g) > 1e-16 * a; i++) { const an = 0.5 * (a + g); g = Math.sqrt(a * g); a = an; }
    return Math.PI / (2 * a);
  }

  // Carlson's symmetric integral R_F (duplication), F(phi, k) = sin(phi) R_F(cos^2, 1 - k^2 sin^2, 1)
  function carlsonRF(x, y, z) {
    for (let i = 0; i < 100; i++) {
      const sx = Math.sqrt(x), sy = Math.sqrt(y), sz = Math.sqrt(z), l = sx * sy + sx * sz + sy * sz;
      x = 0.25 * (x + l); y = 0.25 * (y + l); z = 0.25 * (z + l);
      const mu = (x + y + z) / 3, dx = 1 - x / mu, dy = 1 - y / mu, dz = 1 - z / mu;
      if (Math.max(Math.abs(dx), Math.abs(dy), Math.abs(dz)) < 1e-4) {
        const e2 = dx * dy - dz * dz, e3 = dx * dy * dz;
        return (1 - e2 / 10 + e3 / 14 + e2 * e2 / 24 - 3 * e2 * e3 / 44) / Math.sqrt(mu);
      }
    }
    return NaN;
  }

  function ellipF(phi, mm) {
    const s = Math.sin(phi), c = Math.cos(phi);
    return s * carlsonRF(c * c, 1 - mm * s * s, 1);
  }

  function precession(rp, ra, m) {
    const up = 1 / rp, ua = 1 / ra, u3 = 1 / (2 * m) - up - ua;
    return 4 * ellipK((up - ua) / (u3 - ua)) / Math.sqrt(2 * m * (u3 - ua)) - 2 * Math.PI;
  }

  // roots u1 < 0 < u0 < u2 of 2M u^3 - u^2 + 1/b^2 (trigonometric solution of the cubic, then Newton polish)
  function photonRoots(b, m) {
    const a = -1 / (2 * m), c = 1 / (2 * m * b * b);           // u^3 + a u^2 + c = 0
    const p = -a * a / 3, q = 2 * a * a * a / 27 + c, shift = -a / 3;
    const rr = 2 * Math.sqrt(-p / 3), th = Math.acos(Math.max(-1, Math.min(1, 3 * q / (p * rr))));
    const roots = [0, 1, 2].map((k) => rr * Math.cos(th / 3 - 2 * Math.PI * k / 3) + shift).sort((x, y) => x - y);
    return roots.map((x) => { for (let i = 0; i < 30; i++) { const fx = x * x * x + a * x * x + c; x -= fx / (3 * x * x + 2 * a * x); } return x; });
  }

  function phiIntegral(b, m, uFrom) {
    const [u1, u0, u2] = photonRoots(b, m);
    const mm = (u0 - u1) / (u2 - u1), s2 = Math.min((u2 - u1) * (u0 - uFrom) / ((u0 - u1) * (u2 - uFrom)), 1);
    return 2 / Math.sqrt(2 * m * (u2 - u1)) * ellipF(Math.asin(Math.sqrt(s2)), mm);
  }

  function deflection(b, m) { return b <= 3 * Math.sqrt(3) * m ? NaN : 2 * phiIntegral(b, m, 0) - Math.PI; }

  function vEff(r, L, m) { return (1 - 2 * m / r) * (1 + L * L / (r * r)); }

  const api = { rhs, rk4Step, trace, norm, boundOrbit, startAtApoapsis, nullState, ellipK, ellipF, precession,
    photonRoots, phiIntegral, deflection, vEff };
  if (typeof module !== "undefined" && module.exports) module.exports = api; else Object.assign(root, api);
})(typeof window !== "undefined" ? window : this);
