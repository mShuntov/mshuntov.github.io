// halomodel.js — flat-LCDM background, linear growth, and an analytic halo model
// for HOD clustering: Tinker+08 mass function (Delta = 200 m), Tinker+10 bias,
// NFW profiles with the Duffy+08 c(M, z) relation, Zheng+07 occupation.
// Units: h^-1 Mpc, h^-1 Msun, comoving.

export const RHO_CRIT = 2.775e11; // h^2 Msun Mpc^-3

export class Cosmo {
  constructor({ h = 0.6766, Om = 0.3111 } = {}) {
    this.h = h; this.Om = Om; this.OL = 1 - Om;
    this._D1 = this._Dunnorm(1);
  }
  E(a) { return Math.sqrt(this.Om / (a * a * a) + this.OL); }
  // cosmic time [Gyr] at redshift z (exact for flat LCDM without radiation)
  age(z) {
    const a = 1 / (1 + z), tH = 9.7779 / this.h;
    return (2 / (3 * Math.sqrt(this.OL))) * Math.asinh(Math.sqrt(this.OL / this.Om) * Math.pow(a, 1.5)) * tH;
  }
  lookback(z) { return this.age(0) - this.age(z); }
  _Dunnorm(a) {
    // D(a) = 5/2 Om E(a) int_0^a da' / (a' E(a'))^3, Simpson in a
    const n = 400; let s = 0;
    for (let i = 0; i <= n; i++) {
      const x = Math.max(1e-6, (a * i) / n), w = i === 0 || i === n ? 1 : i % 2 ? 4 : 2;
      s += w / Math.pow(x * this.E(x), 3);
    }
    return 2.5 * this.Om * this.E(a) * s * (a / n) / 3;
  }
  growth(z) { return this._Dunnorm(1 / (1 + z)) / this._D1; }
  Omz(z) { const a = 1 / (1 + z); return this.Om / (a * a * a) / Math.pow(this.E(a), 2); }
}

// ---------------------------------------------------------------- special functions
export function erf(x) {
  const s = x < 0 ? -1 : 1; x = Math.abs(x);
  const t = 1 / (1 + 0.3275911 * x);
  const y = 1 - ((((1.061405429 * t - 1.453152027) * t + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x);
  return s * y;
}
// sine and cosine integrals (series below 4, rational auxiliary functions above)
function SiCi(x) {
  if (x < 4) {
    let si = 0, ci = 0, term = x, x2 = x * x;
    for (let n = 0; n < 30; n++) {               // Si = sum (-1)^n x^(2n+1)/((2n+1)(2n+1)!)
      si += term / (2 * n + 1);
      term *= -x2 / ((2 * n + 2) * (2 * n + 3));
      if (Math.abs(term) < 1e-16) break;
    }
    term = -x2 / 2;                               // Ci = g + ln x + sum (-1)^n x^(2n)/(2n (2n)!)
    let sum = 0;
    for (let n = 1; n < 30; n++) {
      sum += term / (2 * n);
      term *= -x2 / ((2 * n + 1) * (2 * n + 2));
      if (Math.abs(term) < 1e-16) break;
    }
    ci = 0.5772156649015329 + Math.log(x) + sum;
    return [si, ci];
  }
  const x2 = x * x, x4 = x2 * x2;
  const f = (x4 + 7.241163 * x2 + 2.463936) / (x4 + 9.06858 * x2 + 7.157433) / x;
  const g = (x4 + 7.547478 * x2 + 1.564072) / (x4 + 12.723684 * x2 + 15.723606) / x2;
  const s = Math.sin(x), c = Math.cos(x);
  return [Math.PI / 2 - f * c - g * s, f * s - g * c];
}

// ---------------------------------------------------------------- halo model
export class HaloModel {
  // pk: {k: [...], P: [...]} linear P(k) at z = 0
  constructor(cosmo, pk, z) {
    this.c = cosmo; this.z = z;
    this.D = cosmo.growth(z);
    this.rhom = cosmo.Om * RHO_CRIT;
    const nk = pk.k.length;
    this.lk0 = Float64Array.from(pk.k, Math.log);
    this.lp0 = Float64Array.from(pk.P, (p) => Math.log(p * this.D * this.D));
    // mass grid
    this.nM = 161;
    this.lgM = new Float64Array(this.nM);
    for (let i = 0; i < this.nM; i++) this.lgM[i] = 10 + (6 * i) / (this.nM - 1);
    this.dlnM = (6 / (this.nM - 1)) * Math.LN10;
    // sigma(M, z) via top-hat
    const sig = new Float64Array(this.nM);
    for (let i = 0; i < this.nM; i++) {
      const M = Math.pow(10, this.lgM[i]);
      const R = Math.cbrt((3 * M) / (4 * Math.PI * this.rhom));
      let s = 0;
      for (let j = 1; j < nk; j++) {
        const f = (jj) => {
          const k = Math.exp(this.lk0[jj]), x = k * R;
          const W = x < 1e-3 ? 1 - x * x / 10 : (3 * (Math.sin(x) - x * Math.cos(x))) / (x * x * x);
          return Math.exp(this.lp0[jj]) * W * W * k * k * k;
        };
        s += 0.5 * (f(j) + f(j - 1)) * (this.lk0[j] - this.lk0[j - 1]);
      }
      sig[i] = Math.sqrt(s / (2 * Math.PI * Math.PI));
    }
    this.sigma = sig;
    // Tinker+08 dn/dlnM (Delta = 200 m) and Tinker+10 bias
    const Delta = 200, zz = z;
    const alpha = Math.pow(10, -Math.pow(0.75 / Math.log10(Delta / 75), 1.2));
    const A = 0.186 * Math.pow(1 + zz, -0.14), a = 1.47 * Math.pow(1 + zz, -0.06);
    const b = 2.57 * Math.pow(1 + zz, -alpha), cc = 1.19;
    const y = Math.log10(Delta), ex = Math.exp(-Math.pow(4 / y, 4));
    const bA = 1 + 0.24 * y * ex, ba = 0.44 * y - 0.88, bB = 0.183, bb = 1.5;
    const bC = 0.019 + 0.107 * y + 0.19 * ex, bc = 2.4, dc = 1.686;
    this.dndlnM = new Float64Array(this.nM);
    this.bias = new Float64Array(this.nM);
    for (let i = 0; i < this.nM; i++) {
      const s = sig[i];
      const ip = Math.min(this.nM - 1, i + 1), im = Math.max(0, i - 1);
      const dlns = (Math.log(sig[ip]) - Math.log(sig[im])) / ((this.lgM[ip] - this.lgM[im]) * Math.LN10);
      const f = A * (Math.pow(s / b, -a) + 1) * Math.exp(-cc / (s * s));
      const M = Math.pow(10, this.lgM[i]);
      this.dndlnM[i] = (f * this.rhom / M) * Math.abs(dlns);
      const nu = dc / s;
      this.bias[i] = 1 - (bA * Math.pow(nu, ba)) / (Math.pow(nu, ba) + Math.pow(dc, ba)) + bB * Math.pow(nu, bb) + bC * Math.pow(nu, bc);
    }
    // k grid for the model and NFW Fourier profiles
    this.nk = 140;
    this.lk = new Float64Array(this.nk);
    for (let j = 0; j < this.nk; j++) this.lk[j] = Math.log(1e-3) + (Math.log(300 / 1e-3) * j) / (this.nk - 1);
    this.plin = Float64Array.from(this.lk, (l) => this.Plin(Math.exp(l)));
    this.u = new Float64Array(this.nM * this.nk);
    this.conc = new Float64Array(this.nM);
    this.R200 = new Float64Array(this.nM);
    for (let i = 0; i < this.nM; i++) {
      const M = Math.pow(10, this.lgM[i]);
      const c = HaloModel.concentration(M, z);
      const R = HaloModel.R200m(M, cosmo.Om);
      this.conc[i] = c; this.R200[i] = R;
      const rs = R / c, mc = Math.log(1 + c) - c / (1 + c);
      for (let j = 0; j < this.nk; j++) {
        const k = Math.exp(this.lk[j]), x = k * rs;
        let u;
        if (x < 1e-3) u = 1;
        else {
          const [si1, ci1] = SiCi((1 + c) * x), [si0, ci0] = SiCi(x);
          u = (Math.sin(x) * (si1 - si0) - Math.sin(c * x) / ((1 + c) * x) + Math.cos(x) * (ci1 - ci0)) / mc;
        }
        this.u[i * this.nk + j] = u;
      }
    }
  }
  static concentration(M, z) { return 10.14 * Math.pow(M / 2e12, -0.081) * Math.pow(1 + z, -1.01); } // Duffy+08, 200m
  static R200m(M, Om) { return Math.cbrt((3 * M) / (4 * Math.PI * 200 * Om * RHO_CRIT)); }

  Plin(k) {
    const l = Math.log(k), lk = this.lk0, n = lk.length;
    if (l <= lk[0]) return Math.exp(this.lp0[0]) * k / Math.exp(lk[0]);
    if (l >= lk[n - 1]) return Math.exp(this.lp0[n - 1] + (-3) * (l - lk[n - 1]));
    let lo = 0, hi = n - 1;
    while (hi - lo > 1) { const m = (lo + hi) >> 1; if (lk[m] > l) hi = m; else lo = m; }
    const t = (l - lk[lo]) / (lk[hi] - lk[lo]);
    return Math.exp(this.lp0[lo] * (1 - t) + this.lp0[hi] * t);
  }

  static Ncen(lgM, p) { return 0.5 * (1 + erf((lgM - p.lgMmin) / p.sigma)); }
  // satellites per central: lambda(M) = ((M - M0)/M1)^alpha
  static lam(lgM, p) {
    const d = Math.pow(10, lgM) - Math.pow(10, p.lgM0);
    return d > 0 ? Math.pow(d / Math.pow(10, p.lgM1), p.alpha) : 0;
  }

  // Full prediction for a Zheng+07 HOD
  predict(p, rr) {
    const nM = this.nM, nk = this.nk;
    let ng = 0, ns = 0, bsum = 0, msum = 0;
    const Nc = new Float64Array(nM), lam = new Float64Array(nM), w = new Float64Array(nM);
    for (let i = 0; i < nM; i++) {
      Nc[i] = HaloModel.Ncen(this.lgM[i], p);
      lam[i] = HaloModel.lam(this.lgM[i], p);
      w[i] = this.dndlnM[i] * this.dlnM;
      const N = Nc[i] * (1 + lam[i]);
      ng += w[i] * N; ns += w[i] * Nc[i] * lam[i];
      bsum += w[i] * N * this.bias[i];
      msum += w[i] * N * this.lgM[i];
    }
    const P1 = new Float64Array(nk), P2 = new Float64Array(nk);
    for (let j = 0; j < nk; j++) {
      let s1 = 0, s2 = 0;
      for (let i = 0; i < nM; i++) {
        if (Nc[i] < 1e-12) continue;
        const u = this.u[i * nk + j];
        s1 += w[i] * Nc[i] * (2 * lam[i] * u + lam[i] * lam[i] * u * u);
        s2 += w[i] * this.bias[i] * Nc[i] * (1 + lam[i] * u);
      }
      P1[j] = s1 / (ng * ng);
      P2[j] = this.plin[j] * (s2 / ng) * (s2 / ng);
    }
    const xi1 = hankel(this.lk, P1, rr), xi2 = hankel(this.lk, P2, rr);
    return {
      ng, fsat: ns / ng, beff: bsum / ng, lgMeff: msum / ng,
      Nc, lam, xi1h: xi1, xi2h: xi2, xi: xi1.map((v, i) => v + xi2[i]),
    };
  }
  // matter correlation function in linear theory (reference)
  xiLin(rr) { return hankel(this.lk, this.plin, rr); }
}

// xi(r) = 1/(2 pi^2) int k^3 P(k) sinc(kr) dlnk, with a per-r k-cutoff and taper
export function hankel(lk, P, rr) {
  const n = lk.length, lP = new Float64Array(n);
  for (let j = 0; j < n; j++) lP[j] = Math.log(Math.max(P[j], 1e-300));
  const l0 = lk[0], dl = lk[1] - lk[0];
  const interp = (l) => {
    const t = (l - l0) / dl, i = Math.min(n - 2, Math.max(0, Math.floor(t))), f = t - i;
    return Math.exp(lP[i] * (1 - f) + lP[i + 1] * f);
  };
  return rr.map((r) => {
    const kmax = Math.min(Math.exp(lk[n - 1]), 400 / r);
    const la = lk[0], lb = Math.log(kmax);
    const step = Math.min(0.02, 0.3 / (kmax * r));
    const m = Math.ceil((lb - la) / step);
    const h = (lb - la) / m, taper0 = lb - 0.25 * (lb - la) * 0.4;
    let s = 0;
    for (let i = 0; i <= m; i++) {
      const l = la + i * h, k = Math.exp(l), x = k * r;
      let f = k * k * k * interp(l) * (x < 1e-4 ? 1 : Math.sin(x) / x);
      if (l > taper0) f *= 0.5 * (1 + Math.cos((Math.PI * (l - taper0)) / (lb - taper0)));
      s += (i === 0 || i === m ? 0.5 : 1) * f;
    }
    return (s * h) / (2 * Math.PI * Math.PI);
  });
}
