// hod-worker.js — populate simulated halos with an HOD and measure xi(r).
// Messages in:  {type:'halos', z, x, y, zc, lgM, L, Om}   (Float32Arrays, full box)
//               {type:'run', id, z, p, slab:[z0,z1]}
// Messages out: {type:'mock', id, ...}  then  {type:'xi', id, ...}

const cats = {};
let pending = null, busy = false;

function rng(seed) {
  let s = seed >>> 0 || 1;
  return () => { s ^= s << 13; s >>>= 0; s ^= s >> 17; s ^= s << 5; s >>>= 0; return (s + 0.5) / 4294967296; };
}
function erf(x) {
  const s = x < 0 ? -1 : 1; x = Math.abs(x);
  const t = 1 / (1 + 0.3275911 * x);
  return s * (1 - ((((1.061405429 * t - 1.453152027) * t + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x));
}
function poisson(mu, r) {
  if (mu <= 0) return 0;
  if (mu > 40) { const g = Math.sqrt(-2 * Math.log(r())) * Math.cos(2 * Math.PI * r()); return Math.max(0, Math.round(mu + Math.sqrt(mu) * g)); }
  const Lm = Math.exp(-mu); let k = 0, p = 1;
  do { k++; p *= r(); } while (p > Lm);
  return k - 1;
}
const mu = (x) => Math.log(1 + x) - x / (1 + x);
function nfwR(c, u) {           // x = r/rs with m(x) = u m(c)
  const t = u * mu(c); let lo = 0, hi = c;
  for (let i = 0; i < 28; i++) { const m = 0.5 * (lo + hi); if (mu(m) < t) lo = m; else hi = m; }
  return 0.5 * (lo + hi);
}

self.onmessage = (e) => {
  const d = e.data;
  if (d.type === 'halos') { cats[d.z] = d; return; }
  if (d.type === 'run') { pending = d; if (!busy) loop(); }
};

async function loop() {
  busy = true;
  while (pending) {
    const job = pending; pending = null;
    const res = populate(job);
    if (!res) continue;
    self.postMessage(res.msg, res.transfer);
    await new Promise((r) => setTimeout(r, 0));
    if (pending) continue;               // newer request: skip the slow part
    self.postMessage(measureXi(res.gx, res.gy, res.gz, res.n, cats[job.z].L, job.id));
  }
  busy = false;
}

function populate({ id, z, p, slab }) {
  const C = cats[z]; if (!C) return null;
  const L = C.L, n = C.lgM.length, Om = C.Om;
  const M0 = Math.pow(10, p.lgM0), M1 = Math.pow(10, p.lgM1);
  const cap = 400000;
  const gx = new Float32Array(cap), gy = new Float32Array(cap), gz = new Float32Array(cap);
  const isSat = new Uint8Array(cap);
  let ng = 0, ns = 0;
  // measured occupation in mass bins
  const nb = 30, b0 = 10.5, bw = 0.15;
  const hN = new Float64Array(nb), hC = new Float64Array(nb), hS = new Float64Array(nb);
  const slabList = [];
  const conc = (M) => 10.14 * Math.pow(M / 2e12, -0.081) * Math.pow(1 + z, -1.01);
  for (let i = 0; i < n && ng < cap - 2000; i++) {
    const lg = C.lgM[i];
    const r = rng(i * 2654435761 + 1013904223 * (1 + Math.round(z * 10)));
    const pc = 0.5 * (1 + erf((lg - p.lgMmin) / p.sigma));
    const hasC = r() < pc;
    let nsat = 0;
    if (hasC) {
      const M = Math.pow(10, lg);
      const lam = M > M0 ? Math.pow((M - M0) / M1, p.alpha) : 0;
      nsat = poisson(lam, r);
      gx[ng] = C.x[i]; gy[ng] = C.y[i]; gz[ng] = C.zc[i]; isSat[ng] = 0; ng++;
      if (nsat) {
        const R = Math.cbrt((3 * M) / (4 * Math.PI * 200 * Om * 2.775e11)), c = conc(M), rs = R / c;
        for (let k = 0; k < nsat; k++) {
          const rr = nfwR(c, r()) * rs, ct = 2 * r() - 1, ph = 2 * Math.PI * r(), st = Math.sqrt(1 - ct * ct);
          gx[ng] = (C.x[i] + rr * st * Math.cos(ph) + L) % L;
          gy[ng] = (C.y[i] + rr * st * Math.sin(ph) + L) % L;
          gz[ng] = (C.zc[i] + rr * ct + L) % L;
          isSat[ng] = 1; ng++; ns++;
        }
      }
    }
    const bi = Math.floor((lg - b0) / bw);
    if (bi >= 0 && bi < nb) { hN[bi]++; hC[bi] += hasC ? 1 : 0; hS[bi] += nsat; }
  }
  // galaxies in the display slab
  const sl = [];
  for (let i = 0; i < ng; i++) if (gz[i] >= slab[0] && gz[i] < slab[1]) sl.push(i);
  const disp = new Float32Array(sl.length * 3);
  sl.forEach((g, k) => { disp[3 * k] = gx[g]; disp[3 * k + 1] = gy[g]; disp[3 * k + 2] = isSat[g]; });
  const occ = [];
  for (let b = 0; b < nb; b++) if (hN[b] >= 3) occ.push([b0 + (b + 0.5) * bw, hC[b] / hN[b], hS[b] / hN[b], hN[b]]);
  return {
    msg: { type: 'mock', id, ng, ns, nd: ng / (L * L * L), disp, occ }, transfer: [disp.buffer],
    gx, gy, gz, n: ng,
  };
}

// xi(r) by pair counts in the periodic box with analytic randoms.
// Small scales (r < 5): all galaxies. Large scales: a random subsample of at most 12k.
const RB = []; for (let i = 0; i <= 18; i++) RB.push(0.1 * Math.pow(250, i / 18)); // 0.1 .. 25
function counts(x, y, z, idx, L, rmax, bins) {
  const N = idx.length, nc = Math.max(1, Math.floor(L / rmax)), cs = L / nc;
  const head = new Int32Array(nc * nc * nc).fill(-1), next = new Int32Array(N);
  const cx = new Int32Array(N), cy = new Int32Array(N), cz = new Int32Array(N);
  for (let k = 0; k < N; k++) {
    const i = idx[k];
    cx[k] = Math.min(nc - 1, Math.floor(x[i] / cs)); cy[k] = Math.min(nc - 1, Math.floor(y[i] / cs)); cz[k] = Math.min(nc - 1, Math.floor(z[i] / cs));
    const c = (cx[k] * nc + cy[k]) * nc + cz[k]; next[k] = head[c]; head[c] = k;
  }
  const nb = bins.length - 1, dd = new Float64Array(nb);
  const lr0 = Math.log(bins[0]), dlr = (Math.log(bins[nb]) - lr0) / nb;
  const r2max = rmax * rmax, r2min = bins[0] * bins[0], half = L / 2;
  const span = nc >= 3 ? 1 : 0;
  for (let k = 0; k < N; k++) {
    const i = idx[k], xi = x[i], yi = y[i], zi = z[i];
    for (let a = -span; a <= span; a++) for (let b = -span; b <= span; b++) for (let c = -span; c <= span; c++) {
      const ca = (cx[k] + a + nc) % nc, cb = (cy[k] + b + nc) % nc, cc = (cz[k] + c + nc) % nc;
      for (let q = head[(ca * nc + cb) * nc + cc]; q >= 0; q = next[q]) {
        if (q <= k) continue;
        const j = idx[q];
        let dx = x[j] - xi, dy = y[j] - yi, dz = z[j] - zi;
        if (dx > half) dx -= L; else if (dx < -half) dx += L;
        if (dy > half) dy -= L; else if (dy < -half) dy += L;
        if (dz > half) dz -= L; else if (dz < -half) dz += L;
        const r2 = dx * dx + dy * dy + dz * dz;
        if (r2 >= r2max || r2 < r2min) continue;
        const bi = Math.floor((0.5 * Math.log(r2) - lr0) / dlr);
        if (bi >= 0 && bi < nb) dd[bi] += 1;
      }
    }
  }
  return dd;
}
function measureXi(x, y, z, n, L, id) {
  const t0 = performance.now();
  const V = L * L * L, nb = RB.length - 1;
  const xi = new Array(nb).fill(null), err = new Array(nb).fill(null);
  const split = RB.findIndex((r) => r >= 5);
  const all = new Int32Array(n); for (let i = 0; i < n; i++) all[i] = i;
  const fill = (dd, N, lo, hi) => {
    for (let b = lo; b < hi; b++) {
      const rr = 0.5 * N * (N - 1) / V * (4 / 3) * Math.PI * (RB[b + 1] ** 3 - RB[b] ** 3);
      if (dd[b] < 4) continue;
      xi[b] = dd[b] / rr - 1;
      err[b] = (1 + xi[b]) / Math.sqrt(dd[b]);
    }
  };
  if (n > 1) {
    const small = counts(x, y, z, all, L, RB[split], RB.slice(0, split + 1));
    fill(small, n, 0, split);
    let sub = all;
    if (n > 12000) {
      const r = rng(12345); sub = new Int32Array(12000);
      for (let i = 0; i < 12000; i++) sub[i] = Math.floor(r() * n);
      sub = Int32Array.from(new Set(sub));
    }
    const ddL = counts(x, y, z, sub, L, RB[nb], RB);
    fill(ddL, sub.length, split, nb);
  }
  const rc = RB.slice(0, nb).map((r, i) => Math.sqrt(r * RB[i + 1]));
  return { type: 'xi', id, r: rc, xi, err, ms: performance.now() - t0 };
}
