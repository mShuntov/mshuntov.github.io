"""Extra web products: P_lin table, xi_mm(r), raw/calibrated HMF, essay clustering, SHMR data."""
import json
import os
import re
import sys

import numpy as np
from scipy.spatial import cKDTree


D = sys.argv[1]
OUT = os.path.join(D, "web")
L = 160.0
h = 0.6766
rng = np.random.default_rng(11)
meta = json.load(open(os.path.join(OUT, "meta.json")))
MP = meta["mp"]

# --- P_lin(k, z=0)
k, p = np.loadtxt(os.path.join(D, "pk_lin_z0.txt")).T
sel = np.unique(np.linspace(0, len(k) - 1, 260).astype(int))
pk = {"k": [float("%.5g" % x) for x in k[sel]], "P": [float("%.5g" % x) for x in p[sel]]}

# --- xi(r) helpers (periodic natural estimator with analytic RR)
RB = np.logspace(-1, np.log10(40), 22)
RC = np.sqrt(RB[1:] * RB[:-1])


def xi_auto(x):
    t = cKDTree(x, boxsize=L)
    dd = t.count_neighbors(t, RB, cumulative=True).astype(float)
    dd = np.diff(dd)
    n = len(x)
    rr = n * (n - 1) / L**3 * 4 / 3 * np.pi * np.diff(RB**3)
    return dd / rr - 1, dd


xi_mm = {}
for z in ("0.0", "1.0", "2.0"):
    pos = np.load(os.path.join(D, f"pos_z{z}.npy"))
    sub = pos[rng.choice(len(pos), min(400_000, len(pos)), replace=False)].astype(np.float64)
    del pos
    xi, _ = xi_auto(sub)
    xi_mm[z] = [float("%.4g" % v) for v in xi]
    print("xi_mm", z, xi[[0, 5, 10, 15, 20]], flush=True)

# --- HMF raw FoF vs calibrated at z=0
hz = np.load(os.path.join(D, "halos_z0_full.npy"))
lgM_cal, counts = hz[:, 3], hz[:, 4]
lgM_fof = np.log10(counts * MP)
mb = np.arange(11.0, 15.01, 0.2)
mc = 0.5 * (mb[1:] + mb[:-1])
nf = np.histogram(lgM_fof, mb)[0] / L**3 / 0.2
nc = np.histogram(lgM_cal, mb)[0] / L**3 / 0.2
hmf = {"lgM": mc.round(2).tolist(), "fof": [float("%.4g" % v) for v in nf],
       "cal": [float("%.4g" % v) for v in nc], "lgM_min_fof": float(np.log10(20 * MP))}

# --- SHMR data (Shuntov+2025)
rows = [l for l in open(sys.argv[2]) if not l.startswith("#")][1:]
bins = {}
for l in rows:
    lab = l.split('"')[1]
    v = list(map(float, l.split('"')[2].split()))
    bins.setdefault(lab, []).append(v)
shmr = []
for lab, v in bins.items():
    v = np.array(v)
    z0, z1 = map(float, re.findall(r"[\d.]+", lab))
    shmr.append({"label": lab.replace("<", "–").replace(" – z – ", "–"), "z0": z0, "z1": z1,
                 "lgMh": np.log10(v[:, 0]).round(3).tolist(),
                 "lgMs": np.log10(v[:, 1]).round(3).tolist(),
                 "lgMs16": np.log10(v[:, 2]).round(3).tolist(),
                 "lgMs84": np.log10(v[:, 3]).round(3).tolist()})


def shmr_ms(lgMh_msun, b):
    x, y = np.array(b["lgMh"]), np.array(b["lgMs"])
    out = np.interp(lgMh_msun, x, y)
    lo, hi = lgMh_msun < x[0], lgMh_msun > x[-1]
    s0 = (y[3] - y[0]) / (x[3] - x[0])
    s1 = (y[-1] - y[-4]) / (x[-1] - x[-4])
    out[lo] = y[0] + s0 * (lgMh_msun[lo] - x[0])
    out[hi] = y[-1] + s1 * (lgMh_msun[hi] - x[-1])
    return out


# --- essay clustering at z=0: centrals with M* from the lowest-z SHMR bin + 0.2 dex scatter
cen = hz[:, :3]
lgMs = shmr_ms(lgM_cal - np.log10(h), shmr[0]) + 0.2 * rng.standard_normal(len(hz))
clus = {"r": RC.round(4).tolist(), "xi_mm": xi_mm["0.0"], "gal": []}
for thr in (9.5, 10.0, 10.5, 11.0):
    m = lgMs > thr
    xi, dd = xi_auto(cen[m])
    good = dd > 5
    b = np.sqrt(np.clip(xi / np.array(xi_mm["0.0"]), 0, None))
    bl = float(np.median(b[(RC > 6) & (RC < 25)]))
    clus["gal"].append({"thr": thr, "n": int(m.sum()), "nd": float(m.sum() / L**3),
                        "xi": [float("%.4g" % v) if g else None for v, g in zip(xi, good)],
                        "bias": round(bl, 3)})
    print("gal", thr, m.sum(), "bias", bl, flush=True)

sim = {"meta": meta, "pk": pk, "r": RC.round(4).tolist(), "xi_mm": xi_mm, "hmf_z0": hmf, "clustering": clus}
json.dump(sim, open(os.path.join(OUT, "sim.json"), "w"), separators=(",", ":"))
json.dump(shmr, open(os.path.join(OUT, "shmr_shuntov25.json"), "w"), separators=(",", ":"))
print("done")
