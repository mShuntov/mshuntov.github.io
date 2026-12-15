"""Post-process the PM run: FoF halos, mass calibration, web data products.

Outputs (in OUT/web):
  slab.bin       particle subsample in a slab, positions at every snapshot
  halos_slab.json  FoF halos in the slab at each snapshot (for the essay)
  halos_zX.bin   full-box halo catalogues (for the HOD sandbox)
  meta.json      box, cosmology, snapshot list, mass calibration info, xi_mm(r)
"""
import json
import os
import sys

import numba as nb
import numpy as np
from scipy.integrate import quad, simpson
from scipy.special import erf

D = sys.argv[1]
OUT = os.path.join(D, "web")
os.makedirs(OUT, exist_ok=True)
L, NP = 160.0, int(sys.argv[2])
h, Om = 0.6766, 0.3111
RHO_CRIT = 2.775e11  # h^2 Msun / Mpc^3
MP = Om * RHO_CRIT * L**3 / NP**3
SNAPS = [24.0, 10.0, 6.0, 4.0, 3.0, 2.0, 1.5, 1.0, 0.5, 0.0]
SLAB = (70.0, 90.0)  # along the 3rd axis, h^-1 Mpc
NSUB = int(sys.argv[3])
NMIN = 20
rng = np.random.default_rng(7)
print(f"particle mass {MP:.3e} h^-1 Msun")


# ------------------------------------------------------------------ FoF
@nb.njit
def find(par, i):
    r = i
    while par[r] != r:
        r = par[r]
    while par[i] != r:
        nxt = par[i]
        par[i] = r
        i = nxt
    return r


@nb.njit
def fof(pos, L, ll, ng):
    n = pos.shape[0]
    head = -np.ones(ng * ng * ng, np.int32)
    nxt = -np.ones(n, np.int32)
    ci = np.empty((n, 3), np.int32)
    for p in range(n):
        a = int(pos[p, 0] / L * ng) % ng
        b = int(pos[p, 1] / L * ng) % ng
        c = int(pos[p, 2] / L * ng) % ng
        ci[p, 0] = a; ci[p, 1] = b; ci[p, 2] = c
        cid = (a * ng + b) * ng + c
        nxt[p] = head[cid]
        head[cid] = p
    par = np.arange(n).astype(np.int32)
    ll2 = ll * ll
    half = 0.5 * L
    for p in range(n):
        rp = find(par, p)
        for da in range(-1, 2):
            for db in range(-1, 2):
                for dc in range(-1, 2):
                    a = (ci[p, 0] + da) % ng
                    b = (ci[p, 1] + db) % ng
                    c = (ci[p, 2] + dc) % ng
                    q = head[(a * ng + b) * ng + c]
                    while q >= 0:
                        if q > p:
                            dx = pos[q, 0] - pos[p, 0]
                            dy = pos[q, 1] - pos[p, 1]
                            dz = pos[q, 2] - pos[p, 2]
                            if dx > half: dx -= L
                            elif dx < -half: dx += L
                            if dy > half: dy -= L
                            elif dy < -half: dy += L
                            if dz > half: dz -= L
                            elif dz < -half: dz += L
                            if dx * dx + dy * dy + dz * dz < ll2:
                                rq = find(par, q)
                                if rq != rp:
                                    if rq < rp:
                                        par[rp] = rq
                                        rp = rq
                                    else:
                                        par[rq] = rp
                        q = nxt[q]
    for p in range(n):
        par[p] = find(par, p)
    return par


@nb.njit
def group_props(pos, lab_sorted, order, starts, counts, L):
    ng = starts.shape[0]
    cen = np.empty((ng, 3), np.float64)
    for g in range(ng):
        s = starts[g]
        p0 = order[s]
        sx = 0.0; sy = 0.0; sz = 0.0
        for k in range(counts[g]):
            p = order[s + k]
            d0 = pos[p, 0] - pos[p0, 0]
            d1 = pos[p, 1] - pos[p0, 1]
            d2 = pos[p, 2] - pos[p0, 2]
            d0 -= L * np.round(d0 / L)
            d1 -= L * np.round(d1 / L)
            d2 -= L * np.round(d2 / L)
            sx += d0; sy += d1; sz += d2
        c = counts[g]
        cen[g, 0] = (pos[p0, 0] + sx / c) % L
        cen[g, 1] = (pos[p0, 1] + sy / c) % L
        cen[g, 2] = (pos[p0, 2] + sz / c) % L
    return cen


def halos_at(pos):
    lab = fof(pos, L, 0.2 * L / NP, 640)
    order = np.argsort(lab, kind="stable").astype(np.int64)
    ls = lab[order]
    uniq, starts, counts = np.unique(ls, return_index=True, return_counts=True)
    keep = counts >= NMIN
    starts, counts = starts[keep], counts[keep]
    cen = group_props(pos, ls, order, starts, counts, L)
    return cen, counts


# ------------------------------------------------------------------ theory: sigma(M), Tinker08 HMF
kl, pl = np.loadtxt(os.path.join(D, "pk_lin_z0.txt")).T
E = lambda a: np.sqrt(Om / a**3 + 1 - Om)


def growth(z):
    a = 1 / (1 + z)
    f = lambda a: 2.5 * Om * E(a) * quad(lambda x: 1 / (x * E(x)) ** 3, 0, a)[0]
    return f(a) / f(1.0)


def sigma_M(M):
    R = (3 * M / (4 * np.pi * Om * RHO_CRIT)) ** (1 / 3)
    x = np.outer(R, kl)
    W = 3 * (np.sin(x) - x * np.cos(x)) / x**3
    return np.sqrt(simpson(pl * W**2 * kl**3 / (2 * np.pi**2), x=np.log(kl), axis=1))


def tinker08_dndlnM(M, z, delta=200.0):
    s = sigma_M(M) * growth(z)
    A0, a0, b0, c0 = 0.186, 1.47, 2.57, 1.19
    alpha = 10 ** (-((0.75 / np.log10(delta / 75)) ** 1.2))
    A = A0 * (1 + z) ** -0.14
    a = a0 * (1 + z) ** -0.06
    b = b0 * (1 + z) ** -alpha
    f = A * ((s / b) ** -a + 1) * np.exp(-c0 / s**2)
    lns = np.log(s)
    dlnsdlnM = np.gradient(lns, np.log(M))
    return f * Om * RHO_CRIT / M * np.abs(dlnsdlnM)


def calibrate(counts, z):
    """Rank-order FoF particle counts onto the Tinker+08 M200m mass function."""
    lM = np.linspace(10.0, 16.0, 600)
    M = 10**lM
    dn = tinker08_dndlnM(M, z)
    ncum = np.cumsum((dn * np.log(10) * (lM[1] - lM[0]))[::-1])[::-1]  # n(>M)
    Ncum = ncum * L**3
    # rank halos by count; random tie-breaking
    key = counts + rng.random(len(counts)) * 0.5
    rank = np.argsort(np.argsort(-key)) + 0.5  # 0.5 = number above, centred
    lgM = np.interp(np.log(rank), np.log(Ncum[::-1] + 1e-30), lM[::-1])
    return lgM


# ------------------------------------------------------------------ run
meta = {"L": L, "NP": NP, "mp": MP, "h": h, "Om": Om, "slab": SLAB, "snaps": SNAPS,
        "nsub": NSUB, "nmin": NMIN, "halo_mass": "M200m (FoF b=0.2 rank-matched to Tinker+08)"}

# particle subsample in the slab, chosen by z=0 position
p0 = np.load(os.path.join(D, "pos_z0.0.npy"))
inslab = np.where((p0[:, 2] >= SLAB[0]) & (p0[:, 2] < SLAB[1]))[0]
sub = np.sort(rng.choice(inslab, NSUB, replace=False))
del p0

slab_xy = []
halos_slab = {}
calib = {}
for z in SNAPS:
    pos = np.load(os.path.join(D, f"pos_z{z:.1f}.npy"))
    slab_xy.append(pos[sub, :2].astype(np.float64))
    if z <= 6.0:
        cen, counts = halos_at(pos)
        if len(counts) < 10:
            print(z, "too few halos", flush=True)
            continue
        lgM = calibrate(counts, z)
        lgF = np.log10(counts * MP)
        calib[str(z)] = {"n": int(len(counts)),
                         "lgM_fof_min": float(lgF.min()),
                         "lgM_cal_min": float(lgM.min()),
                         "median_offset_dex_low": float(np.median((lgM - lgF)[counts < 50])),
                         "median_offset_dex_high": float(np.median((lgM - lgF)[counts > 1000])) if (counts > 1000).any() else None}
        print(z, calib[str(z)], flush=True)
        # slab halos (lgM >= 11.3), binary: uint16 x, y, lgM
        m = (cen[:, 2] >= SLAB[0]) & (cen[:, 2] < SLAB[1]) & (lgM >= 11.3)
        o = np.argsort(-lgM[m])
        qs = np.empty((m.sum(), 3), np.uint16)
        qs[:, 0] = np.clip(np.round(cen[m, 0][o] / L * 65535), 0, 65535)
        qs[:, 1] = np.clip(np.round(cen[m, 1][o] / L * 65535), 0, 65535)
        qs[:, 2] = np.clip(np.round((lgM[m][o] - 10.0) / 6.0 * 65535), 0, 65535)
        halos_slab[str(z)] = qs
        # full-box catalogues for the sandbox
        if z in (0.0, 1.0, 2.0):
            q = np.empty((len(lgM), 4), np.uint16)
            q[:, :3] = np.clip(np.round(cen / L * 65535), 0, 65535).astype(np.uint16)
            q[:, 3] = np.clip(np.round((lgM - 10.0) / 6.0 * 65535), 0, 65535).astype(np.uint16)
            o = np.argsort(-lgM)
            q[o].tofile(os.path.join(OUT, f"halos_z{z:.0f}.bin"))
            meta.setdefault("halos_box_n", {})[f"{z:.0f}"] = int(len(lgM))
            np.save(os.path.join(D, f"halos_z{z:.0f}.npy"), np.c_[cen, lgM])
        if z == 0.0:
            np.save(os.path.join(D, "halos_z0_full.npy"), np.c_[cen, lgM, counts])
    del pos

# encode slab: z=0 base as uint16, then closed-loop int8 deltas going back in time
xy0 = slab_xy[-1]
base = np.clip(np.round(xy0 / L * 65535), 0, 65535).astype(np.uint16)
rec = base.astype(np.float64) / 65535 * L
STEP = 0.08
deltas = []
clipped = 0
prev = rec
for k in range(len(SNAPS) - 2, -1, -1):
    tgt = slab_xy[k]
    d = tgt - prev
    d -= L * np.round(d / L)
    qd = np.round(d / STEP)
    clipped += int((np.abs(qd) > 127).sum())
    qd = np.clip(qd, -127, 127).astype(np.int8)
    deltas.append(qd)
    prev = (prev + qd.astype(np.float64) * STEP) % L
print("clipped deltas:", clipped, "of", NSUB * 2 * (len(SNAPS) - 1))
with open(os.path.join(OUT, "slab.bin"), "wb") as f:
    base.tofile(f)
    for qd in deltas:  # order: z=0.5, 1, 1.5, ... 24
        qd.tofile(f)
meta["slab_encoding"] = {"base": "uint16 x,y interleaved at z=0, scaled to L/65535",
                         "deltas": "int8 x,y per earlier snapshot (reverse order), step %.2f Mpc/h, closed loop" % STEP,
                         "order": SNAPS[::-1]}
meta["calibration"] = calib
order = [z for z in SNAPS if str(z) in halos_slab]
with open(os.path.join(OUT, "halos_slab.bin"), "wb") as f:
    for z in order:
        halos_slab[str(z)].tofile(f)
meta["halos_slab"] = {"z": order, "n": [int(len(halos_slab[str(z)])) for z in order],
                      "encoding": "per snapshot: uint16 x, y (L/65535), lgM ((v/65535)*6+10), sorted by mass"}

json.dump(meta, open(os.path.join(OUT, "meta.json"), "w"), indent=1)
print("done")
