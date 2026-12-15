"""Particle-mesh N-body run for the website's interactive pages.

Planck 2018 flat LCDM, 2LPT initial conditions at z_i, KDK leapfrog,
CIC assignment/interpolation, FFT Poisson solver. Positions in h^-1 Mpc,
momenta p = a^2 dx/dt in units of H0 * h^-1 Mpc.

Usage: python pm.py NP NMESH L OUTDIR
"""
import os
import sys
import time

import camb
import numba as nb
import numpy as np
import scipy.fft as sfft
from scipy.integrate import quad

NP = int(sys.argv[1])
NM = int(sys.argv[2])
L = float(sys.argv[3])
OUT = sys.argv[4]
os.makedirs(OUT, exist_ok=True)

h, Om, Ob, ns, s8 = 0.6766, 0.3111, 0.0490, 0.9665, 0.8102
OL = 1 - Om
ZI = 24.0
SNAPS = [10.0, 6.0, 4.0, 3.0, 2.0, 1.5, 1.0, 0.5, 0.0]
WORKERS = os.cpu_count()
rng = np.random.default_rng(20261215)


def E(a):
    return np.sqrt(Om / a**3 + OL)


def growth(a):
    # Linear growth for flat LCDM (Heath 1977), normalised to D(1)=1
    def unnorm(a):
        return 2.5 * Om * E(a) * quad(lambda x: 1 / (x * E(x)) ** 3, 0, a)[0]

    return unnorm(a) / unnorm(1.0)


def Om_a(a):
    return Om / a**3 / E(a) ** 2


# ---------------------------------------------------------------- P(k)
pars = camb.CAMBparams()
pars.set_cosmology(H0=100 * h, ombh2=Ob * h**2, omch2=(Om - Ob) * h**2)
pars.InitPower.set_params(ns=ns, As=2.1e-9)
pars.set_matter_power(redshifts=[0.0], kmax=200.0)
res = camb.get_results(pars)
s8_camb = res.get_sigma8_0()
kh, _, pk = res.get_matter_power_spectrum(minkh=1e-4, maxkh=150, npoints=800)
pk = pk[0] * (s8 / s8_camb) ** 2
np.savetxt(f"{OUT}/pk_lin_z0.txt", np.c_[kh, pk], header="k [h/Mpc]  P_lin(k,z=0) [(Mpc/h)^3], sigma8=%.4f" % s8)
lk, lp = np.log(kh), np.log(pk)


def Plin(k):
    out = np.zeros_like(k)
    m = k > 0
    out[m] = np.exp(np.interp(np.log(k[m]), lk, lp, left=-50, right=-50))
    return out


# ---------------------------------------------------------------- ICs (2LPT)
t0 = time.time()
kf = 2 * np.pi / L
kx = sfft.fftfreq(NP, d=1.0 / NP).astype(np.float32) * kf
kz = sfft.rfftfreq(NP, d=1.0 / NP).astype(np.float32) * kf
KX, KY, KZ = np.meshgrid(kx, kx, kz, indexing="ij")
K2 = KX**2 + KY**2 + KZ**2
K2[0, 0, 0] = 1.0
white = rng.standard_normal((NP, NP, NP)).astype(np.float32)
wk = sfft.rfftn(white, workers=WORKERS)
del white
# delta_k with <|delta_k|^2> = P(k)/V * N^6 normalisation for rfftn conventions
amp = np.sqrt(Plin(np.sqrt(K2)) / L**3).astype(np.float32) * NP**1.5
dk = wk * amp
del wk, amp
dk[0, 0, 0] = 0
# zero the Nyquist planes for clean real fields
dk[NP // 2, :, :] = 0
dk[:, NP // 2, :] = 0
dk[:, :, -1] = 0

# first-order displacement Psi1 = i k / k^2 delta (z=0 linear amplitude)
psi1 = []
for KK in (KX, KY, KZ):
    psi1.append(sfft.irfftn(1j * KK / K2 * dk, s=(NP,) * 3, workers=WORKERS).astype(np.float32))
# second-order source: sum_{i<j} phi_ii phi_jj - phi_ij^2 with phi_ij = -k_i k_j/k^2 delta
pij = {}
for i, Ki in enumerate((KX, KY, KZ)):
    for j, Kj in enumerate((KX, KY, KZ)):
        if j < i:
            continue
        pij[(i, j)] = sfft.irfftn(-Ki * Kj / K2 * dk, s=(NP,) * 3, workers=WORKERS).astype(np.float32)
src = (pij[(0, 0)] * pij[(1, 1)] + pij[(0, 0)] * pij[(2, 2)] + pij[(1, 1)] * pij[(2, 2)]
       - pij[(0, 1)] ** 2 - pij[(0, 2)] ** 2 - pij[(1, 2)] ** 2)
del pij
srck = sfft.rfftn(src, workers=WORKERS)
del src
psi2 = []
for KK in (KX, KY, KZ):
    # Psi2 = -(i k / k^2) * src_k ; combined with D2 = -3/7 D1^2 below
    psi2.append(sfft.irfftn(-1j * KK / K2 * srck, s=(NP,) * 3, workers=WORKERS).astype(np.float32))
del srck, dk, KX, KY, KZ, K2

ai = 1 / (1 + ZI)
D1 = growth(ai)
D2 = -3.0 / 7.0 * D1**2 * Om_a(ai) ** (-1.0 / 143)
f1 = Om_a(ai) ** (5 / 9)
f2 = 2 * Om_a(ai) ** (6 / 11)
q = (np.arange(NP, dtype=np.float32) + 0.5) * (L / NP)
QX, QY, QZ = np.meshgrid(q, q, q, indexing="ij")
pos = np.empty((NP**3, 3), np.float32)
mom = np.empty((NP**3, 3), np.float32)
for d, Q in enumerate((QX, QY, QZ)):
    disp1 = D1 * psi1[d]
    disp2 = D2 * psi2[d]
    pos[:, d] = ((Q + disp1 + disp2) % L).ravel()
    mom[:, d] = (ai**2 * E(ai) * (f1 * disp1 + f2 * disp2)).ravel()
del psi1, psi2, QX, QY, QZ
print(f"ICs done in {time.time()-t0:.1f}s, D1(zi)={D1:.4f}", flush=True)


# ---------------------------------------------------------------- PM kernels
@nb.njit(parallel=False, fastmath=True)
def cic_assign(pos, nm, L, rho):
    cell = nm / L
    for p in range(pos.shape[0]):
        x = pos[p, 0] * cell - 0.5
        y = pos[p, 1] * cell - 0.5
        z = pos[p, 2] * cell - 0.5
        i = int(np.floor(x)); j = int(np.floor(y)); k = int(np.floor(z))
        dx = x - i; dy = y - j; dz = z - k
        tx = 1 - dx; ty = 1 - dy; tz = 1 - dz
        i0 = i % nm; j0 = j % nm; k0 = k % nm
        i1 = (i + 1) % nm; j1 = (j + 1) % nm; k1 = (k + 1) % nm
        rho[i0, j0, k0] += tx * ty * tz
        rho[i1, j0, k0] += dx * ty * tz
        rho[i0, j1, k0] += tx * dy * tz
        rho[i1, j1, k0] += dx * dy * tz
        rho[i0, j0, k1] += tx * ty * dz
        rho[i1, j0, k1] += dx * ty * dz
        rho[i0, j1, k1] += tx * dy * dz
        rho[i1, j1, k1] += dx * dy * dz


@nb.njit(parallel=True, fastmath=True)
def cic_interp(pos, nm, L, g, out, comp):
    cell = nm / L
    for p in nb.prange(pos.shape[0]):
        x = pos[p, 0] * cell - 0.5
        y = pos[p, 1] * cell - 0.5
        z = pos[p, 2] * cell - 0.5
        i = int(np.floor(x)); j = int(np.floor(y)); k = int(np.floor(z))
        dx = x - i; dy = y - j; dz = z - k
        tx = 1 - dx; ty = 1 - dy; tz = 1 - dz
        i0 = i % nm; j0 = j % nm; k0 = k % nm
        i1 = (i + 1) % nm; j1 = (j + 1) % nm; k1 = (k + 1) % nm
        out[p, comp] = (g[i0, j0, k0] * tx * ty * tz + g[i1, j0, k0] * dx * ty * tz
                        + g[i0, j1, k0] * tx * dy * tz + g[i1, j1, k0] * dx * dy * tz
                        + g[i0, j0, k1] * tx * ty * dz + g[i1, j0, k1] * dx * ty * dz
                        + g[i0, j1, k1] * tx * dy * dz + g[i1, j1, k1] * dx * dy * dz)


@nb.njit(parallel=True, fastmath=True)
def kick(mom, acc, fac):
    for p in nb.prange(mom.shape[0]):
        for d in range(3):
            mom[p, d] += fac * acc[p, d]


@nb.njit(parallel=True, fastmath=True)
def drift(pos, mom, fac, L):
    for p in nb.prange(pos.shape[0]):
        for d in range(3):
            x = pos[p, d] + fac * mom[p, d]
            x = x % L
            if x < 0:
                x += L
            if x >= L:
                x -= L
            pos[p, d] = x


mkx = sfft.fftfreq(NM, d=1.0 / NM).astype(np.float32) * kf
mkz = sfft.rfftfreq(NM, d=1.0 / NM).astype(np.float32) * kf
H = L / NM


def wcic(k):
    return np.sinc(k * H / (2 * np.pi)) ** 2


MK2 = mkx[:, None, None] ** 2 + mkx[None, :, None] ** 2 + mkz[None, None, :] ** 2
MK2[0, 0, 0] = 1.0
GREEN = (-1.0 / MK2).astype(np.float32)
GREEN[0, 0, 0] = 0
GREEN /= (wcic(mkx)[:, None, None] * wcic(mkx)[None, :, None] * wcic(mkz)[None, None, :]).astype(np.float32)
del MK2
nbar = NP**3 / NM**3


def accel(pos, a):
    rho = np.zeros((NM, NM, NM), np.float32)
    cic_assign(pos, NM, L, rho)
    rho /= nbar
    rho -= 1.0
    phik = sfft.rfftn(rho, workers=WORKERS)
    del rho
    phik *= GREEN * (1.5 * Om / a)
    acc = np.empty_like(pos)
    for d, kk in enumerate((mkx[:, None, None], mkx[None, :, None], mkz[None, None, :])):
        g = sfft.irfftn(-1j * kk * phik, s=(NM,) * 3, workers=WORKERS).astype(np.float32)
        cic_interp(pos, NM, L, g, acc, d)
        del g
    return acc


def dfac(a0, a1):
    return quad(lambda a: 1 / (a**3 * E(a)), a0, a1)[0]


def kfac(a0, a1):
    return quad(lambda a: 1 / (a * E(a)), a0, a1)[0]


# time steps: log-uniform to a=0.2, then uniform in a; snapshot epochs inserted exactly
a_snap = sorted(1 / (1 + np.array(SNAPS)))
steps = list(np.exp(np.linspace(np.log(ai), np.log(0.2), 25)))
steps += list(np.linspace(0.2, 1.0, 56)[1:])
steps = np.unique(np.round(np.r_[steps, a_snap], 6))
print(f"{len(steps)-1} steps", flush=True)

a = steps[0]
np.save(f"{OUT}/pos_z{ZI:.1f}.npy", pos)
acc = accel(pos, a)
for n in range(len(steps) - 1):
    a0, a1 = steps[n], steps[n + 1]
    am = np.sqrt(a0 * a1)
    t1 = time.time()
    kick(mom, acc, kfac(a0, am))
    drift(pos, mom, dfac(a0, a1), L)
    acc = accel(pos, a1)
    kick(mom, acc, kfac(am, a1))
    a = a1
    z = 1 / a - 1
    print(f"step {n+1}/{len(steps)-1}  z={z:.3f}  {time.time()-t1:.1f}s", flush=True)
    for zs in SNAPS:
        if abs(z - zs) < 1e-3:
            np.save(f"{OUT}/pos_z{zs:.1f}.npy", pos)
            print(f"  saved snapshot z={zs}", flush=True)
print("done", time.time() - t0, flush=True)
