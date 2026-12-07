"""Analysis of GFMC production runs.
alpha_raw(k)  = k a / (4 pi S(k))                      (exact as k -> 0)
alpha_corr(k) = F_G(k) / (4 pi S(k)),  F_G(k) = 4 pi alpha_G S_G(k) from the Gaussian photon on the same
                cluster (alpha_G = 1/4pi at U = K = 1), which removes the lattice form factor exactly for a free photon.
c from the imaginary-time correlator C(k, tau) ~ A exp(-omega tau) (zero temperature), c = omega / k
(corrected likewise by the Gaussian lattice dispersion: c = omega / omega_G(k) for U = K = 1, since c_G = 1).
rho_m = hbar c / (4 pi alpha).   Usage: python3 analyze.py L [L ...]"""
import sys, numpy as np
from geom import build
NLAG, DLAG = 10, 0.3

def clusterk(fn):
    lines = open(fn).read().split("\n"); N, NH, NC, NK, NKF = map(int, lines[0].split())
    kl = np.array([[float(x) for x in r.split()] for r in lines[1 + NH + NC + N: 1 + NH + NC + N + NK]])
    return kl

def gaussian(L, kl):
    """Gaussian reference without dense covariance matrices: project each k onto the normal modes."""
    g = build(L); N = g["N"]; H = g["hexes"]
    C = np.zeros((len(H), N))
    for h, (ring, S) in enumerate(H):
        for l, s in ring: C[h, l] += s
    M = C.T @ C; del C
    w, V = np.linalg.eigh(M); del M
    w = np.clip(w, 0, None); sw = np.sqrt(w)
    taus = np.arange(NLAG + 1) * DLAG
    fac = 0.5 * sw[None, :] * np.exp(-np.outer(taus, sw))          # (ntau, modes)
    SG = {}; CG = {}
    for k in kl:
        kv, f = k[:3], int(k[3]); kh = kv / np.linalg.norm(kv); ph = np.exp(-1j * g["pos"] @ kv)
        U = [V.T @ (g["sig"][:, a] * ph) for a in range(3)]           # mode amplitudes
        vals = np.zeros(NLAG + 1)
        for a in range(3):
            for b in range(3):
                pr = (a == b) - kh[a] * kh[b]
                if abs(pr) < 1e-12: continue
                vals += pr * np.real(fac @ (np.conj(U[a]) * U[b]))
        vals /= N
        SG.setdefault(f, []).append(vals[0]); CG.setdefault(f, []).append(vals)
    t = taus; sel = slice(1, 7)
    omG = {f: -np.polyfit(t[sel], np.log(np.mean(v, 0)[sel]), 1)[0] for f, v in CG.items()}
    return {f: np.mean(v) for f, v in SG.items()}, omG

def load(fn, skip=3):
    rows = [l.split() for l in open(fn) if l.startswith("FW")][skip:]
    i = rows[0].index("S"); j = rows[0].index("C")
    E = np.array([float(r[5]) for r in rows])
    S = np.array([[float(x) for x in r[i + 1:j]] for r in rows]); C = np.array([[float(x) for x in r[j + 1:]] for r in rows])
    return E, S, C

def jack(fun, data):
    n = len(data); full = fun(data)
    vals = np.array([fun(np.delete(data, i, axis=0)) for i in range(n)])
    return full, np.sqrt((n - 1) / n * ((vals - vals.mean(0))**2).sum(0))

args = sys.argv[1:]
for a in args:
    L, fn = (int(a.split(":")[0]), a.split(":")[1]) if ":" in a else (int(a), f"g{16*int(a)**3}.out")
    N = 16 * L**3; kl = clusterk(f"c{N}.txt")
    E, S, C = load(fn)
    kf = {}
    for k in kl: kf.setdefault(int(k[3]), np.linalg.norm(k[:3]))
    SG, omG = gaussian(L, kl)
    print(f"L = {L}, N = {N}, cycles = {len(E)}, E/N = {E.mean()/N:.6f} +- {E.std()/np.sqrt(len(E))/N:.6f}  (Kc_ring = {-E.mean()/N:.5f} g)")
    nf = S.shape[1]; C = C.reshape(len(C), nf, NLAG + 1)
    for f in range(nf):
        k = kf[f]
        ar, er = jack(lambda d: k / (4 * np.pi * d[:, f].mean()), S)
        ac, ec = jack(lambda d: SG[f] / (4 * np.pi * d[:, f].mean()), S)
        # c from log-slope of C between lags 1 and 6 (tau = 0.3 .. 1.8)
        def cfun(d):
            m = d[:, f, :].mean(0); t = np.arange(NLAG + 1) * DLAG; sel = slice(1, 7)
            if np.any(m[sel] <= 0): return np.nan
            om = -np.polyfit(t[sel], np.log(m[sel]), 1)[0]
            return om / omG[f]           # Gaussian photon with c_G = 1, same lattice and fit window
        cc, ecc = jack(cfun, C)
        with open("alpha_table.txt", "a") as tf: tf.write(f"{L} {fn} {k:.6f} {ac:.6f} {ec:.6f} {cc:.6f} {ecc:.6f} {-E.mean()/N:.6f}\n")
        print(f"  |k| = {k:.4f}: S = {S[:, f].mean():.5f}  alpha_raw = {ar:.4f} +- {er:.4f}  alpha_corr = {ac:.4f} +- {ec:.4f}  c_corr = {cc:.4f} +- {ecc:.4f}")
