"""Gaussian photon on the diamond lattice, H = (U/2) sum E_l^2 + (K/2) sum_h (C A)_h^2, U = K = 1, hbar = 1, a = 1.
Exact ground-state covariance <E E^T> = (1/2) sqrt(K/U) (C^T C)^{1/2}.
Measures S(k) = <|P_T(k)|^2>/N with P(k) = sum_l E_l sig_l e^{-i k.r_l} (sig_l = 4 d_l/a), and the photon speed c.
alpha_G = e^2/(hbar c) with e^2 = U a/(4 pi) (flux-sector energy, checked here). Calibration constant A = alpha_G S(k)/k."""
import numpy as np, sys
from geom import build
L = int(sys.argv[1]) if len(sys.argv) > 1 else 4
g = build(L); N = g["N"]; H = g["hexes"]
C = np.zeros((len(H), N))
for h, (ring, S) in enumerate(H):
    for l, s in ring: C[h, l] += s
M = C.T @ C
w, V = np.linalg.eigh(M); w = np.clip(w, 0, None)
cov = 0.5 * (V * np.sqrt(w)) @ V.T                     # <E E^T>
# e^2 from the uniform-flux sector: E_l = eps * sig_x, one flux unit through the x-face (4 L^2 crossing links)
eps = 1.0 / (4 * L**2); E = eps * g["sig"][:, 0]
div = max(abs(sum(E[l] for l in t)) for t in g["up"] + g["down"])
print("max divergence of the flux field:", div)
energy = 0.5 * (E @ E); e2 = energy * L / (2 * np.pi)   # Pace: energy = 2 pi e^2 / L for this sector
print(f"L={L}: e^2 from flux sector = {e2:.6f}  vs 1/(4 pi) = {1/(4*np.pi):.6f}")
# photon speed from smallest nonzero eigenvalues: omega = sqrt(U K mu), k_min = 2 pi / L
mu = np.sort(w[w > 1e-9])[:6]; kmin = 2 * np.pi / L
print("smallest omega/k:", np.sqrt(mu) / kmin)
c_est = np.sqrt(mu[0]) / kmin
def Sk(kvec):
    ph = np.exp(-1j * g["pos"] @ kvec)
    k = np.linalg.norm(kvec); kh = kvec / k
    tot = 0
    for a in range(3):
        for b in range(3):
            proj = (1 if a == b else 0) - kh[a] * kh[b]
            if proj == 0: continue
            va = g["sig"][:, a] * ph; vb = g["sig"][:, b] * ph
            tot += proj * np.real(va.conj() @ cov @ vb)
    return tot / N
for n in ([1,0,0],[1,1,0],[1,1,1],[2,0,0]):
    kv = 2*np.pi*np.array(n,float)/L; k = np.linalg.norm(kv)
    s = Sk(kv); cl = np.sqrt(np.sort(np.linalg.eigvalsh(M))) # not used
    print(f"k={n}: S/k = {s/k:.6f}")
