"""Exact diagonalization reference for qmc.c: ground-state energy and S(k) per k-family, in the flip-connected
component of the exported initial state.  python3 ed_ref.py prim L1 L2 L3 cluster.txt"""
import sys; sys.path.insert(0, "..")
import numpy as np, qsi_ring as Q, scipy.sparse as sps, scipy.sparse.linalg as sla, scipy.sparse.csgraph as csg
L = tuple(map(int, sys.argv[2:5])); fn = sys.argv[5]
geo = Q.build(*L); st = Q.ice_states(geo); N = geo["N"]
lines = open(fn).read().split("\n")
Nn, NH, NC, NK, NKF = map(int, lines[0].split())
rows = lines[1 + NH + NC: 1 + NH + NC + N]; site = np.array([[float(x) for x in r.split()] for r in rows])
pos, sig, s0 = site[:, :3], site[:, 3:6], site[:, 6].astype(int)
kl = np.array([[float(x) for x in r.split()] for r in lines[1 + NH + NC + N: 1 + NH + NC + N + NK]])
key0 = np.uint64(sum(1 << i for i in range(N) if s0[i] == 1))
idx = np.searchsorted(st, key0); assert st[idx] == key0
H = Q.hamiltonian(geo, st, mu=0.0)
nc, lab = csg.connected_components(H, directed=False)
comp = np.nonzero(lab == lab[idx])[0]
Hc = H[comp][:, comp]
w, v = sla.eigsh(Hc.astype(float), k=2, which="SA"); o = np.argsort(w); E0 = w[o[0]]; psi = v[:, o[0]]
print(f"{L}: component size {len(comp)}, E0 = {E0:.8f}, E0/N = {E0/N:.6f}, gap = {w[o[1]]-E0:.4f}")
bits = ((st[comp][:, None] >> np.arange(N, dtype=np.uint64)) & np.uint64(1)).astype(float)
S = 2 * bits - 1                                   # spins s
prob = psi**2
fam = {}
for q in range(NK):
    k = kl[q, :3]; f = int(kl[q, 3]); kh = k / np.linalg.norm(k)
    ph = np.exp(-1j * pos @ k)
    P = (0.5 * S * ph) @ sig                       # (states, 3)
    PT = P - np.outer(P @ kh, kh)
    val = (prob * (np.abs(PT)**2).sum(1)).sum() / N
    fam.setdefault(f, []).append(val)
for f in sorted(fam): print(f"  S{f} = {np.mean(fam[f]):.8f}  (|k| = {np.linalg.norm(kl[kl[:,3]==f][0,:3]):.4f})")
