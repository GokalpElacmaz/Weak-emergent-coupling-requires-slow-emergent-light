"""Exact ground-state energy in each electric-flux sector of the 64-site (2,2,4) cluster, memory-light:
states are grouped by their total P = sum_l s_l sigma_l (a flux label); H is built per sector only.
Writes one cluster file per chosen sector (initial state = a state of that sector) for GFMC comparison."""
import sys; sys.path.insert(0, "..")
import numpy as np, qsi_ring as Q, scipy.sparse as sps, scipy.sparse.linalg as sla
from export import from_prim, find_cages, genuine, kvectors
L = (2, 2, 4)
geo = Q.build(*L); st = Q.ice_states(geo); N = geo["N"]
C = from_prim(*L); sig = C["sig"]
P = np.zeros((len(st), 3), np.int64)
for i in range(N):
    b = ((st >> np.uint64(i)) & np.uint64(1)).astype(np.int64) * 2 - 1
    P += b[:, None] * sig[i][None, :]
keys, inv = np.unique(P, axis=0, return_inverse=True); inv = inv.ravel()
sizes = np.bincount(inv)
order = np.argsort(-sizes)
rings = geo["rings"]
cages = [c for c in find_cages(C["hexes"]) if genuine(C, c)]
kl, fams = kvectors(C["W"])
res = []
for r in order[:8]:
    sel = np.nonzero(inv == r)[0]; S = st[sel]
    rows, cols = [], []
    for ring, sgn, Sv in rings:
        ev = np.uint64(sum(1 << ring[k] for k in range(0, 6, 2))); od = np.uint64(sum(1 << ring[k] for k in range(1, 6, 2)))
        f = ev | od; m = S & f; src = np.nonzero((m == ev) | (m == od))[0]
        tgt = np.searchsorted(S, S[src] ^ f); ok = tgt < len(S)
        ok[ok] &= S[tgt[ok]] == (S[src[ok]] ^ f)
        rows.append(src[ok]); cols.append(tgt[ok])
    rows = np.concatenate(rows); cols = np.concatenate(cols)
    H = sps.coo_matrix((-np.ones(len(rows)), (rows, cols)), shape=(len(S), len(S))).tocsr()
    E0 = sla.eigsh(H, k=1, which="SA")[0][0]
    lab = "_".join(map(str, keys[r]))
    res.append((keys[r], len(S), E0))
    s0 = ((S[0] >> np.arange(N, dtype=np.uint64)) & np.uint64(1)).astype(int) * 2 - 1
    with open(f"c64_P{lab}.txt", "w") as fh:
        fh.write(f"{N} {len(C['hexes'])} {len(cages)} {len(kl)} {len(fams)}\n")
        for h in C["hexes"]: fh.write(" ".join(map(str, h)) + "\n")
        for c in cages: fh.write(" ".join(map(str, c)) + "\n")
        for i in range(N):
            p = C["pos"][i]; g = sig[i]; fh.write(f"{p[0]:.6f} {p[1]:.6f} {p[2]:.6f} {g[0]} {g[1]} {g[2]} {s0[i]}\n")
        for k, fa in kl: fh.write(f"{k[0]:.10f} {k[1]:.10f} {k[2]:.10f} {fa}\n")
    print(f"P = {keys[r]}  states {len(S):7d}  E0 = {E0:.6f}  file c64_P{lab}.txt", flush=True)
