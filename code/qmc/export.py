"""Export a pyrochlore cluster for qmc.c.
   python3 export.py cubic L out.txt        conventional cubic torus of L^3 cubes (16 L^3 sites)
   python3 export.py prim L1 L2 L3 out.txt  qsi_ring torus on primitive FCC vectors (for ED checks)
Writes: N NH NC NK NKF / hexagon sites (ring order) / cages / per site: x y z sx sy sz s0 / k vectors with family.
The initial state is an ice configuration with zero electric flux (sum_l s_l sigma_l = 0), reached by random loop flips."""
import sys, itertools, random
import numpy as np
sys.path.insert(0, "..")

def from_cubic(L):
    from geom import build
    g = build(L)
    hexes = []; orient = []; areas = []
    for ring, S in g["hexes"]:
        hexes.append([l for l, s in ring]); orient.append([s for l, s in ring]); areas.append(S)
    sites_tets = g["up"] + g["down"]
    W = np.eye(3) * L                                # wrapping vectors (rows), units of a
    s = np.array([1 if j in (0, 3) else -1 for j in range(4)] * (g["N"] // 4))   # ordered ice state by j
    return dict(N=g["N"], pos=g["pos"], sig=g["sig"], hexes=hexes, tets=sites_tets, W=W, s=s, up=g["up"], orient=orient, areas=np.array(areas))

def from_prim(L1, L2, L3):
    import qsi_ring as Q
    geo = Q.build(L1, L2, L3); N = geo["N"]; pos = geo["pos"]
    up = geo["up"]; down = geo["down"]
    sig = np.zeros((N, 3), int)
    for t in up:
        cu = pos[t].mean(0)
        for i in t: sig[i] = np.rint(8 * (pos[i] - cu)).astype(int)
    hexes = [list(r) for r, sgn, S in geo["rings"]]
    orient = [list(sgn) for r, sgn, S in geo["rings"]]
    areas = np.array([S for r, sgn, S in geo["rings"]]) * 4 / 3
    W = np.array([[0, .5, .5], [.5, 0, .5], [.5, .5, 0]]) * np.array([L1, L2, L3])[:, None]
    s = np.array([1 if (i % 4) in (0, 3) else -1 for i in range(N)])
    return dict(N=N, pos=pos, sig=sig, hexes=hexes, tets=up + down, W=W, s=s, up=up, orient=orient, areas=areas)

def genuine(C, grp):
    # orientations eps with sum_q eps_q * (oriented link chain of hexagon q) = 0; genuine if sum eps_q S_q = 0
    N = C["N"]; vecs = []
    for q in grp:
        v = np.zeros(N)
        for l, o in zip(C["hexes"][q], C["orient"][q]): v[l] += o
        vecs.append(v)
    for eps in itertools.product((1, -1), repeat=3):
        e = (1,) + eps
        if np.allclose(sum(ei * v for ei, v in zip(e, vecs)), 0):
            return np.allclose(sum(ei * C["areas"][q] for ei, q in zip(e, grp)), 0, atol=1e-6)
    return False
def find_cages(hexes):
    hs = [set(h) for h in hexes]; cages = set()
    for a, A in enumerate(hs):
        part = [b for b, B in enumerate(hs) if b != a and len(A & B) == 2]
        for b, c, d in itertools.combinations(part, 3):
            grp = [a, b, c, d]
            if all(len(hs[x] & hs[y]) == 2 for x, y in itertools.combinations(grp, 2)):
                u = set().union(*(hs[x] for x in grp))
                if len(u) == 12: cages.add(tuple(sorted(grp)))
    return sorted(cages)

def ice_zero_flux(C, seed=1, target=(0, 0, 0), L=None):
    rng = random.Random(seed); N = C["N"]; s = C["s"].copy(); sig = C["sig"]
    up_of = {}; dn_of = {}
    nup = len(C["up"])
    for ti, t in enumerate(C["tets"]):
        for i in t: (up_of if ti < nup else dn_of)[i] = ti
    tets = C["tets"]
    def head(i): return dn_of[i] if s[i] == 1 else up_of[i]     # arrow from up to down when s = +1
    def outs(T):  # spins pointing out of tetra T
        r = []
        for i in tets[T]:
            if (T < nup and s[i] == 1) or (T >= nup and s[i] == -1): r.append(i)
        return r
    tgt = np.array(target) * (8 * L if L else 1)          # sum_l s_l sigma_l = 8 L Phi on a cubic L-torus
    def flux(): return (s[:, None] * sig).sum(0)
    for it in range(2000000):
        if it > 1000 and np.array_equal(flux(), tgt): break
        i0 = rng.randrange(N); path = [i0]; seen = {head(i0): 0}; T = head(i0)
        while True:
            i = rng.choice(outs(T)); path.append(i); T = head(i)
            if T in seen: loop = path[seen[T] + 1:] if seen[T] + 1 < len(path) else path; break
            seen[T] = len(path) - 1
        for i in loop: s[i] = -s[i]
    for t in tets: assert sum(s[i] for i in t) == 0
    return s, flux()

def kvectors(W, nmax=2):
    B = 2 * np.pi * np.linalg.inv(W).T               # rows: reciprocal vectors of the torus
    ks = {}
    for n in itertools.product(range(-nmax, nmax + 1), repeat=3):
        if not any(n): continue
        k = np.array(n) @ B; kk = round(float(k @ k), 6)
        ks.setdefault(kk, []).append(k)
    fams = sorted(ks)[:4]
    return [(k, f) for f, kk in enumerate(fams) for k in ks[kk]], fams

if __name__ == "__main__":
    target = (0, 0, 0); Lc = None
    if sys.argv[1] == "cubic":
        Lc = int(sys.argv[2]); C = from_cubic(Lc); out = sys.argv[3]
        if len(sys.argv) > 4: target = tuple(map(int, sys.argv[4:7]))
    else: C = from_prim(*map(int, sys.argv[2:5])); out = sys.argv[5]
    s, fl = ice_zero_flux(C, target=target, L=Lc)
    if Lc: assert np.array_equal(fl, np.array(target) * 8 * Lc), ("flux target not reached", fl)
    cand = find_cages(C["hexes"]); cages = [c for c in cand if genuine(C, c)]
    print(f"cage candidates {len(cand)}, genuine {len(cages)}")
    kl, fams = kvectors(C["W"])
    with open(out, "w") as f:
        f.write(f"{C['N']} {len(C['hexes'])} {len(cages)} {len(kl)} {len(fams)}\n")
        for h in C["hexes"]: f.write(" ".join(map(str, h)) + "\n")
        for c in cages: f.write(" ".join(map(str, c)) + "\n")
        for i in range(C["N"]):
            p = C["pos"][i]; g = C["sig"][i]
            f.write(f"{p[0]:.6f} {p[1]:.6f} {p[2]:.6f} {g[0]} {g[1]} {g[2]} {s[i]}\n")
        for k, fa in kl: f.write(f"{k[0]:.10f} {k[1]:.10f} {k[2]:.10f} {fa}\n")
    print(f"N={C['N']} hexes={len(C['hexes'])} cages={len(cages)} flux={fl} k-families |k|^2={fams} sizes={[sum(1 for _, x in kl if x == u) for u in range(len(fams))]}")
    np.save(out.replace(".txt", "_s0.npy"), s)
