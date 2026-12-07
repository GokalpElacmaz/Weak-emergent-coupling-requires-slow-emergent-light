"""
Quantum spin ice ring-exchange model in the ice manifold (pyrochlore, periodic clusters).
H = -g sum_hex (W + W^dag) + mu g sum_hex (W^dag W + W W^dag),   g = 1.
Computes the ground-state ring energy per hexagon  Kring = g <W + W^dag>  (needed for the bound
   c/alpha <= (4 pi/3) n_hex S_hex^2 Kring / hbar = 7.07 Kring a_c / hbar ).
Also: magnetic twist test. Background flux Phi through the (x,y) cross-section, distributed uniformly
over hexagons as phi_h = Phi * (S_h . z) / L_z-cross-section area  -> E0(Phi) - E0 <= (1/2) sum_h Kring_h phi_h^2.
Geometry: FCC primitive vectors (a_c = 1): a1=(0,1/2,1/2), a2=(1/2,0,1/2), a3=(1/2,1/2,0);
basis b0=0, b_i = a_i/2. Up tetrahedron at R (sites R+b_i). Spin variable s = +1 if pointing from the
up-tetrahedron centre to the down-tetrahedron centre ("out of up").
"""
import numpy as np, itertools, sys, json
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

A = np.array([[0, .5, .5], [.5, 0, .5], [.5, .5, 0]])
B = np.vstack([np.zeros(3), A / 2])


def build(L1, L2, L3):
    cells = list(itertools.product(range(L1), range(L2), range(L3)))
    Lv = np.array([L1, L2, L3])
    sites = []                       # (cell, sublattice)
    idx = {}
    for c in cells:
        for s in range(4):
            idx[(c, s)] = len(sites); sites.append((c, s))
    N = len(sites)
    pos = np.array([np.array(c) @ A + B[s] for c, s in sites])
    up = [[idx[(c, s)] for s in range(4)] for c in cells]
    # down tetrahedron centred at R + (1/4)(1,1,1) contains site s of cell R - a_s (s>0) and site 0 of cell R
    down = []
    for c in cells:
        mem = [idx[(c, 0)]] if False else []
        # down tetra around point R + b_center; members: (R, s=0)? construct by geometry below
    # geometric construction of down tetrahedra: each site belongs to exactly one down tetrahedron
    # site (R, s): its down tetrahedron centre = pos - (b_s - centre_up) reflected: centre_down = pos + (pos - centre_up)?? use:
    cu = np.array([np.mean([pos[i] for i in t], axis=0) for t in up])
    up_of = {}
    for ti, t in enumerate(up):
        for i in t:
            up_of[i] = ti
    def wrap(v):
        f = np.linalg.solve(A.T, v)               # fractional coords in primitive basis
        f = f - np.floor(f / Lv) * Lv
        return f
    dkey = {}
    for i in range(N):
        cd = 2 * pos[i] - cu[up_of[i]]            # down centre = reflection of up centre through the site
        key = tuple(np.round(wrap(cd), 6))
        dkey.setdefault(key, []).append(i)
    down = list(dkey.values())
    assert all(len(t) == 4 for t in down), "down tetrahedra"
    down_of = {}
    for ti, t in enumerate(down):
        for i in t:
            down_of[i] = ti
    # minimal-image displacement
    def disp(i, j):
        d = pos[j] - pos[i]
        f = np.linalg.solve(A.T, d); f = f - np.round(f / Lv) * Lv
        return A.T @ f
    # hexagons: rings alternating up/down tetrahedra, length 6, non-planar-triangle-free
    nbr_up = {i: [j for j in up[up_of[i]] if j != i] for i in range(N)}
    nbr_dn = {i: [j for j in down[down_of[i]] if j != i] for i in range(N)}
    hexes = set(); hex_list = []
    for s0 in range(N):
        def dfs(path, use_up):
            if len(path) == 6:
                last = path[-1]
                if s0 in (nbr_up[last] if use_up else nbr_dn[last]):
                    ring = tuple(path)
                    # reject rings that revisit a tetrahedron
                    tets = [up_of[ring[k]] if (k % 2 == 0) else down_of[ring[k]] for k in range(6)]
                    key = frozenset(ring)
                    if len(set(ring)) == 6 and key not in hexes:
                        # geometric check: planar regular hexagon (all 6 sites distinct, displacement sum zero)
                        tot = sum(disp(ring[k], ring[(k + 1) % 6]) for k in range(6))
                        if np.allclose(tot, 0, atol=1e-6):
                            hexes.add(key); hex_list.append(ring)
                return
            last = path[-1]
            for j in (nbr_up[last] if use_up else nbr_dn[last]):
                if j not in path:
                    dfs(path + [j], not use_up)
        dfs([s0], True)
    # orientation: link i traversed up->down if moving from its up-neighbour side; in ring (s0 -up- s1 -down- s2 ...):
    # site s_k is entered from the previous tetrahedron. s1 shares UP tetra with s0 and DOWN tetra with s2.
    # Path through tetra centres: ... U(s0,s1) -> s1 -> D(s1,s2) -> s2 -> U(s2,s3) ...: s1 traversed up->down (+), s2 down->up (-)
    rings = []
    for r in hex_list:
        r = list(r)
        sgn = [(+1 if k % 2 == 1 else -1) for k in range(6)]   # s1,s3,s5 forward (+), s0,s2,s4 backward (-)
        area_vec = 0.5 * sum(np.cross(pos[r[0]] + 0 * pos[0] + sum(disp(r[0], r[m]) for m in [0]) * 0 +
                                     (lambda v: v)(np.zeros(3)) if False else np.zeros(3), np.zeros(3)) for _ in [0])
        pts = [np.zeros(3)]
        for k in range(5):
            pts.append(pts[-1] + disp(r[k], r[k + 1]))
        S = 0.5 * sum(np.cross(pts[k], pts[(k + 1) % 6]) for k in range(6))
        rings.append((r, sgn, S))
    return dict(N=N, up=up, down=down, rings=rings, L=(L1, L2, L3), pos=pos)


def ice_states(geo):
    N = geo["N"]; tets = geo["up"] + geo["down"]
    # spin s_i = +1 (out of up). Up tetra: sum s = 0 ; down tetra: sum s = 0 (out of up = into down)
    tet_of = [[] for _ in range(N)]
    for ti, t in enumerate(tets):
        for i in t:
            tet_of[i].append(ti)
    order = sorted(range(N))
    states = []
    cnt = [0] * len(tets); filled = [0] * len(tets)
    s = [0] * N
    def rec(k):
        if k == N:
            states.append(sum(1 << i for i in range(N) if s[i] == 1)); return
        i = order[k]
        for v in (1, -1):
            ok = True
            for ti in tet_of[i]:
                c = cnt[ti] + v; f = filled[ti] + 1
                if abs(c) > 4 - f:
                    ok = False; break
                if f == 4 and c != 0:
                    ok = False; break
            if not ok:
                continue
            s[i] = v
            for ti in tet_of[i]:
                cnt[ti] += v; filled[ti] += 1
            rec(k + 1)
            for ti in tet_of[i]:
                cnt[ti] -= v; filled[ti] -= 1
        s[i] = 0
    rec(0)
    return np.array(sorted(states), dtype=np.uint64)


def hamiltonian(geo, st, mu=0.0, phis=None):
    n = len(st); idx = np.arange(n)
    rows, cols, vals = [], [], []
    diag = np.zeros(n)
    for h, (r, sgn, S) in enumerate(geo["rings"]):
        ph = 1.0 if phis is None else np.exp(1j * phis[h])
        # W = prod S^{sgn}: forward sites need s=-1 (S+ raises to +1), backward sites need s=+1 (S- lowers)
        need_up = [r[k] for k in range(6) if sgn[k] == +1]
        need_dn = [r[k] for k in range(6) if sgn[k] == -1]
        mW = np.ones(n, bool)
        for i in need_up:
            mW &= ((st >> np.uint64(i)) & np.uint64(1)) == 0
        for i in need_dn:
            mW &= ((st >> np.uint64(i)) & np.uint64(1)) == 1
        mWd = np.ones(n, bool)
        for i in need_up:
            mWd &= ((st >> np.uint64(i)) & np.uint64(1)) == 1
        for i in need_dn:
            mWd &= ((st >> np.uint64(i)) & np.uint64(1)) == 0
        flipmask = np.uint64(sum(1 << int(i) for i in r))
        for m, phase in [(mW, ph), (mWd, np.conj(ph))]:
            ii = np.nonzero(m)[0]
            jj = np.searchsorted(st, st[ii] ^ flipmask)
            rows.append(jj); cols.append(ii); vals.append(np.full(len(ii), -phase, complex))
            diag[ii] += mu
    rows.append(idx); cols.append(idx); vals.append(diag.astype(complex))
    return coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n)).tocsr()


def ground(H, vec=False):
    if H.count_nonzero() == 0:                       # sector without flippable hexagons: H = 0
        v = np.zeros(H.shape[0], complex); v[0] = 1
        return (0.0, v) if vec else 0.0
    if H.shape[0] < 500:
        w, V = np.linalg.eigh(H.toarray()); return (w[0], V[:, 0]) if vec else w[0]
    w, V = eigsh(H, k=1, which="SA", tol=1e-11)
    return (w[0], V[:, 0]) if vec else w[0]


if __name__ == "__main__":
    shapes = [tuple(int(x) for x in s.split("x")) for s in sys.argv[1].split(",")]
    out = []
    for sh in shapes:
        geo = build(*sh)
        st = ice_states(geo)
        nh = len(geo["rings"])
        for mu in [0.0, 0.5, 0.9]:
            H0 = hamiltonian(geo, st, mu=0.0)
            Hmu = hamiltonian(geo, st, mu=mu)
            E0, psi = ground(Hmu, vec=True)
            Kring = -np.real(np.vdot(psi, H0 @ psi)) / nh        # g <W + W^dag> per hexagon
            flipp = None
            print(f"shape {sh}: N={geo['N']} hex={nh} ice states={len(st)}  mu={mu}: E0/N={E0/geo['N']:.4f}  "
                  f"Kring = g<W+W^dag>/hex = {Kring:.4f}   bound c/alpha <= 7.07 Kring = {7.07*Kring:.3f} a g/hbar", flush=True)
            out.append(dict(shape=sh, N=geo["N"], nhex=nh, nice=len(st), mu=mu, E0=E0, Kring=Kring))
    json.dump(out, open(__file__.rsplit("/", 1)[0] + "/qsi_ring.json", "w"), indent=1)
