"""Pyrochlore / diamond geometry on a conventional cubic torus of L x L x L cubes (a = 1), integer coords x4.
Sites (pyrochlore) = diamond links (A, j): A on FCC*4, bond vector d_j (in units a/4).
Hexagons: rings A -> +d_j0 -> -d_j1 -> +d_j2 -> -d_j0 -> +d_j1 -> -d_j2 (j's distinct), with orientation signs."""
import numpy as np, itertools
D = np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])
FCC = np.array([[0,0,0],[0,2,2],[2,0,2],[2,2,0]])
def build(L):
    P = 4*L
    A = [tuple((f + 4*np.array(c)) % P) for c in itertools.product(range(L), repeat=3) for f in FCC]
    Aidx = {a: n for n, a in enumerate(A)}
    links = [(a, j) for a in A for j in range(4)]
    lidx = {l: n for n, l in enumerate(links)}
    N = len(links)
    pos = np.array([(np.array(a)*2 + D[j]) for a, j in links]) / 8.0      # in units of a (site = A + d/2)
    sig = np.array([D[j] for a, j in links])                              # bond direction (+-1 components)
    # tetrahedra: A sites (up) with links (A,j); B sites (down) = A + d0, links (B - d_j, j)
    up = [[lidx[(a, j)] for j in range(4)] for a in A]
    down = []
    for a in A:
        b = np.array(a) + D[0]
        down.append([lidx[(tuple((b - D[j]) % P), j)] for j in range(4)])
    hexes = {}; hlist = []
    for a in A:
        for j0, j1, j2 in itertools.permutations(range(4), 3):
            p = np.array(a); ring = []; pts = [p.copy()]
            for step, (j, sgn) in enumerate([(j0, 1), (j1, -1), (j2, 1), (j0, -1), (j1, 1), (j2, -1)]):
                if sgn == 1:
                    ring.append((lidx[(tuple(p % P), j)], 1)); p = p + D[j]
                else:
                    p = p - D[j]; ring.append((lidx[(tuple(p % P), j)], -1))
                pts.append(p.copy())
            key = frozenset(l for l, s in ring)
            if len(key) < 6 or key in hexes: continue
            pts = np.array(pts[:-1], float) / 4.0
            S = 0.5 * sum(np.cross(pts[k], pts[(k+1) % 6]) for k in range(6))
            hexes[key] = len(hlist); hlist.append((ring, S))
    return dict(L=L, N=N, pos=pos, sig=sig, up=up, down=down, hexes=hlist)
if __name__ == "__main__":
    for L in (1, 2):
        g = build(L); print(L, g["N"], len(g["hexes"]), set(np.round([h[1] @ h[1] for h in g["hexes"]], 6)))
