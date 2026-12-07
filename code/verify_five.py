"""
Hand proof that at most 5 of the 12 hexagons through a pyrochlore tetrahedron are flippable.
This script checks the two finite facts the proof uses, in exact rational arithmetic.
 (L) Geometry: the hexagon through edge (i, j) of an up tetrahedron t, lying in the kagome plane
     whose third sublattice is m, contains the site of sublattice m in the down tetrahedron d_i of i
     (adjacent to i) and the site of sublattice m in d_j (adjacent to j).  2 hexagons per edge, 12 in all.
 (C) Covering: with sigma_0 = sigma_1 = +1, sigma_2 = sigma_3 = -1 on t, every choice of the single
     "minority" spin on each partner tetrahedron d_0..d_3 makes at least 3 of the 8 candidate hexagons
     unflippable (3^4 = 81 cases, small enough to list by hand).
"""
import itertools, sympy as sp
R = sp.Rational
def check(name, cond):
    assert bool(cond), name; print("PASS ", name)
b = [sp.Matrix([0, 0, 0]), sp.Matrix([0, R(1, 4), R(1, 4)]), sp.Matrix([R(1, 4), 0, R(1, 4)]), sp.Matrix([R(1, 4), R(1, 4), 0])]
# up tetrahedron t: sites b_s.  Down tetrahedron of site s: sites b_s - (b_u - b_s)... built as {2 b_s - b_u : u}
def down(s): return {u: 2 * b[s] - b[u] for u in range(4)}          # sublattice u member of d_s (u = s gives b_s)
check("d_s contains its own site b_s", all(down(s)[s] == b[s] for s in range(4)))
check("d_s is a regular tetrahedron of edge sqrt(2)/4",
      all((down(s)[u] - down(s)[v]).dot(down(s)[u] - down(s)[v]) == R(1, 8) for s in range(4) for u in range(4) for v in range(u)))
# site positions of the full lattice are b_u + FCC vectors; sublattice of a point:
fcc = lambda v: all(sp.Mod(2 * x, 1) == 0 for x in v) and sp.Mod(2 * sum(v), 2) == 0
def sub(p): return [u for u in range(4) if fcc(p - b[u])][0]
check("down-tetrahedron members carry the claimed sublattice", all(sub(down(s)[u]) == u for s in range(4) for u in range(4)))
# build all hexagons through t: rings alternating up/down tetrahedra, length 6, planar (kagome)
def up_of(p): u = sub(p); return {v: p - b[u] + b[v] for v in range(4)}
def dn_of(p): u = sub(p); return {v: 2 * p - (p - b[u] + b[v]) for v in range(4)}
hexes = set()
for i, j in itertools.combinations(range(4), 2):
    for k in range(4):
        if k in (i, j): continue
        # path: (d_i, k) - i - j - (d_j, k) - ...: close the ring through the up tetrahedra of those sites
        p0 = down(i)[k]; p3 = down(j)[k]
        u0 = up_of(p0); u3 = up_of(p3)
        # far sites: in up(p0) and up(p3), sublattice of the plane's third member must alternate; search
        for x in u0.values():
            for y in u3.values():
                ring = [x, p0, b[i], b[j], p3, y]
                if len({tuple(r) for r in ring}) < 6: continue
                if (y - x).dot(y - x) != R(1, 8): continue                # x, y share a down tetrahedron
                if x in [p0] or y in [p3]: continue
                # planarity: all six in one plane
                M = sp.Matrix.hstack(*[r - ring[0] for r in ring[1:]])
                if M.rank() != 2: continue
                hexes.add((i, j, k, tuple(map(tuple, ring))))
check("12 hexagons through t, 2 per edge, labelled (i, j, m)", len({(i, j, k) for i, j, k, _ in hexes}) == 12)
check("each (i,j,m) gives exactly one planar hexagon", len(hexes) == 12)
check("the hexagon (i,j,m) uses sublattices {i,j,m} only", all({sub(sp.Matrix(p)) for p in ring} == {i, j, k} for i, j, k, ring in hexes))
# (C) covering argument
cand = [(i, j, m) for i in (0, 1) for j in (2, 3) for m in range(4) if m not in (i, j)]
sig = {0: 1, 1: 1, 2: -1, 3: -1}
check("8 candidate hexagons (through the 4 in-out edges)", len(cand) == 8)
worst = 9
for minority in itertools.product(*[[u for u in range(4) if u != s] for s in range(4)]):
    # on d_s the three other sites sum to -sigma_s: one of them (the minority) has spin +sigma_s, the rest -sigma_s
    spin = {(s, u): (sig[s] if u == minority[s] else -sig[s]) for s in range(4) for u in range(4) if u != s}
    flippable = [h for h in cand if spin[(h[0], h[2])] == -sig[h[0]] and spin[(h[1], h[2])] == -sig[h[1]]]
    worst = min(worst, 8 - len(flippable))
check("every one of the 81 cases kills >= 3 candidates  =>  at most 5 flippable", worst == 3)
f = R(5, 12)
print(f"      f <= 5/12  =>  Kc_ring <= (5/12) g  =>  c/alpha <= 4 pi (5/12) a g/hbar = 5 pi/3 = {float(5*sp.pi/3):.4f} a g/hbar")
c_P, e2_P = R(51, 100), R(4, 100)
check("Pace et al.: c/alpha = c^2/e^2 = 6.50 > 5 pi/3", c_P**2 / e2_P > 5 * sp.pi / 3)
print(f"      violation factor {float(c_P**2 / e2_P / (5*sp.pi/3)):.3f};  alpha >= {float(c_P/(5*sp.pi/3)):.4f} for c = 0.51;"
      f"  alpha = 0.078 needs c <= {float(R(78,1000)*5*sp.pi/3):.3f}")
print("ALL CHECKS PASSED")
