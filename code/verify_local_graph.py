"""
Analytic quantum bound on the QSI ring energy:  Kc_ring <= lambda_G g/12 = 0.35475 g.

Proof (each finite fact checked here in exact arithmetic):
 1. Anderson: H_ring = sum_t H_t, H_t = -(g/6) X_t, X_t = sum_{h through t} (W_h + W_h^dag).
    E0 >= -(g/6) N_tet lambda_t, so Kc_ring <= g lambda_t/12 (N_tet = N/2, N_hex = N).
 2. X_t is a 0/1 symmetric matrix in the ice basis.  Collatz-Wielandt: for every positive x,
    lambda_t <= max_sigma (X_t x)_sigma / x_sigma.
 3. Local state pi(sigma) = (spins of t, minority site of each partner tetrahedron d_0..d_3): 6 * 3^4 = 486 states.
    A hexagon h = H(i,j,m) is "alive" in pi if sigma_i != sigma_j and m is not the minority of d_i or d_j
    (necessary for flippability, VII.7).  Flipping h acts on pi by the rule F: sigma_i, sigma_j flip and the
    minority of d_s (s = i, j) moves to the third site of d_s.  This needs: h meets t, d_i, d_j only in
    i, j, (d_i,m), (d_j,m)  (its two far sites lie outside t and all d_k)  -- checked below.
 4. Let G be the graph on the 486 local states with an edge pi -> F_h(pi) for each alive h, and y its
    Perron vector (positive on each component).  Take x(sigma) = y(pi(sigma)).  Then
    (X_t x)_sigma <= sum_{h alive in pi} y(F_h pi) = (G y)_pi <= lambda_G y_pi,  so lambda_t <= lambda_G.
 5. S4 x (global flip) acts on G; the 15 orbits form an equitable partition, so lambda_G is the Perron root
    of a 15 x 15 integer quotient matrix.  A rational positive test vector certifies lambda_G <= 4.25701.
"""
import itertools, sympy as sp
from fractions import Fraction as Fr
R = sp.Rational
def check(name, cond):
    assert bool(cond), name; print("PASS ", name)
# ---------- geometry (exact): far sites of the 12 hexagons through t avoid t and d_0..d_3
b = [sp.Matrix([0, 0, 0]), sp.Matrix([0, R(1, 4), R(1, 4)]), sp.Matrix([R(1, 4), 0, R(1, 4)]), sp.Matrix([R(1, 4), R(1, 4), 0])]
fcc = lambda v: all(sp.Mod(2 * x, 1) == 0 for x in v) and sp.Mod(2 * sum(v), 2) == 0
def sub(p): return [u for u in range(4) if fcc(p - b[u])][0]
def down(s): return {u: 2 * b[s] - b[u] for u in range(4)}
def up_of(p): u = sub(p); return {v: p - b[u] + b[v] for v in range(4)}
local = {tuple(p) for s in range(4) for p in down(s).values()} | {tuple(p) for p in b}
far_ok = True; nhex = 0
for i, j in itertools.combinations(range(4), 2):
    for m in range(4):
        if m in (i, j): continue
        p0, p3 = down(i)[m], down(j)[m]
        found = 0
        for x in up_of(p0).values():
            for y in up_of(p3).values():
                ring = [x, p0, b[i], b[j], p3, y]
                if len({tuple(r) for r in ring}) < 6 or (y - x).dot(y - x) != R(1, 8): continue
                if sp.Matrix.hstack(*[r - ring[0] for r in ring[1:]]).rank() != 2: continue
                found += 1; far_ok &= tuple(x) not in local and tuple(y) not in local
        nhex += found
check("12 hexagons through t", nhex == 12)
check("far sites of every hexagon lie outside t and all four partner tetrahedra", far_ok)
# ---------- local graph
tconfs = [c for c in itertools.product((1, -1), repeat=4) if sum(c) == 0]
H = [(i, j, m) for i, j in itertools.combinations(range(4), 2) for m in range(4) if m not in (i, j)]
def alive(s, h):
    (sig, mn), (i, j, m) = s, h
    return sig[i] != sig[j] and mn[i] != m and mn[j] != m
def F(s, h):
    (sig, mn), (i, j, m) = s, h; sig, mn = list(sig), list(mn)
    for q in (i, j):
        mn[q] = [u for u in range(4) if u not in (q, m, mn[q])][0]; sig[q] = -sig[q]
    return tuple(sig), tuple(mn)
states = [(sg, mn) for sg in tconfs for mn in itertools.product(*[[u for u in range(4) if u != q] for q in range(4)])]
check("486 local states", len(states) == 486)
check("F_h is an involution on alive states (flip back)", all(alive(F(s, h), h) and F(F(s, h), h) == s for s in states for h in H if alive(s, h)))
# minority rule: before the flip (d_i,m) has spin -sigma_i and is not minority; after, sigma_i' = -sigma_i and the
# only site of d_i with spin +sigma_i' = -sigma_i other than... is the third one  (checked by explicit spins)
def spins(s):
    sig, mn = s
    return {(q, u): (sig[q] if u == mn[q] else -sig[q]) for q in range(4) for u in range(4) if u != q}
ok = True
for s in states:
    for h in H:
        if not alive(s, h): continue
        i, j, m = h; sp_ = spins(s); sig = list(s[0])
        for q in (i, j): sp_[(q, m)] *= -1; sig[q] *= -1
        t2 = F(s, h)
        ok &= all(sp_[(q, u)] == spins(t2)[(q, u)] for q in range(4) for u in range(4) if u != q) and tuple(sig) == t2[0]
check("F reproduces the explicit spin flip on t, d_i, d_j (ice rule kept on every partner)", ok)
# orbits under S4 x Z2 and equitable quotient
def act(p, fl, s):
    sig, mn = s; ns, nm = [0] * 4, [0] * 4
    for a in range(4): ns[p[a]] = fl * sig[a]; nm[p[a]] = p[mn[a]]
    return tuple(ns), tuple(nm)
orb = {}
for s in states:
    if s not in orb:
        o = {act(p, fl, s) for p in itertools.permutations(range(4)) for fl in (1, -1)}
        rep = min(o)
        for z in o: orb[z] = rep
reps = sorted(set(orb.values())); ri = {r: k for k, r in enumerate(reps)}
Qm = [[0] * len(reps) for _ in reps]
for r in reps:
    for h in H:
        if alive(r, h): Qm[ri[r]][ri[orb[F(r, h)]]] += 1
equit = all([sum(1 for h in H if alive(s, h) and orb[F(s, h)] == r2) for r2 in reps] == Qm[ri[orb[s]]] for s in states)
check(f"{len(reps)} orbits form an equitable partition", len(reps) == 15 and equit)
x = sp.symbols("x"); cp = sp.factor(sp.Matrix(Qm).charpoly(x).as_expr())
sext = x**6 - x**5 - 19*x**4 + 5*x**3 + 80*x**2 - 20*x - 64
check("quotient charpoly contains the sextic factor", sp.rem(sp.Matrix(Qm).charpoly(x).as_expr(), sext, x) == 0)
lamG = max(sp.Poly(sext, x).real_roots(), key=float)
others = [rt for fac, _ in sp.factor_list(cp)[1] for rt in sp.Poly(fac, x).real_roots()]
check("Perron root of G is the largest root of the sextic", float(lamG) >= max(float(r) for r in others) - 1e-12)
# rational Collatz-Wielandt certificate on the quotient (positive vector on every orbit)
import numpy as np
Qn = np.array(Qm, float); w, V = np.linalg.eig(Qn.T @ np.eye(len(reps)))
# Perron vector per irreducible block: power iteration on (Q + I) from all-ones
y = np.ones(len(reps))
for _ in range(5000): y = (Qn + np.eye(len(reps))) @ y; y /= y.max()
yq = [Fr(max(int(round(v * 10**9)), 1), 10**9) for v in y]
ratios = [sum((Qm[a][c] * yq[c] for c in range(len(reps))), Fr(0)) / yq[a] for a in range(len(reps))]
ub = max(ratios)
check(f"exact rational certificate: lambda_G <= {float(ub):.6f}", ub < Fr(425702, 100000))
Kb = ub / 12
print(f"      => Kc_ring <= lambda_G/12 g <= {float(Kb):.5f} g ;  c/alpha <= {float(4*sp.pi*Kb):.4f} a g/hbar")
c_P, e2_P = R(51, 100), R(4, 100)
print(f"      Pace: c/alpha = 6.50 = {float(c_P**2/e2_P/(4*sp.pi*Kb)):.3f} x bound;  alpha = 0.078 needs c <= {float(R(78,1000)*4*sp.pi*Kb):.3f}")
print("ALL CHECKS PASSED")
