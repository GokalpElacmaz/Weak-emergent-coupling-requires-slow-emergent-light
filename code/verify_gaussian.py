"""
Move 2: the Gaussian (non-compact) lattice photon saturates c/alpha <= 4 pi Kc a/hbar identically.
H = (U/2) sum_l E_l^2 + (K/2) sum_p (curl A)_p^2 ,  [A_l, E_l'] = i delta  (hbar = 1, a = 1).
(i)  a uniform background phi_p = Phi (S_p.n)/A is orthogonal to curl(periodic A), exactly:
     curl^T s = 0 for s_p = S_p.n  (checked on periodic cubic and diamond lattices, exact integers/rationals)
     => E0(Phi) - E0 = (K/2) sum_p phi_p^2 exactly, and Kc := <d^2 H/d phi_p^2> = K.
(ii) cubic: photon omega^2 = U K |D(k)|^2, Coulomb U G(r) -> U/(4 pi r)  =>  c = sqrt(U K), e^2 = U/(4 pi),
     c/alpha = hbar c^2/e^2 = 4 pi K  (independent second derivation; equality in the theorem).
"""
import itertools, sympy as sp
def check(name, cond):
    assert bool(cond), name; print("PASS ", name)
R = sp.Rational
# ---------------- (i) cubic torus L^3: links (x, mu), plaquettes (x, mu<nu)
L = 3
sites = list(itertools.product(range(L), repeat=3))
e = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
def sh(x, mu, s=1): return tuple((x[k] + s * e[mu][k]) % L for k in range(3))
links = {(x, m): n for n, (x, m) in enumerate(itertools.product(sites, range(3)))}
plaqs = [(x, m, n) for x in sites for m in range(3) for n in range(m + 1, 3)]
C = sp.zeros(len(plaqs), len(links))
for p, (x, m, n) in enumerate(plaqs):
    C[p, links[(x, m)]] += 1; C[p, links[(sh(x, m), n)]] += 1
    C[p, links[(sh(x, n), m)]] -= 1; C[p, links[(x, n)]] -= 1
for nvec in ([1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 2, 3]):
    Svec = {(0, 1): sp.Matrix([0, 0, 1]), (0, 2): sp.Matrix([0, -1, 0]), (1, 2): sp.Matrix([1, 0, 0])}
    s = sp.Matrix([Svec[(m, n)].dot(sp.Matrix(nvec)) for (x, m, n) in plaqs])
    check(f"cubic L=3: curl^T s = 0 for n = {nvec}", C.T * s == sp.zeros(len(links), 1))
# ---------------- (i) diamond torus (conventional cube, L=2 cubes): links = pyrochlore sites, plaquettes = hexagons
Lc = 2
fcc = [sp.Matrix(v) for v in ([0, 0, 0], [0, R(1, 2), R(1, 2)], [R(1, 2), 0, R(1, 2)], [R(1, 2), R(1, 2), 0])]
d = [sp.Matrix(v) * R(1, 4) for v in ([1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1])]
def wrap(p): return tuple(sp.Mod(t, Lc) for t in p)
Asites = [wrap(sp.Matrix(c) + f) for c in itertools.product(range(Lc), repeat=3) for f in fcc]
dlinks = {(a, j): n for n, (a, j) in enumerate(itertools.product(Asites, range(4)))}   # link A -> A + d_j
hexes = {}
for a in Asites:
    for js in itertools.product(range(4), repeat=6):
        p = sp.Matrix(a); pts = [p]; ls = []
        ok = True
        for k, j in enumerate(js):
            if k % 2 == 0:
                ls.append((wrap(pts[-1]), j, +1)); pts.append(pts[-1] + d[j])
            else:
                pts.append(pts[-1] - d[j]); ls.append((wrap(pts[-1]), j, -1))
        if pts[-1] != p or len({wrap(q) for q in pts[:-1]}) != 6: continue
        if len({(l[0], l[1]) for l in ls}) != 6: continue
        key = frozenset((l[0], l[1]) for l in ls)
        if key in hexes: continue
        S = sp.zeros(3, 1)
        for k in range(6): S += pts[k].cross(pts[k + 1]) / 2
        hexes[key] = (ls, S)
check(f"diamond: {len(hexes)} hexagons = 16 per cube", len(hexes) == 16 * Lc**3)
Cd = sp.zeros(len(hexes), len(dlinks))
Ss = []
for h, (ls, S) in enumerate(hexes.values()):
    for (a, j, sg) in ls: Cd[h, dlinks[(a, j)]] += sg
    Ss.append(S)
for nvec in ([1, 0, 0], [0, 0, 1], [1, 2, 3]):
    s = sp.Matrix([S.dot(sp.Matrix(nvec)) for S in Ss])
    check(f"diamond: curl^T s = 0 for n = {nvec}", Cd.T * s == sp.zeros(len(dlinks), 1))
T = sum((S * S.T for S in Ss), sp.zeros(3)) / (Lc**3)
check("diamond: sum S S^T / V = identity (a = 1)", T == sp.eye(3))
# ---------------- (ii) cubic Gaussian theory: c and e^2 independently
k1, k2, k3 = sp.symbols("k1:4", real=True)
D = sp.Matrix([sp.exp(sp.I * k) - 1 for k in (k1, k2, k3)])
Dc = D.conjugate()
CC = (D.H * D)[0] * sp.eye(3) - Dc * D.T          # curl^dag curl in k space
D2 = sp.simplify((D.H * D)[0])
check("|D|^2 = sum 4 sin^2(k/2)", sp.simplify(D2 - sum(4 * sp.sin(k / 2)**2 for k in (k1, k2, k3))) == 0)
check("curl^dag curl annihilates longitudinal mode", sp.simplify(CC * Dc) == sp.zeros(3, 1))
tr = sp.simplify(CC.trace()); check("transverse eigenvalue |D|^2 (twice): trace = 2|D|^2", sp.simplify(tr - 2 * D2) == 0)
z = sp.symbols("z1:4", nonzero=True)
sub = {sp.exp(sp.I * kk): zz for kk, zz in zip((k1, k2, k3), z)} | {sp.exp(-sp.I * kk): 1 / zz for kk, zz in zip((k1, k2, k3), z)}
CCz = CC.subs(sub); D2z = (D.H * D)[0].subs(sub)
check("CC^2 = |D|^2 CC (eigenvalues 0, |D|^2)", (CCz * CCz - D2z * CCz).applyfunc(lambda t: sp.simplify(sp.expand(t))) == sp.zeros(3))
U, K, q, r = sp.symbols("U K q r", positive=True)
c = sp.sqrt(U * K)                                  # omega^2 = U K |D|^2 -> U K k^2
# Coulomb: minimize (U/2) sum E^2 with div E = rho  ->  energy (U/2) rho G rho, G(k) = 1/|D|^2 -> 1/k^2
G = sp.integrate(sp.integrate(sp.exp(sp.I * q * r * sp.Symbol("u")) , (sp.Symbol("u"), -1, 1)) * q**2 / q**2, (q, 0, sp.oo), conds="none") / (4 * sp.pi**2)
check("int d^3k/(2pi)^3 e^{ikr}/k^2 = 1/(4 pi r)", sp.simplify(G - 1 / (4 * sp.pi * r)) == 0)
e2 = U / (4 * sp.pi)                                # pair energy U G(r) = e^2/r
alpha = e2 / c
check("Gaussian photon: c/alpha = 4 pi K  (equality in c/alpha <= 4 pi Kc a/hbar)", sp.simplify(c / alpha - 4 * sp.pi * K) == 0)
# flux-insertion side: E0(Phi)-E0 = (K/2) sum phi^2 = (K/2) Phi^2 V/A^2  vs  hbar c Phi^2 V/(8 pi alpha A^2)
Phi, V, A = sp.symbols("Phi V A", positive=True)
check("flux cost from Maxwell with (c, alpha) above = (K/2) Phi^2 V/A^2",
      sp.simplify(c * Phi**2 * V / (8 * sp.pi * alpha * A**2) - K / 2 * Phi**2 * V / A**2) == 0)

# ---------------- (iii) compact model H = (U/2) sum E^2 - K sum cos(b_p), weak coupling, first order in
# V = -K sum [cos(b - phi) - 1 + (b - phi)^2/2] around H_G = (U/2) sum E^2 + (K/2) sum (b - phi)^2.
# By (i), sum_p phi_p b_p = A . curl^T phi = 0 as an operator, so H_G(Phi) = H_G(0) + (K/2) sum phi^2:
# same Gaussian ground state, in which b_p is Gaussian with mean 0 and variance sigma^2.
b, ph, sig = sp.symbols("b phi sigma", real=True)
sig = sp.Symbol("sigma", positive=True)
gauss = sp.exp(-b**2 / (2 * sig**2)) / sp.sqrt(2 * sp.pi * sig**2)
mean = lambda f: sp.simplify(sp.integrate(f * gauss, (b, -sp.oo, sp.oo)))
check("<cos(b - phi)> = e^{-sigma^2/2} cos phi", sp.simplify(mean(sp.cos(b - ph)) - sp.exp(-sig**2 / 2) * sp.cos(ph)) == 0)
check("<(b - phi)^2> = sigma^2 + phi^2", sp.simplify(mean((b - ph)**2) - sig**2 - ph**2) == 0)
E1 = K / 2 * ph**2 - K * (sp.exp(-sig**2 / 2) * sp.cos(ph) - 1 + (sig**2 + ph**2) / 2)   # per plaquette, phi-dependent part
dE = sp.simplify(E1 - E1.subs(ph, 0))
Kc = K * mean(sp.cos(b))
check("first order: E0(phi) - E0 = Kc (1 - cos phi) per plaquette, Kc = K<cos b>  (twist bound is an EQUALITY)",
      sp.simplify(dE - Kc * (1 - sp.cos(ph))) == 0)
print("      => flux stiffness = Kc, so c/alpha = 4 pi Kc a/hbar at first order: the bound is asymptotically sharp")
import numpy as np
kk = np.linspace(-np.pi, np.pi, 81)[:-1]; K1, K2, K3 = np.meshgrid(kk, kk, kk, indexing="ij")
Dabs = np.sqrt(4 * (np.sin(K1 / 2)**2 + np.sin(K2 / 2)**2 + np.sin(K3 / 2)**2)).mean()
print(f"      (illustration) sigma^2 = (1/3) sqrt(U/K) <|D|> = (4 pi/3) <|D|> alpha = {4*np.pi/3*Dabs:.2f} alpha,  <|D|> = {Dabs:.4f}")
print("ALL GAUSSIAN CHECKS PASSED")
