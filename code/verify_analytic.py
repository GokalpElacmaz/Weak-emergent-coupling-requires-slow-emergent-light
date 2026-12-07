"""
Symbolic verification (SymPy, exact arithmetic) of the speed-coupling bounds.
  1D:  v (k_L + k_R) <= 2 pi Kc   and   v <= 4 pi Kc Delta_Q / Q^2
  3D:  c / alpha <= 4 pi Kc_ring * lambda / hbar,  lambda = n^T (sum_h S_h S_h^T / V) n
       lambda = a exactly for the cubic lattice and for pyrochlore/diamond (a = cubic constant)
Every check prints PASS or raises.
"""
import itertools
import sympy as sp

def check(name, cond):
    assert bool(cond), name
    print(f"PASS  {name}")

# ---------------------------------------------------------------- A. 1D theorem
th, phi, M, v, kL, kR, Q, QL, K = sp.symbols("theta phi M v k_L k_R Q Q_L K", positive=True)
x = sp.symbols("x", real=True)
# A1: twist identity for one bond, charge transfers c = 1..3, <h^(c)> = r_c + i s_c, <h^(-c)> = conj
r = sp.symbols("r1:4", real=True); s = sp.symbols("s1:4", real=True)
f = sum(sp.exp(sp.I * c * th) * (r[c - 1] + sp.I * s[c - 1]) + sp.exp(-sp.I * c * th) * (r[c - 1] - sp.I * s[c - 1])
        for c in (1, 2, 3))
f2 = sp.simplify(sp.diff(f, th, 2).subs(th, 0))
check("A1 f''(0) = -sum_c 2 c^2 Re<h^(c)>  (defines Kc)", sp.simplify(f2 + sum(2 * c**2 * r[c - 1] for c in (1, 2, 3))) == 0)
# A2: 1 - cos x <= x^2/2 for all real x  (g(0)=0, g' = x - sin x has the sign of x, g even)
g = x**2 / 2 - (1 - sp.cos(x))
check("A2 g(0)=0", g.subs(x, 0) == 0)
check("A2 g'(x) = x - sin x", sp.simplify(sp.diff(g, x) - (x - sp.sin(x))) == 0)
check("A2 (x - sin x)' = 1 - cos x >= 0  =>  g'(x) x >= 0", sp.simplify(sp.diff(x - sp.sin(x), x) - (1 - sp.cos(x))) == 0)
# A3: spectral flow of U(1)_k: h(alpha) = (Q_L + k alpha)^2/(2k); vacuum shift k alpha^2/2, alpha = phi/(2 pi)
alpha = phi / (2 * sp.pi)
dE_cft = (2 * sp.pi * v / M) * (kL * alpha**2 / 2 + kR * alpha**2 / 2)
check("A3 E0(phi)-E0 = v(kL+kR) phi^2/(4 pi M)", sp.simplify(dE_cft - v * (kL + kR) * phi**2 / (4 * sp.pi * M)) == 0)
# lattice bound E0(phi)-E0 <= Kc phi^2/(2M)  =>  v(kL+kR) <= 2 pi Kc
Kc = sp.symbols("Kc", positive=True)
ineq_lhs = sp.solve(sp.Eq(v * (kL + kR) * phi**2 / (4 * sp.pi * M), Kc * phi**2 / (2 * M)), v)[0]
check("A3 saturating velocity = 2 pi Kc/(kL+kR)", sp.simplify(ineq_lhs - 2 * sp.pi * Kc / (kL + kR)) == 0)
# A4: Sugawara: min over Q_L of Q_L^2/(2kL) + (Q-Q_L)^2/(2kR) = Q^2/(2(kL+kR))
F = QL**2 / (2 * kL) + (Q - QL)**2 / (2 * kR)
QLs = sp.solve(sp.diff(F, QL), QL)[0]
check("A4 min Delta_Q = Q^2/(2(kL+kR))", sp.simplify(F.subs(QL, QLs) - Q**2 / (2 * (kL + kR))) == 0)
check("A4 it is a minimum", sp.simplify(sp.diff(F, QL, 2)) == sp.simplify(1 / kL + 1 / kR))
# => v <= 2 pi Kc/(kL+kR) = 4 pi Kc * [Q^2/(2(kL+kR))]/Q^2 <= 4 pi Kc Delta_Q/Q^2
check("A5 2 pi Kc/(kL+kR) == 4 pi Kc (Q^2/(2(kL+kR)))/Q^2",
      sp.simplify(2 * sp.pi * Kc / (kL + kR) - 4 * sp.pi * Kc * (Q**2 / (2 * (kL + kR))) / Q**2) == 0)
# A6: compact boson kL = kR = K: twist energy v K phi^2/(2 pi M), Delta_1 = 1/(4K) saturates Sugawara
check("A6 boson twist energy", sp.simplify(dE_cft.subs({kL: K, kR: K}) - v * K * phi**2 / (2 * sp.pi * M)) == 0)
check("A6 boson Delta_1 = 1/(4K)", sp.simplify((Q**2 / (2 * (kL + kR))).subs({kL: K, kR: K, Q: 1}) - 1 / (4 * K)) == 0)

# ---------------------------------------------------------------- B. 3D theorem (Gaussian Maxwell)
e, c, hbar, A, ell, Phi, al, Kr, lam = sp.symbols("e c hbar A ell Phi alpha K_r lambda", positive=True)
B = hbar * Phi / (e * A)                       # uniform field giving AB phase Phi for charge e through area A
Emag = c**2 / (8 * sp.pi) * B**2 * A * ell
Emag_a = sp.simplify(Emag.subs(e, sp.sqrt(al * hbar * c)))
check("B1 E_mag = hbar c Phi^2 ell/(8 pi alpha A)", sp.simplify(Emag_a - hbar * c * Phi**2 * ell / (8 * sp.pi * al * A)) == 0)
# variational: sum_h Kr (1-cos phi_h) <= (Kr/2) sum phi_h^2 = (Kr/2)(Phi/A)^2 * V * lambda,  V = A ell
var = Kr / 2 * (Phi / A)**2 * A * ell * lam
sat = sp.solve(sp.Eq(Emag_a, var), c)[0]
check("B2 c/alpha <= 4 pi Kr lambda / hbar", sp.simplify(sat / al - 4 * sp.pi * Kr * lam / hbar) == 0)
# B3: linear isotropic medium H = (1/8pi) int (E^2/eps + B^2/mu): same E_mag in terms of (alpha_eff, c_eff)
eps, mu = sp.symbols("epsilon mu", positive=True)
e_eff2 = e**2 / eps; c_eff = c / sp.sqrt(eps * mu); a_eff = e_eff2 / (hbar * c_eff)
Emag_med = 1 / (8 * sp.pi * mu) * (hbar * c * Phi / (e * A))**2 * A * ell          # Gaussian: AB phase (e/hbar c) flux
check("B3 medium: E_mag = hbar c_eff Phi^2 ell/(8 pi alpha_eff A)",
      sp.simplify(Emag_med - hbar * c_eff * Phi**2 * ell / (8 * sp.pi * a_eff * A)) == 0)

# ---------------------------------------------------------------- C. exact lattice constants
# C1 cubic lattice (a = 1): 3 plaquettes per cell, areas along x,y,z
T_cub = sum((sp.Matrix(v_) * sp.Matrix(v_).T for v_ in ([1, 0, 0], [0, 1, 0], [0, 0, 1])), sp.zeros(3))
check("C1 cubic: sum S S^T / V = 1 (identity)", T_cub == sp.eye(3))
# C2 diamond lattice (gauge links of pyrochlore spin ice), conventional cube a = 1, exact rationals
R = sp.Rational
fcc = [sp.Matrix([0, 0, 0]), sp.Matrix([0, R(1, 2), R(1, 2)]), sp.Matrix([R(1, 2), 0, R(1, 2)]), sp.Matrix([R(1, 2), R(1, 2), 0])]
dvec = [sp.Matrix([R(1, 4)] * 3), sp.Matrix([R(1, 4), -R(1, 4), -R(1, 4)]), sp.Matrix([-R(1, 4), R(1, 4), -R(1, 4)]), sp.Matrix([-R(1, 4), -R(1, 4), R(1, 4)])]
def wrap(p):
    return tuple(sp.Mod(t, 1) for t in p)
Asites = [wrap(f_) for f_ in fcc]; Bsites = [wrap(f_ + dvec[0]) for f_ in fcc]
check("C2 8 diamond sites / cube", len(set(Asites + Bsites)) == 8)
# links = pyrochlore sites: A-site + d_j (4 per A site) -> 16 per cube
links = set()
for a_ in Asites:
    for j in range(4):
        links.add((a_, j))
check("C2 16 links (= pyrochlore sites) per cube", len(links) == 16)
# find a hexagonal ring through the origin: alternate A -> B (+d_j) and B -> A (-d_k), 6 bonds, no repeated site
start = sp.Matrix([0, 0, 0]); ring = None
for js in itertools.product(range(4), repeat=6):
    pts = [start]; ok = True
    for step, j in enumerate(js):
        nxt = pts[-1] + (dvec[j] if step % 2 == 0 else -dvec[j])
        pts.append(nxt)
    if pts[-1] != start: continue
    if len({tuple(p) for p in pts[:-1]}) != 6: continue
    if len(set(js)) < 3: continue
    ring = pts[:-1]; break
check("C2 found a 6-ring", ring is not None)
S = sp.zeros(3, 1)
for k in range(6):
    S += ring[k].cross(ring[(k + 1) % 6]) / 2
S = sp.simplify(S)
check("C2 |S_hex|^2 = 3/16 exactly  (|S| = sqrt(3)/4)", sp.simplify(S.dot(S) - R(3, 16)) == 0)
check("C2 S_hex along a <111> direction", all(abs(t) == abs(S[0]) for t in S))
# hexagon count per cube: each link lies on 6 hexagons, each hexagon has 6 links  -> N_hex = N_links = 16
# (verify 'each link on 6 hexagons' by counting rings through the origin link)
rings_through = set()
for js in itertools.product(range(4), repeat=6):
    if js[0] != 0: continue
    pts = [start]
    for step, j in enumerate(js):
        pts.append(pts[-1] + (dvec[j] if step % 2 == 0 else -dvec[j]))
    if pts[-1] != start or len({tuple(p) for p in pts[:-1]}) != 6: continue
    rings_through.add(frozenset(tuple(p) for p in pts[:-1]))
check("C2 each link lies on exactly 6 hexagons", len(rings_through) == 6)
n111 = [sp.Matrix(t) / sp.sqrt(3) for t in ([1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1])]
T_dia = 16 * R(3, 16) * sum((n_ * n_.T for n_ in n111), sp.zeros(3)) / 4      # 16 hexagons/cube, 4 orientations equally
check("C2 pyrochlore: sum S S^T / V = 1 (identity)  => lambda = a", sp.simplify(T_dia - sp.eye(3)) == sp.zeros(3))
print("      => c/alpha <= 4 pi Kc_ring a / hbar   for both cubic and pyrochlore lattices")

# ---------------------------------------------------------------- D. exactly solvable checks of saturation
k = sp.symbols("k", real=True)
# D1 XX chain (free fermions, half filling, H = sum (SxSx+SySy) = sum (1/2)(c+c + h.c.)): eps(k) = -cos k
Kc_XX = -sp.integrate(-sp.cos(k), (k, -sp.pi / 2, sp.pi / 2)) / (2 * sp.pi)    # -<h_xy> per bond
check("D1 XX: Kc = 1/pi", sp.simplify(Kc_XX - 1 / sp.pi) == 0)
check("D1 XX: v K = 1 = pi Kc  (equality)", sp.simplify(1 - sp.pi * Kc_XX) == 0)
# D2 XXZ, Delta = cos(gamma) -> -1 (gamma -> pi): exact v = pi sin g/(2g), K = pi/(2(pi-g)) (Bethe ansatz input)
g_ = sp.symbols("gamma", positive=True)
vK = (sp.pi * sp.sin(g_) / (2 * g_)) * (sp.pi / (2 * (sp.pi - g_)))
check("D2 lim vK = pi/4", sp.simplify(sp.limit(vK, g_, sp.pi, "-") - sp.pi / 4) == 0)
# Kc at Delta=-1: ground state = (sublattice-rotated) Dicke state |S=M/2, Sz=0>, n = M/2 up spins
Mn = sp.symbols("M", positive=True, integer=True)
p_anti = 2 * (Mn / 2) * (Mn / 2) / (Mn * (Mn - 1))
SzSz = (1 - 2 * p_anti) / 4
SxSx_SySy = R(1, 4) - SzSz                       # S_i.S_j = 1/4 in the symmetric multiplet
check("D2 Dicke: <SzSz> -> 0", sp.limit(SzSz, Mn, sp.oo) == 0)
check("D2 Kc -> 1/4 (rotation flips the sign of the xy part)", sp.limit(SxSx_SySy, Mn, sp.oo) == R(1, 4))
check("D2 equality vK = pi Kc at Delta -> -1", sp.simplify(sp.pi / 4 - sp.pi * R(1, 4)) == 0)

# D3 XXX antiferromagnet (Delta = 1, gamma -> 0): e = 1/4 - ln 2 (Hulthen), SU(2): <SzSz> = e/3
e_xxx = R(1, 4) - sp.log(2)
Kc_xxx = -(e_xxx - e_xxx / 3)                       # -<SxSx + SySy>
vK_xxx = sp.limit(vK, g_, 0, "+")
check("D3 XXX: v K = pi/4", sp.simplify(vK_xxx - sp.pi / 4) == 0)
ratio = sp.simplify(vK_xxx / (sp.pi * Kc_xxx))
check("D3 XXX: vK/(pi Kc) = 3/(8 (ln 2 - 1/4))", sp.simplify(ratio - R(3, 8) / (sp.log(2) - R(1, 4))) == 0)
print(f"      XXX ratio = {float(ratio):.4f}  (bound strict on the antiferromagnetic side)")

# ---------------------------------------------------------------- E. quantum spin ice, analytic only
# E1 operator inequality W + W^dag <= W^dag W + W W^dag (on the flippable 2-dim subspace: sigma_x <= 1)
sx = sp.Matrix([[0, 1], [1, 0]])
check("E1 eigenvalues of (P_flip - (W+W^dag)) on flippable subspace >= 0", all(ev >= 0 for ev in (sp.eye(2) - sx).eigenvals()))
# E2 counting: a 2-in-2-out tetrahedron has 4 in-out edges of 6; each edge on 2 hexagons through that tetra
ice = [cfg for cfg in itertools.product((1, -1), repeat=4) if sum(cfg) == 0]
check("E2 6 ice configurations", len(ice) == 6)
check("E2 each has 4 in-out edges", all(sum(1 for i, j in itertools.combinations(range(4), 2) if cfg[i] != cfg[j]) == 4 for cfg in ice))
# N_flip * 6 <= N_tet * (4 edges * 2 hexagons) ; N_tet = N/2 ; N_hex = N  =>  f_flip <= 2/3
Nn = sp.symbols("N", positive=True)
fmax = sp.Rational(8, 6) * (Nn / 2) / Nn
check("E2 flippable fraction <= 2/3", fmax == R(2, 3))
print(f"      => Kc_ring <= (2/3) g  and  c/alpha <= (8 pi/3) a g/hbar = {float(8*sp.pi/3):.3f} a g/hbar (analytic)")
print(f"      Pace et al. c/alpha = {0.51**2/0.04:.2f}: not excluded by this crude 2/3 count (see E3)")
# E3 sharper exact local bounds (exhaustive enumeration, integer arithmetic): see flip_local.py,
#    flip_local2.py, anderson_bound.py.  Results: max F_t = 5 (f <= 5/12); 5-tetrahedron patch: max G = 39
#    (f <= 13/32); site-cluster Anderson bound: lambda = sqrt(6) (Kc <= g/sqrt(6)).
f_best = R(13, 32)
check("E3 13/32 < 1/sqrt(6) < 5/12 < 2/3", f_best < 1 / sp.sqrt(6) < R(5, 12) < R(2, 3))
bound = 4 * sp.pi * f_best
print(f"      computer-assisted (not claimed): Kc_ring <= (13/32) g  =>  c/alpha <= 13 pi/8 a g/hbar = {float(bound):.3f}")
c_P, e2_P = R(51, 100), R(4, 100)
check("E3 Pace et al. (c = 0.51, e^2 = 0.04): c/alpha = hbar c^2/e^2 = 6.50 > 13 pi/8", c_P**2 / e2_P > bound)
print(f"      violation factor = {float(c_P**2 / e2_P / bound):.3f};  implied alpha >= {float(c_P / bound):.4f} for c = 0.51")
print("\nALL SYMBOLIC CHECKS PASSED")
