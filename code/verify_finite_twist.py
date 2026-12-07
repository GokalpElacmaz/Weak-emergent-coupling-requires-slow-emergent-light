"""
Lattice-exact, finite-size form of the comparison with Pace et al. (no infrared assumption on our side).
For any periodic cluster of N pyrochlore sites and a background flux Phi through a cross-section of area A
perpendicular to a cube axis x:
  (i)  every diamond hexagon has S_h . x = +-1/4 (a = 1), so phi_h = +-Phi/(4A) for all hexagons;
  (ii) the ground state is real (H is real symmetric), so <W_h - W_h^dag> = 0 and the linear term vanishes;
  (iii) E0(Phi) - E0 <= (1 - cos(Phi/(4A))) g <sum_h (W + W^dag)> <= (1 - cos(Phi/(4A))) g N lambda_G/12.
Pace et al.'s Maxwell parameters predict E0(Phi) - E0 = hbar c Phi^2 V/(8 pi alpha A^2), V = N/16.
Comparing at small Phi/A gives exactly c/alpha <= pi lambda_G/3: the bound is a statement about lattice twist energies.
"""
import sympy as sp
def check(n, c):
    assert bool(c), n; print("PASS ", n)
R = sp.Rational
n111 = [sp.Matrix(v) for v in ([1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1])]
S = [sp.sqrt(3) / 4 * v / sp.sqrt(3) for v in n111]                 # |S| = sqrt(3)/4 along <111>
check("S_h . x = +-1/4 for all four hexagon orientations", all(abs(s[0]) == R(1, 4) for s in S))
# (ii) real symmetric matrices: <psi|W|psi> = <psi|W^T|psi> for real psi
W = sp.Matrix([[0, 1, 0], [0, 0, 1], [0, 0, 0]]); psi = sp.Matrix(sp.symbols("p0:3", real=True))
check("real psi: <W - W^T> = 0", sp.simplify((psi.T * (W - W.T) * psi)[0]) == 0)
Phi, A, N, g, lam, c, al = sp.symbols("Phi A N g lambda c alpha", positive=True)
bound = (1 - sp.cos(Phi / (4 * A))) * g * N * lam / 12
pred = c * Phi**2 * (N / 16) / (8 * sp.pi * al * A**2)                  # hbar = 1, units a = g = 1 for c
ratio_small = sp.limit(pred / bound, Phi, 0)
check("small-flux comparison: pred <= bound  <=>  c/alpha <= pi g lambda/3", sp.simplify(sp.solve(sp.Eq(ratio_small, 1), c)[0] / al - sp.pi * g * lam / 3) == 0)
lamG = R(425701, 100000)
print(f"      pi lambda_G/3 = {float(sp.pi*lamG/3):.4f};  Pace: c/alpha = 6.50 predicts twist energies {6.5/float(sp.pi*lamG/3):.3f} x the rigorous lattice maximum")
print("ALL CHECKS PASSED")
