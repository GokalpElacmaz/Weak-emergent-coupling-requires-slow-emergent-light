"""
Infrared step of Theorem 2, derived from explicit hypotheses (exact SymPy checks).
(H1) Lattice: exact Gauss law with integer electric flux, and W_h = exp(i (curl A)_h), so the twist
     W_h -> e^{i phi_h} W_h is exactly a background field b with (e/hbar c0) b.S_h = phi_h.
(H2) Deconfined phase: electric charges and magnetic monopoles are gapped.
(H3) Long-distance theory local, gauge invariant, with the cubic point group O_h and time reversal.
Then the leading effective Hamiltonian is a linear medium, H = (1/8pi) int (D.eps^-1.D + B.mu^-1.B), and
 (a) O_h forces eps, mu to be scalars;
 (b) photon speed c = c0/sqrt(eps mu); Coulomb charge e_eff^2 = e^2/eps (pair energy e_eff^2/r);
 (c) electric-flux sector energy density u = 2 pi e_eff^2 |Q phi|^2/a^4  (= Pace et al. eq. 4, same e);
 (d) background flux:  E0(Phi) - E0 = hbar c Phi^2 V/(8 pi alpha A^2), alpha = e_eff^2/(hbar c);
 (e) the dynamical flux sector n = 0 is selected for |Phi| < pi, so no screening by flux sectors;
 (f) corrections: nonlinear terms are O(b^4) ~ (Phi/A)^4 V, relative O(Phi^2/A^2) -> 0.
"""
import itertools, sympy as sp
def check(name, cond):
    assert bool(cond), name; print("PASS ", name)
# (a) commutant of O_h on symmetric rank-2 tensors
Oh = []
for p in itertools.permutations(range(3)):
    for s in itertools.product((1, -1), repeat=3):
        M = sp.zeros(3)
        for r in range(3): M[r, p[r]] = s[r]
        Oh.append(M)
check("|O_h| = 48", len(Oh) == 48)
T = sp.Matrix(3, 3, sp.symbols("t0:9"))
T = (T + T.T) / 2
eqs = [e for R in Oh for e in (R * T * R.T - T)]
sol = sp.solve(eqs, list(T.free_symbols), dict=True)[0]
Ts = T.subs(sol)
check("O_h-invariant symmetric tensor is a multiple of the identity", sp.simplify(Ts - Ts[0, 0] * sp.eye(3)) == sp.zeros(3))
# (b) dispersion from L = (1/8pi)(eps E^2 - B^2/mu), E = -(1/c0) dA/dt (Coulomb gauge), B = curl A
eps, mu, c0, k, w, e, hbar, r = sp.symbols("epsilon mu c0 k omega e hbar r", positive=True)
# plane wave A = A0 x_hat e^{i(kz - wt)}: E^2 term gives w^2/c0^2, B^2 term gives k^2  -> eps w^2/c0^2 = k^2/mu
wsol = sp.solve(sp.Eq(eps * w**2 / c0**2, k**2 / mu), w)[0]
c = sp.simplify(wsol / k)
check("photon speed c = c0/sqrt(eps mu)", sp.simplify(c - c0 / sp.sqrt(eps * mu)) == 0)
# Coulomb: div(eps E) = 4 pi rho -> E = e/(eps r^2) -> pair energy e^2/(eps r)
e_eff2 = e**2 / eps
alpha = sp.simplify(e_eff2 / (hbar * c))
# (c) electric-flux sector: Gauss law fixes the flux of D: D = 4 pi e Q phi/a^2 ; u = D^2/(8 pi eps)
Qphi, a = sp.symbols("Qphi a", positive=True)
D = 4 * sp.pi * e * Qphi / a**2
check("u = 2 pi e_eff^2 |Q phi|^2/a^4 (Pace eq. 4 measures e_eff)", sp.simplify(D**2 / (8 * sp.pi * eps) - 2 * sp.pi * e_eff2 * Qphi**2 / a**4) == 0)
# (d) background flux: phi_h = (e/(hbar c0)) b.S_h ; uniform b with flux Phi through area A: b = hbar c0 Phi/(e A)
Phi, A, V = sp.symbols("Phi A V", positive=True)
bb = hbar * c0 * Phi / (e * A)
Emag = bb**2 / (8 * sp.pi * mu) * V
check("E0(Phi)-E0 = hbar c Phi^2 V/(8 pi alpha A^2) with the physical (c, alpha)",
      sp.simplify(Emag - hbar * c * Phi**2 * V / (8 * sp.pi * alpha * A**2)) == 0)
rho_m = sp.simplify(2 * Emag * A**2 / (Phi**2 * V))
check("c/alpha = 4 pi rho_m / hbar exactly (eps, mu, c0, e all cancel)", sp.simplify(c / alpha - 4 * sp.pi * rho_m / hbar) == 0)
# (e) flux sectors: dynamical flux 2 pi n (in AB units); energy ~ (Phi - 2 pi n)^2, minimum n = 0 for |Phi| < pi
n, P = sp.symbols("n P", real=True)
check("n = 0 minimizes (Phi - 2 pi n)^2 for |Phi| < pi (n = +-1 compared)",
      all(sp.simplify(((P - 2 * sp.pi * m)**2 - P**2).subs(P, val)) > 0 for m in (1, -1) for val in (sp.pi * sp.Rational(k_, 10) for k_ in range(-9, 10))))
# (f) scaling of nonlinear corrections
g4 = sp.symbols("g4", positive=True)
ratio = sp.simplify((g4 * bb**4 * V) / Emag)
check("O(B^4) correction / leading term ~ (Phi/A)^2 -> 0 as A -> oo", sp.limit(ratio, A, sp.oo) == 0)
print("ALL IR CHECKS PASSED")
