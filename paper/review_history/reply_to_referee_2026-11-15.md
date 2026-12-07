# Reply to the referee (external report, 2026-11-15)

We thank the referee for a careful report, and in particular for the independent reconstruction of the 486-state local graph and of the Perron–Frobenius certificate. Below, each point is followed by what we changed. Code, raw data, cluster definitions and fit scripts will be released in a public repository (handled by the authors separately).

## 1. Monte Carlo evidence (report §2A, §7.1–7.2)

**Momentum-resolved data, fits and finite-k systematics.**
- Fig. 2 is new. It shows:
  - (a) the flux-sector gaps against 2π|F|²V for all clusters;
  - (b) the lattice-corrected α(k) for every momentum shell on 432 and 1024 sites;
  - (c) the imaginary-time decay with its exponential fit.
- We no longer use only the first shell. Weighted fits α(k) = a₀ + a₂k² over all shells, with cutoffs ka ≤ 2.3, 2.8, 3.2 and 4.5, give:
  - a₀ = 0.259–0.266, with a₂ consistent with zero;
  - c: a₀ = 0.43–0.49 ± 0.03–0.06 (code/qmc/kfit.py, kfit.txt).
- We now quote α_S = 0.262(8) and c = 0.48(3). These errors include the spread over cutoffs. Table II and Fig. 1 use α = 0.27(3), e² = 0.14(1) ag, c/α = 1.8(2) ag/ħ and ρ_m = 0.14(2) ga, all computed from the quoted central values.

**The two routes to α.** With the more realistic error on c, the flux route gives α = e²/ħc = 0.29(2), within 1.2σ of α_S. The text now says explicitly that the quoted α = 0.27(2) is an interval covering both routes, not a combined statistical fit.

**Benchmark of flux-sector gaps against exact diagonalization.** This test is new. On the 64-site (2,2,4) cluster we computed the exact ground-state energy in three flux sectors and ran GFMC on the same sectors.

| quantity | GFMC | ED |
|---|---|---|
| ΔE, P = (8, −8, 0) | 0.8040(12) | 0.8070 |
| ΔE, P = (16, 8, −8) | 1.3785(15) | 1.3764 |

The two agree at the 0.3% level.

**Population bias.** At 432 sites, the gap of sector (2,0,0) gives e² = 0.137(1) with 1000 walkers and 0.136(1) with 4000 walkers. The total energy shifts by 0.012 g, so the population bias cancels in sector differences.

**Larger systems.** The referee is right that the flux route needs no forward walking. We have now run the four flux sectors on 2000 sites:
- e² = 0.146(9) ag, linear in |φ|² (χ² = 0.8 for 2 dof);
- compare 0.137(1) on 432 sites and 0.141(3) on 1024 sites.

We now quote e² = 0.14(1) ag, with an error that covers the size dependence. With c = 0.48(3) this gives α = 0.29(3) from the flux route, and α = 0.27(3) overall. On 3456 sites a sector gap would need several hours per sector at the required precision, and we did not compute it; the paper says so.

**Projection and forward-walking times.** On 1024 sites, forward-walking times of 8 and 12 give the same α(k) within errors (Fig. 2b).

## 2. Qualification of the inconsistency (§2B)

- The text keeps the central-value factor of 1.46.
- It states the shape-spread estimate, ħc²/e² = 6.5 ± 1.7 ag/ħ, in the Limits section.
- It no longer calls the published pair "inconsistent" without qualification.
- The convention comparison is now explicit. One winding loop is one elementary flux unit in both works (Appendix D, new conventions list). The same exact gaps on a 64-site cluster give e² = 0.15–0.26 ag through Pace et al.'s formula, never near 0.040.

## 3. Equation-level points (§3)

| Point | Change |
|---|---|
| Eq. (5): W_p = e^{i∇×A} only literal for rotors | Rewritten. W_p is the bounded operator with ‖W_p‖ ≤ 1, and is unitary only for rotors. |
| Integer electric field versus S^z = ±1/2 | E_l = S^z_l = ±1/2. Differences are integers, and the offset drops out of every flux difference (Sec. III and Appendix D). |
| Eq. (6): normalization of Φ | Φ is now defined as the dimensionless Aharonov–Bohm phase of a unit charge. Φ, φ_p and the integer sector label **φ** are distinguished in Appendix D. |
| Eq. (7): uses 𝒦_p ≥ 0 | Added the Perron–Frobenius argument: −H has nonnegative off-diagonal elements, so the ground state can be chosen nonnegative, which gives 𝒦_p ≥ 0 and ⟨W − W†⟩ = 0. |
| Eq. (8): common 𝒦 needs a symmetric ground state | Now stated. The finite-cluster inequality avoids the issue by placing the twist along a cube axis. |
| Eq. (9) and the θ term | Time reversal and the improper cubic elements send θ → −θ, so (H3) allows θ = 0 or π. The minimal model has θ = 0 [Naik et al., PRB 111, 235136 (2025)]. For θ ≠ 0 the relation becomes ħc/4πα ≤ ρ_m, and the bound survives. |
| Eq. (10): equality only to first order | Already labelled "proved to this order". |
| Eq. (11): J_zz constant in the ice manifold | Added. |
| Eqs. (15) and (16): embedding condition | The condition (all periods longer than √2 a) is now stated where the finite-cluster result is introduced, and again in the Limits. |
| "Sign-free QMC of the twist energy" | Corrected. The twisted Hamiltonian has complex phases. We determine e² and c at zero twist instead. |
| Eq. (17) | Remains labelled as an interpretation. |

## 4. Figures and tables (§4)

- **Fig. 1:**
  - the published point's uncertainty now runs along its fixed-charge curve c = e²/ħα, because α was derived from c at fixed e²;
  - fixed-charge curves for e² = 0.040 and 0.138 are drawn;
  - the three horizontal velocity lines were removed, to reduce clutter (they remain in Table I).
- **Fig. 2 (new):** the numerical evidence (see §1 above).
- **Fig. 3 (new):** a schematic of the tetrahedron, its four neighbours, the minority sites and one alive hexagon.
- **Table I:** units corrected to ag/ħ.
- **Table II:**
  - ρ_m and c/α are now computed from the quoted central values;
  - 𝒦 is given with its uncertainty and estimator (mixed estimator, exact for the energy);
  - the routes behind each entry are stated.

## 5. Terminology, tone and repetition (§5)

- "The charge is 3.5 times larger" now reads "e² is 3.5 times larger (the charge 1.9 times)" throughout.
- Removed "What surprised us…" and "The picture is now clear". The objection paragraph is reworded more neutrally.
- The photon crossing time in Sec. VIII is now limited to long-wavelength photon wavepackets, and excludes the Lieb–Robinson velocity.
- Fixed the punctuation of the description-list labels.
- Reduced the repeated statements that the two published values cannot both hold.

## 6. References and context (§6)

- Naik et al. is updated to the journal version.
- Jersák, Neuhaus and Zerwas, PLB 133, 103 (1983) is added. The new paragraph on the confinement threshold says:
  - the renormalized coupling near the confinement transition of Wilson's theory on the hypercubic lattice is about 0.2;
  - our α = 0.27 exceeds that value in a phase that Monte Carlo shows to be deconfined;
  - so the threshold is not universal, since the monopole action depends on the lattice realization.
- The GFMC algorithm is now described in enough detail to reproduce it: rates, branching, population control, time step, walker number, and projection and forward-walking times.

## 7. Novelty

We agree with the referee's reading. The principal new theoretical results are the local spectral bound for spin ice and its quantitative consequences, and the abstract and introduction now say so.
