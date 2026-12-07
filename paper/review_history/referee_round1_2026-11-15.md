# Referee round 1 (internal, 2026-11-15): report and response

The referee was an independent agent. It had the draft, the text of Pace et al. and the scripts, and was not told our conclusions.

**Verdict:** major revision.
- The mathematics was independently confirmed: the local graph, the 15 orbits, the 7×7 certificate, the kill table, the geometry, the Gaussian saturation and every quoted number.
- The paper version before this round is `main_v2_pre_referee.tex`.

## Major issues and what changed

**1. The conflict probably sits in the charge, and is larger than 1.46.** The referee ran ED on two 64-site tori. We reran the BCC-shaped one (`code/diag_ed_twist/ed64_run.out`):
- ρ_m = 0.1636 g a, the same in the two directions tested (0.83 of the variational bound);
- Pace's sector formula on the same cluster gives e² = 0.129–0.144;
- Maxwell consistency then gives c ≈ 0.51–0.54, while e² = 0.040 would give c ≈ 0.29.

*Response:* added to Sec. V as an explicit illustration on which no claim rests, following the project rule that numerics only illustrate. The claim itself stays the rigorous factor 1.46. The sign-free QMC computation of ρ_m is named as the decisive test.

**Decision for the author:** should the paper make a numerical claim, α ≈ 0.25, backed by large-scale QMC?

**2. "Inconsistent with every published c" was wrong.** α = 0.078 was obtained from c = 0.51, so pairing it with other values of c is not meaningful. With e² = 0.040, the semiclassical c = 0.41 is consistent (c²/e² = 4.20 < 4.458).

*Response:* the comparison is now made between pairs (e, c) in the abstract, the introduction, Sec. V, Table I (new column ħc²/e²), the Fig. 1 caption and the conclusions.

**3. The finite-cluster inequality needs an embedding condition.** We confirmed it: 54 FCC vectors of length ≤ √2 a would identify two of the 40 star sites.

*Response:* the condition is now stated in Sec. V and given its own item in the Limits.

**4. "No infrared step on our side" was misleading.**

*Response:* reworded. The Maxwell form now enters only through the fitted expression, and the comparison is exactly as reliable as that fit.

**5. Novelty overstated.** The lattice step is the gauge analogue of the helicity-modulus bound (Fisher–Barber–Jasnow 1973). In Euclidean compact U(1) it bounds 1/e_R² by β⟨cos⟩ (Vettorazzo–de Forcrand 2004). The Gaussian identity c/α = 4πKa/ħ follows from known expressions (Benton–Sikora–Shannon 2012; Pace et al.).

*Response:* the objection paragraph now cites all three. The novelty list now claims the Hamiltonian form, in which c ≠ 1 turns the stiffness bound into a bound on c/α. The sentence "we have not found an inequality…" was removed.

**6. "Checkable by hand" needed the full table.**

*Response:* added Table II (15 orbits: representatives, sizes, quotient rows). The text now states that a constant vector works on the other orbits.

**7. The θ term.** H3 allows θ = π, which adds a nonnegative electric contribution to the twist energy.

*Response:* Eq. (10) is now ħc/4πα ≤ ρ_m ≤ 𝒦a, with equality on the left at θ = 0. Citation added: Naik–Hallén–Laumann, θ = 0 for the minimal model.

## Overclaims fixed

- **Abstract:** "We show" became "We argue"; the stiffness replaced "energy per unit volume"; "reached by the Gaussian photon, approached by compact U(1)".
- **"Prove without numerics"** became "prove, with a certificate small enough to check by hand".
- **Emergence inequality:** relabelled as argued.
- **Simulator cost:** scoped to the class of Eq. (5) and to (H1)–(H3).
- **Conclusions:** "will have to change" became "cannot both hold at their central values".

## Minor issues fixed

- Nonlinear corrections are smaller by (Φa²/A)².
- The Dicke state is reached after a sublattice rotation.
- Banerjee et al. is cited as a QMC study of microscopic models, and Huang et al. was added.
- The Lieb–Robinson sentence was corrected.
- ED ring energies are given as 0.20–0.22 g on two clusters.
- Shannon's value is described as "1.8 times its quoted uncertainty".
- The XXZ result is labelled "proved, given Bethe-ansatz v and K".
- The stale output for 13/32 in `verify_analytic.py` was relabelled.
- Bibliography: Hulthén No. 11; Godsil–Royle Sec. 9.3; added FBJ, VdF, BSS, Naik et al. and Huang et al.

## Effect on scores (#9)

| | before | after | reason |
|---|---|---|---|
| N | 7 | 6 | the lattice step is a known bound in Hamiltonian form |
| S | 7 | 7 | the logic is cleaner, and the ED illustration strengthens the applied claim |
| I | 7 | 7 | |
| P(result) | 90 | 92 | the scoping errors are removed |
| P(A) | 15 | 12 | the novelty is narrower; the paper would rise to about 25% if QMC confirms α ≈ 0.25 |
| P(A or B) | 88 | 88 | |
| Yield | 13.5 | 11.0 | |
