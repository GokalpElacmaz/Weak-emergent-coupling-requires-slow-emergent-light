# Weak emergent coupling requires slow emergent light

I was trying to understand if there is any framework that makes speed of light emergent, I started investigating and seeing if there is a framework I could find. While conversing with Claude Opus 5.5, with its simulations came to the realization that the paper *"The Emergent Fine Structure Constant of Quantum Spin Ice Is Large"* by Salvatore D. Pace, Siddhardh C. Morampudi, Roderich Moessner, and Chris R. Laumann (*Phys. Rev. Lett.* **127**, 117205, 2021; [arXiv:2009.04499](https://arxiv.org/abs/2009.04499)) were not agreeing with our results. I am a Master's student and seeing that I will not be able to work on and understand the paper any time soon, I want to publish this repo. My previous experience with showing professors their potential errors is not good, however, the actual reason is of course, since I don't fully understand it, I can't defend the methodology. It could also be that the results here are wrong, which could have an interesting reason relevant for physicists in the field as well. Since I find it interesting, I will eventually learn it.

## Who did what

This repository, the working manuscript in `paper/main.pdf`, and all scripts were produced with two AI models.

- Claude Opus 5.5 derived the Hamiltonian magnetic-stiffness bound $c/\alpha \le 4\pi \mathcal{K} a/\hbar$, found the 15-orbit Perron-Frobenius bound $\mathcal{K} \le 0.355\,g$ for quantum spin ice, wrote the exact-diagonalization and Green's-function Monte Carlo code (`code/qmc/gfmc.c`), ran the simulations up to 2000 sites, and wrote the initial manuscript draft.
- Gemini 4 Neon audited every derivation, verification script, and Monte Carlo estimator, checked the published figures of Pace *et al.*, proved the lattice flux ceiling $|Q\boldsymbol{\phi}|^2 \le 4$ (`code/verify_flux_ceiling.py`) that accounts for the factor-of-four shift in $e^2$, added the Rokhsar-Kivelson ($\mu \to 1$) check, revised the manuscript, and assembled this repository.

No downloaded third-party papers are included here. In the manuscript, every claim is labeled as *proved*, *certified*, *argued*, or *numerical*.

## What this repository contains

For any cubic or pyrochlore lattice gauge theory with bounded ring-exchange terms in a deconfined compact U(1) phase, the emergent speed of light $c$ and the fine-structure constant $\alpha = e^2/(\hbar c)$ obey

$$\frac{c}{\alpha} \le \frac{4\pi \mathcal{K} a}{\hbar},$$

where $\mathcal{K}$ is the ground-state ring-exchange energy per plaquette and $a$ is the conventional cubic lattice constant. The constant $4\pi$ is reached by the Gaussian lattice photon and approached at weak coupling by compact U(1) lattice gauge theory.

For the minimal ring-exchange model of quantum spin ice, $H = -g \sum_h (W_h + W_h^\dagger)$ in the ice manifold, a counting argument gives $\mathcal{K} \le \frac{5}{12} g$ ($c/\alpha \le 5.24\,ag/\hbar$). Including the frustration between neighboring hexagons on the 486-state local graph gives a 15-orbit equitable quotient whose Perron root lowers the bound to

$$\mathcal{K} \le 0.3548\,g, \qquad \frac{c}{\alpha} \le 4.458\,\frac{ag}{\hbar}.$$

Pace *et al.* reported $e^2 = 0.040\,ag$, $c = 0.51(6)\,ag/\hbar$, and $\alpha = 0.078$ at $\mu = \zeta = 0$. At their central values, these give $c/\alpha = \hbar c^2/e^2 = 6.50\,ag/\hbar$, which is $1.46$ times the lattice bound above.

Sign-free continuous-time Green's-function Monte Carlo on periodic cubic tori of 432, 1024, and 2000 sites (benchmarked to $0.3\%$ against exact diagonalization on 32 and 64 sites) determines the parameters by two independent routes.

| Quantity | This work (GFMC) | Pace *et al.* (2021) |
| :--- | :---: | :---: |
| Ring energy $\mathcal{K}/g$ | $0.189(1)$ | -- |
| Squared charge $e^2\;(ag)$ | $0.14(1)$ | $0.040$ |
| Speed of light $c\;(ag/\hbar)$ | $0.48(3)$ | $0.51(6)$ |
| Fine-structure constant $\alpha$ | $0.27(3)$ | $0.078$ |
| $c/\alpha\;(ag/\hbar)$ | $1.8(2)$ | $6.5$ |
| Magnetic stiffness $\rho_m\;(ga)$ | $0.14(2)$ | $0.52$ |

Electric-flux sector gaps on 432 to 2000 sites give $e^2 = 0.14(1)\,ag$, which with $c = 0.48(3)\,ag/\hbar$ gives $\alpha = 0.29(3)$. The transverse electric structure factor $S(\mathbf{k}) = ka/(4\pi\alpha)$ on 432 and 1024 sites uses no flux sectors at all and gives $\alpha_S = 0.262(8)$.

## Where the discrepancy comes from

Under the conventions of Pace *et al.* (Eqs. (4) and (S1)-(S7) of arXiv:2009.04499), the link electric field is $E_l = \pm S^z_l = \pm 1/2$, and one winding loop shifts the flux vector $\boldsymbol{\phi}$ by one unit. Each 2-in, 2-out up-tetrahedron carries a dipole moment $\mathbf{p}_t = \sum_{j=0}^3 E_{t,j}\mathbf{d}_j$ of length $a/2$ along a Cartesian axis. Since a volume $V$ holds $4V/a^3$ up-tetrahedra and $Q\boldsymbol{\phi} = (a^2/V)\sum_{t} \mathbf{p}_t$, every ice configuration on any periodic cluster of any shape and size obeys

$$|Q\boldsymbol{\phi}|_1 \le 2, \qquad |Q\boldsymbol{\phi}|^2 \le 4.$$

Only the six fully polarized states reach $4$.

In Pace *et al.*, the inset of Fig. 2(a) plots data past $|Q\boldsymbol{\phi}|^2 = 10$, and Fig. 3(c) of the Supplemental Material labels flux sectors with $|Q\boldsymbol{\phi}|^2 = 7.11$, $8.4$, and $8.6$. Every one of these values exceeds $4$ and lies below $16$. Meanwhile, the vertical energy-density axis $a^3 u/g$ stays on the physical scale ($\approx 2.0\text{--}2.5$ at $|Q\boldsymbol{\phi}|^2 = 10$, consistent with the full-polarization ceiling $16\mathcal{K}/g \approx 3.0\text{--}3.4$ at $|Q\boldsymbol{\phi}|^2 = 16$).

This shows that the flux variable $Q\boldsymbol{\phi}$ evaluated in their numerical analysis was twice as large as the quantity defined in their equations. That happens if electric flux is counted in Pauli-spin units $\sigma^z = 2S^z = \pm 1$ instead of $S^z = \pm 1/2$, so that one winding loop shifts $\boldsymbol{\phi}$ by $2$ rather than $1$. Doubling $\boldsymbol{\phi}$ multiplies $|Q\boldsymbol{\phi}|^2$ by $4$, leaves $u = \Delta E/V$ and $c$ unchanged, and divides the fitted $e^2$ and $\alpha$ by $4$. Multiplying their $e^2 = 0.040\,ag$ by $4$ gives $0.160\,ag$ on 56 to 96 sites, which agrees with our 64-site exact diagonalization ($0.13\text{--}0.16\,ag$) and our 432 to 2000-site Monte Carlo ($0.14(1)\,ag$).

The Rokhsar-Kivelson limit ($\mu \to 1$, $\zeta = 0$) checks this independently. At $\mu = 1$ the exact ground state has $\mathcal{K}_{\rm RK} = f_{\rm ice}\,g \approx 0.172\,g$, which bounds $c/\alpha \le 4\pi f_{\rm ice}\,ag/\hbar \approx 2.16\,ag/\hbar$. Pace *et al.*'s fits along the $\mu$ axis give $c/\alpha = 6.50\,ag/\hbar$ all the way to $\mu \to 1$, three times that ceiling. Dividing by $4$ gives $1.63\,ag/\hbar$, below $2.16\,ag/\hbar$.

## What remains and what changes in Pace *et al.*

What stays intact:

- Their headline qualitative result still holds and becomes stronger. Quantum spin ice has a large, tunable emergent fine-structure constant, roughly $37$ times $1/137$ rather than $10$ times.
- Their speed of light, $c = 0.51(6)\,ag/\hbar$, does not use $\boldsymbol{\phi}$ and agrees with our GFMC value $0.48(3)\,ag/\hbar$ and earlier QMC ($0.6(1)\,ag/\hbar$).

What changes:

- The benchmark coupling of minimal quantum spin ice shifts by a factor of $3.5$ to $4$, from $\alpha \approx 0.078$ to $\alpha = 0.27(3)$ (with $e^2$ larger by $3.5$, the charge $e$ larger by $1.9$, and the Dirac monopole charge $m = e/2\alpha$ smaller by about $2$). Hydrogen-like spinon bound-state energies ($\propto \alpha^2$) are roughly an order of magnitude larger, and weak-coupling perturbation theory is much less controlled.
- Their conclusion that tuning the 3NN coupling $\zeta$ saturates the universal compact-U(1) confinement threshold $\alpha_c \approx 0.20$ at $\zeta \approx 1$ does not hold. With the factor of $4$ restored, the unperturbed deconfined phase at $\mu = \zeta = 0$ already sits at $\alpha = 0.27(3) > 0.20$. The apparent match to $\alpha_c \approx 0.20$ was an artifact of the factor-of-four shift in $e^2$, and the confinement coupling depends on the lattice realization.

## Files in this repository

```text
.
├── README.md
├── paper/
│   ├── main.tex                           # REVTeX 4.2 manuscript
│   ├── main.pdf                           # Compiled manuscript
│   ├── fig_bound.pdf                      # Fig. 1: (alpha, c) plane and bounds
│   ├── fig_schematic.pdf                  # Fig. 2: Local tetrahedron and alive hexagon
│   ├── fig_qmc.pdf                        # Fig. 3: GFMC flux sectors, S(k), and decay
│   └── review_history/                    # Earlier internal review notes
└── code/
    ├── run_all_checks.sh                  # Runs all symbolic checks and QMC fits
    ├── verify_analytic.py                 # 1D/3D bounds, XXZ checks, geometric tensor
    ├── verify_gaussian.py                 # Gaussian saturation and 1st-order compact U(1)
    ├── verify_five.py                     # 81-case proof of <= 5/12 flippable
    ├── verify_local_graph.py              # 486-state local graph, 15 orbits, certificate
    ├── verify_ir.py                       # Cubic symmetry and medium cancellation
    ├── verify_finite_twist.py             # Finite-cluster twist inequality
    ├── verify_flux_ceiling.py             # Proof of |Q phi|_1 <= 2 and |Q phi|^2 <= 4
    ├── qsi_ring.py                        # Pyrochlore ring-exchange cluster builder
    ├── fig_bound.py                       # Builds paper/fig_bound.pdf
    ├── fig_schematic.py                   # Builds paper/fig_schematic.pdf
    ├── diag_ed_twist/                     # 64-site ED under magnetic twist
    └── qmc/                               # Continuous-time GFMC code and raw outputs
        ├── gfmc.c                         # Projector GFMC simulator
        ├── Makefile
        ├── geom.py, export.py             # Cluster generators
        ├── gauss_calib.py                 # Gaussian diamond-lattice calibration
        ├── analyze.py, kfit.py            # Structure factor S(k), alpha_S, and c fits
        ├── fluxfit.py                     # Electric-flux-sector e^2 fit
        ├── ed_ref.py, ed_sectors.py       # 32- and 64-site ED benchmarks
        ├── fig_qmc.py                     # Builds paper/fig_qmc.pdf
        └── c*.txt, e*.out, g*.out, w*.out # Cluster files and production GFMC outputs
```

## How to verify

Requirements: Python 3 (`numpy`, `scipy`, `sympy`, `matplotlib`), a C compiler for `gfmc.c`, and `pdflatex` with `revtex4-2` to rebuild the PDF.

Run all symbolic proofs and Monte Carlo fits (under 30 seconds):

```bash
bash code/run_all_checks.sh
```

Run only the $|Q\boldsymbol{\phi}|^2 \le 4$ flux-ceiling check:

```bash
python3 code/verify_flux_ceiling.py
```

Build the GFMC code and regenerate the figures:

```bash
make -C code/qmc
(cd code && python3 fig_bound.py && python3 fig_schematic.py)
(cd code/qmc && python3 fig_qmc.py)
```

Rebuild the manuscript PDF:

```bash
(cd paper && pdflatex main.tex && pdflatex main.tex)
```

## Corrections

If you find an error in the conventions, the infrared hypotheses, the GFMC code, or our reading of Pace *et al.*, please open an issue.
