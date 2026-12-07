"""e^2 from electric-flux-sector ground-state energies (GFMC mixed estimator, exact for the energy).
Maxwell (Pace et al. eq. 4) on a cubic L-torus, a = 1:  E(phi) - E(0) = 2 pi e^2 |phi|^2 / L.
Usage: python3 fluxfit.py L prefix   (files prefix_f000.out, prefix_f100.out, ...)"""
import sys, numpy as np
L = int(sys.argv[1]); pre = sys.argv[2]
secs = {"000": 0, "100": 1, "110": 2, "111": 3, "200": 4}
def energy(fn, skip=20):
    E = np.array([float(l.split()[5]) for l in open(fn) if l.startswith("FW")][skip:])
    # blocking for autocorrelation: blocks of 20 cycles
    nb = len(E) // 20; B = E[:nb * 20].reshape(nb, 20).mean(1)
    return E.mean(), B.std() / np.sqrt(nb)
res = {}
for s, p2 in secs.items():
    try: res[s] = (p2,) + energy(f"{pre}_f{s}.out")
    except FileNotFoundError: pass
E0, e0 = res["000"][1:]
xs, ys, es = [], [], []
print(f"L = {L}:  E(0) = {E0:.4f} +- {e0:.4f}")
for s, (p2, E, e) in res.items():
    if p2 == 0: continue
    dE = E - E0; de = np.hypot(e, e0)
    print(f"  phi = {s}: |phi|^2 = {p2}, dE = {dE:.4f} +- {de:.4f},  e^2 from this sector = {dE * L / (2 * np.pi * p2):.4f} +- {de * L / (2 * np.pi * p2):.4f}")
    xs.append(p2); ys.append(dE); es.append(de)
xs, ys, es = map(np.array, (xs, ys, es))
w = 1 / es**2
slope = (w * xs * ys).sum() / (w * xs * xs).sum(); eslope = 1 / np.sqrt((w * xs * xs).sum())
print(f"  fit through origin: e^2 = {slope * L / (2*np.pi):.4f} +- {eslope * L / (2*np.pi):.4f}   (Pace et al.: 0.040)")
chi2 = (w * (ys - slope * xs)**2).sum(); print(f"  chi2 = {chi2:.2f} for {len(xs) - 1} dof (linearity in |phi|^2 = Maxwell regime)")
