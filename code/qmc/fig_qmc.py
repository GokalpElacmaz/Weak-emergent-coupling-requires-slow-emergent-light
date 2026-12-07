"""Fig. 2 of the PRB draft: numerical evidence. (a) flux-sector gaps vs 2 pi |F|^2 V (slope = e^2),
(b) alpha(k) from the structure factor, (c) imaginary-time decay at the smallest k on 1024 sites."""
import numpy as np, matplotlib, os
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 8, "font.family": "serif", "mathtext.fontset": "cm", "axes.linewidth": 0.6})
def en(fn, skip=20):
    E = np.array([float(l.split()[5]) for l in open(fn) if l.startswith("FW")][skip:]); nb = len(E) // 20
    return E.mean(), E[:nb * 20].reshape(nb, 20).mean(1).std() / np.sqrt(nb)
fig, ax = plt.subplots(1, 3, figsize=(7.0, 2.3))
# (a)
p2 = {"100": 1, "110": 2, "111": 3, "200": 4}
for L, pre, mk in ((3, "e432", "o"), (4, "e1024", "s"), (5, "e2000", "^")):
    if not os.path.exists(f"{pre}_f000.out"): continue
    E0, e0 = en(f"{pre}_f000.out"); xs, ys, es = [], [], []
    for s, q in p2.items():
        fn = f"{pre}_f{s}.out"
        if not os.path.exists(fn): continue
        E, e = en(fn); xs.append(2 * np.pi * q / L); ys.append(E - E0); es.append(np.hypot(e, e0))
    ax[0].errorbar(xs, ys, yerr=es, fmt=mk, ms=3.5, mfc="white", color="k", lw=0.7, capsize=1.5, label=f"{16*L**3} sites")
x64 = 2 * np.pi * np.array([0.5, 1.5]); y64 = np.array([0.807, 1.376])
ax[0].plot(x64, y64, "x", color="0.4", ms=5, label="64 sites (ED)")
xx = np.linspace(0, 9.5, 10)
ax[0].plot(xx, 0.138 * xx, "-", color="k", lw=1.0); ax[0].plot(xx, 0.040 * xx, "--", color="0.5", lw=1.0)
ax[0].text(6.2, 0.70, r"$e^2=0.138$", fontsize=7); ax[0].text(6.2, 0.13, r"$e^2=0.040$", fontsize=7, color="0.4")
ax[0].set_xlabel(r"$2\pi|\mathbf{F}|^2V$"); ax[0].set_ylabel(r"$E(\phi)-E(0)$  $(g)$"); ax[0].legend(fontsize=6, frameon=False, loc="upper left")
ax[0].set_title("(a) flux sectors", fontsize=8, loc="left")
# (b)
rows = [l.split() for l in open("alpha_table.txt")]
for run, mk, lab in (("g432.out", "o", "432"), ("g1024L.out", "s", "1024"), ("g1024F.out", "D", r"1024, $t_{\rm fw}=12$")):
    d = np.array([[float(r[2]), float(r[3]), float(r[4])] for r in rows if r[1] == run])
    ax[1].errorbar(d[:, 0], d[:, 1], yerr=d[:, 2], fmt=mk, ms=3.2, mfc="white", color="k", lw=0.7, capsize=1.5, label=lab)
ax[1].axhspan(0.262 - 0.008, 0.262 + 0.008, color="0.85", lw=0); ax[1].axhline(0.078, ls="--", color="0.5", lw=1.0)
ax[1].text(0.3, 0.09, "published 0.078", fontsize=7, color="0.4")
ax[1].set_xlim(0, 4.5); ax[1].set_ylim(0, 0.33); ax[1].set_xlabel(r"$ka$"); ax[1].set_ylabel(r"$ka/4\pi S(\mathbf{k})$ (corrected)")
ax[1].legend(fontsize=6, frameon=False, loc="lower right"); ax[1].set_title(r"(b) $\alpha$ from $S(\mathbf{k})$", fontsize=8, loc="left")
# (c)
rowsC = [l.split() for l in open("g1024L.out") if l.startswith("FW")][3:]
j = rowsC[0].index("C"); C = np.array([[float(x) for x in r[j + 1:]] for r in rowsC]).reshape(len(rowsC), 4, 11)
t = np.arange(11) * 0.3; m = C[:, 0, :].mean(0); e = C[:, 0, :].std(0) / np.sqrt(len(C))
ax[2].errorbar(t, m / m[0], yerr=e / m[0], fmt="s", ms=3, mfc="white", color="k", lw=0.7, capsize=1.5, label=r"$ka=\pi/2$, 1024 sites")
sel = slice(1, 7); pf = np.polyfit(t[sel], np.log(m[sel]), 1); tt = np.linspace(0, 3, 50)
ax[2].plot(tt, np.exp(np.polyval(pf, tt)) / m[0], "-", color="k", lw=0.8)
ax[2].set_yscale("log"); ax[2].set_xlabel(r"$\tau$  $(\hbar/g)$"); ax[2].set_ylabel(r"$C(\mathbf{k},\tau)/C(\mathbf{k},0)$")
ax[2].legend(fontsize=6, frameon=False, loc="lower left"); ax[2].set_title(r"(c) photon decay", fontsize=8, loc="left")
fig.tight_layout(pad=0.4)
fig.savefig("../../paper/fig_qmc.pdf")
print("omega fit at smallest k:", -pf[0])
