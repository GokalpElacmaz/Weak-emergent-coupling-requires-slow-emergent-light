"""Figure 1 of the PRB draft: the (alpha, c) plane of quantum spin ice with the rigorous bounds."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 8, "font.family": "serif", "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "mathtext.fontset": "cm"})
Bq, Bc, Bed = np.pi * 4.25701 / 3, 5 * np.pi / 3, 4 * np.pi * 0.189
plt.rcParams["hatch.linewidth"] = 0.4
a = np.linspace(0, 0.32, 400)
fig, ax = plt.subplots(figsize=(3.4, 2.55))
ymax = 0.75
ax.fill_between(a, Bc * a, ymax, color="0.82", lw=0, zorder=0)
ax.fill_between(a, Bq * a, Bc * a, color="0.93", lw=0, hatch="///", edgecolor="0.6", zorder=0)
ax.plot(a, Bc * a, color="0.35", lw=1.0)
ax.plot(a, Bq * a, color="0.0", lw=1.3)
ax.plot(a, Bed * a, color="0.45", lw=1.0, ls=(0, (4, 2)))
# fixed-charge curves c = e^2/(hbar alpha): alpha was obtained from c at fixed e^2
al = np.linspace(0.04, 0.32, 300)
ax.plot(al, 0.040 / al, ":", color="0.45", lw=0.9); ax.plot(al, 0.138 / al, ":", color="k", lw=0.9)
cs = np.linspace(0.45, 0.57, 50); ax.plot(0.040 / cs, cs, "-", color="0.25", lw=2.2, solid_capstyle="butt")
ax.plot([0.078], [0.51], "o", ms=4.5, color="k", mfc="white", mew=1.0, zorder=5)
ax.errorbar([0.27], [0.48], xerr=[0.03], yerr=[0.03], fmt="s", ms=4.5, color="k", mfc="k", capsize=2, lw=0.8, zorder=6)
ax.text(0.016, 0.502, "published", fontsize=7)
ax.text(0.236, 0.405, "this work", fontsize=7)
ax.text(0.205, 0.215, r"$e^2=0.040$", fontsize=6.5, color="0.4"); ax.text(0.258, 0.59, r"$e^2=0.138$", fontsize=6.5)
ax.text(0.012, 0.30, r"$c=5.24\,\alpha$", fontsize=7, color="0.2")
ax.text(0.138, 0.545, r"$c=4.46\,\alpha$", fontsize=7.5)
ax.text(0.158, 0.312, r"$c=2.38\,\alpha$ (QMC $\mathcal{K}$)", fontsize=6.2, color="0.3", rotation=31)
ax.set_xlim(0, 0.32); ax.set_ylim(0, ymax)
ax.set_xlabel(r"fine-structure constant $\alpha$")
ax.set_ylabel(r"speed of light $c$ $(ag/\hbar)$")
fig.tight_layout(pad=0.3)
out = "../paper/fig_bound.pdf"
fig.savefig(out)
print("wrote", out)
