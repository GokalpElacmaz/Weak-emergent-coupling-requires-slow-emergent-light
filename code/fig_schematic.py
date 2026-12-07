"""Schematic: up-tetrahedron t, its four down-neighbours d_s, minority sites, and one alive hexagon,
in the 5-alive local state sigma = (-,-,+,+), minorities (u0,u1,u2,u3) = (1,2,1,1)."""
import itertools, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa
plt.rcParams.update({"font.size": 8, "font.family": "serif", "mathtext.fontset": "cm"})
b = [np.zeros(3), np.array([0, .25, .25]), np.array([.25, 0, .25]), np.array([.25, .25, 0])]
def down(s): return {u: 2 * b[s] - b[u] for u in range(4)}
fcc = lambda v: np.allclose(np.mod(2 * v, 1), 0) and np.isclose(np.mod(2 * v.sum(), 2), 0)
def sub(p): return [u for u in range(4) if fcc(p - b[u])][0]
def up_of(p): u = sub(p); return {v: p - b[u] + b[v] for v in range(4)}
sig = [-1, -1, 1, 1]; mino = [1, 2, 1, 1]
spin = {tuple(b[s]): sig[s] for s in range(4)}
for s in range(4):
    for u in range(4):
        if u != s: spin[tuple(down(s)[u])] = sig[s] if u == mino[s] else -sig[s]
def hexagon(i, j, m):
    p0, p3 = down(i)[m], down(j)[m]
    for x in up_of(p0).values():
        for y in up_of(p3).values():
            ring = [x, p0, b[i], b[j], p3, y]
            if len({tuple(np.round(r, 6)) for r in ring}) < 6 or not np.isclose(((y - x)**2).sum(), 1 / 8): continue
            if np.linalg.matrix_rank(np.array([r - ring[0] for r in ring[1:]]), tol=1e-9) != 2: continue
            return ring
fig = plt.figure(figsize=(3.4, 3.0)); ax = fig.add_subplot(111, projection="3d")
def tet(pts, **kw):
    for a, c in itertools.combinations(pts, 2): ax.plot(*zip(a, c), **kw)
tet(b, color="k", lw=1.6)
for s in range(4): tet(list(down(s).values()), color="0.55", lw=0.8)
# one alive hexagon: H_{0 2 3}? find an alive one: sigma_i != sigma_j and m not minority of d_i, d_j
for i, j in itertools.product((0, 1), (2, 3)):
    ms = [m for m in range(4) if m not in (i, j) and mino[i] != m and mino[j] != m]
    if ms: hi, hj, hm = i, j, ms[0]; break
ring = hexagon(hi, hj, hm)
R = np.array(ring + [ring[0]]); ax.plot(R[:, 0], R[:, 1], R[:, 2], color="k", lw=1.2, ls="--")
for p in (ring[0], ring[5]): ax.scatter(*p, s=14, color="0.5", depthshade=False)
pts = {k: np.array(k) for k in spin}
for k, v in spin.items():
    p = np.array(k)
    ax.scatter(*p, s=26, color="k" if v > 0 else "white", edgecolors="k", linewidths=0.8, depthshade=False, zorder=5)
for s in range(4):
    p = down(s)[mino[s]]; ax.scatter(*p, s=90, facecolors="none", edgecolors="k", marker="s", linewidths=0.8, depthshade=False)
import matplotlib.patheffects as pe
halo = [pe.withStroke(linewidth=2.2, foreground="white")]
# Tailored offsets in 3D coordinates so every label sits cleanly in open space
off_s = [
    np.array([-0.025, -0.055, -0.062]),  # 0: cleanly below-left of site 0
    np.array([0.000, 0.042, 0.002]),     # 1: cleanly in open space right of site 1
    np.array([0.015, 0.032, 0.015]),     # 2: cleanly to right of site 2
    np.array([0.020, 0.038, -0.015]),    # 3: cleanly to right of site 3
]
for s in range(4):
    ax.text(*(b[s] + off_s[s]), f"{s}", fontsize=8.5, weight="bold", path_effects=halo, zorder=10)
# Place d_0..d_3 outside each down-tetrahedron in open white space
off_d = [
    np.array([-0.08, -0.155, -0.05]),    # d_0: outside left edge of d_0
    np.array([0.00, 0.07, 0.145]),       # d_1: cleanly above top edge of d_1
    np.array([-0.02, 0.25, 0.09]),       # d_2: cleanly to right of d_2's rightmost vertex
    np.array([0.02, 0.16, -0.06]),       # d_3: cleanly outside right edge of d_3
]
for s in range(4):
    c = np.mean(list(down(s).values()), axis=0)
    ax.text(*(c + off_d[s]), rf"$d_{s}$", fontsize=8.5, color="0.25", path_effects=halo, zorder=10)
ax.view_init(elev=26, azim=-34); ax.set_axis_off(); ax.set_box_aspect((1, 1, 1))
fig.tight_layout(pad=0)
fig.savefig("../paper/fig_schematic.pdf")
print("drawn hexagon H_{%d%d%d}" % (hi, hj, hm))
