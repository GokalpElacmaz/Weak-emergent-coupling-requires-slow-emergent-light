"""Finite-k extrapolation of alpha_corr(k) and c_corr(k): weighted fits a0 + a2 k^2 over all shells of the
reliable runs (432 and 1024 sites), for several k cutoffs. Writes kfit.txt."""
import numpy as np
rows = [l.split() for l in open("alpha_table.txt")]
runs = {"g432.out": 432, "g1024L.out": 1024, "g1024F.out": 1024, "g128.out": 128}
data = [(runs[r[1]], float(r[2]), float(r[3]), float(r[4]), float(r[5]), float(r[6])) for r in rows if r[1] in runs]
def fit(xs, ys, es, order=2):
    A = np.vstack([np.ones_like(xs), xs**2]).T if order == 2 else np.ones((len(xs), 1))
    W = np.diag(1 / es**2); cov = np.linalg.inv(A.T @ W @ A); p = cov @ A.T @ W @ ys
    chi2 = ((ys - A @ p)**2 / es**2).sum(); return p, np.sqrt(np.diag(cov)), chi2, len(xs) - A.shape[1]
out = open("kfit.txt", "w")
for sizes in ((432, 1024), (128, 432, 1024)):
    for kmax in (2.3, 2.8, 3.2, 4.5):
        d = np.array([x for x in data if x[0] in sizes and x[1] <= kmax])
        for col, name in ((2, "alpha"), (4, "c")):
            ok = np.isfinite(d[:, col]) & (d[:, col + 1] > 0)
            k, y, e = d[ok, 1], d[ok, col], d[ok, col + 1]
            p, pe, chi2, dof = fit(k, y, e)
            q, qe, chi2c, dofc = fit(k, y, e, order=0)
            line = f"sizes {sizes} kmax {kmax}: {name}: const {q[0]:.4f}({qe[0]:.4f}) chi2/dof {chi2c:.1f}/{dofc} | a0+a2k^2: a0 = {p[0]:.4f}({pe[0]:.4f}) a2 = {p[1]:+.4f}({pe[1]:.4f}) chi2/dof {chi2:.1f}/{dof}"
            print(line); out.write(line + "\n")
