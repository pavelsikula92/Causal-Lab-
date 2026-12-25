"""R1c (branch R, decides nothing): a derivative-free form of the diamond identity, tested on a sprinkling.
Continuum (from F = f(t+s) - f(t-s)): the mean of phi over the equator sphere of D(w, v) equals the mean of phi along
the axis w -> v (the mean value property of Asgeirsson's type):
    M_eq(w, v) = (1/tau) int_w^v phi dtau(axis).
Discrete readouts: the equator events E = {u in D(w,v): tau(w,u) <= tau_m, tau(u,v) <= tau_m} (coordinates, stage a);
the axis as the events of the longest chains from w to v (order only: events on any maximal chain), averaged."""
import sys, math
import numpy as np
sys.path.insert(0, 'diag/rbranch')
import r1_reconstruct as R

rng = np.random.default_rng(5)
rho = float(sys.argv[1]) if len(sys.argv) > 1 else 60.0
tau0, tau_m, vmax = 2.5, float(sys.argv[2]) if len(sys.argv) > 2 else 0.5, 0.3
t, X = R.sprinkle(rho, 4.0, 6.0, rng); F = R.phi(t, X)
tg = np.flatnonzero((t > 4.0) & (t < 5.5) & (np.max(np.abs(X), axis=1) < 1.0)); tg = rng.choice(tg, 80, replace=False)
rows = []
for iv in tg:
    tv, Xv = t[iv], X[iv]
    dt = tv - t; d2 = np.sum((Xv - X) ** 2, 1); tau2 = dt * dt - d2
    cand = np.flatnonzero((dt > 0) & (tau2 >= (0.95 * tau0) ** 2) & (tau2 < (1.05 * tau0) ** 2) & (d2 < (vmax * dt) ** 2))
    if cand.size == 0: continue
    iw = rng.choice(cand); tw, Xw = t[iw], X[iw]
    m = np.flatnonzero((t > tw) & (t < tv))
    a = (t[m] - tw) ** 2 - np.sum((X[m] - Xw) ** 2, 1); b = (tv - t[m]) ** 2 - np.sum((Xv - X[m]) ** 2, 1)
    D = m[(a > 0) & (b > 0)]
    a = (t[D] - tw) ** 2 - np.sum((X[D] - Xw) ** 2, 1); b = (tv - t[D]) ** 2 - np.sum((Xv - X[D]) ** 2, 1)
    eq = D[(a <= tau_m ** 2) & (b <= tau_m ** 2)]
    if eq.size < 3: continue
    # longest chains w -> v inside D (order only)
    idx = np.concatenate([[iw], D, [iv]]); tt = t[idx]; XX = X[idx]
    n = idx.size
    prec = lambda i, j: (tt[j] - tt[i]) > 0 and (tt[j] - tt[i]) ** 2 > np.sum((XX[j] - XX[i]) ** 2)
    f = np.zeros(n, int); bk = np.zeros(n, int)
    P = (tt[None, :] - tt[:, None] > 0) & ((tt[None, :] - tt[:, None]) ** 2 > np.sum((XX[None] - XX[:, None]) ** 2, -1))
    for j in range(n):
        pj = np.flatnonzero(P[:, j]); f[j] = (f[pj].max() + 1) if pj.size else 0
    for i in range(n - 1, -1, -1):
        si = np.flatnonzero(P[i, :]); bk[i] = (bk[si].max() + 1) if si.size else 0
    Lm = f[-1]; onmax = np.flatnonzero(f + bk == Lm)
    axis_ord = F[idx[onmax]].mean()
    # exact axis mean (continuum) for comparison
    ss = np.linspace(0, 1, 401); P_ax = Xw[None] + ss[:, None] * (Xv - Xw)[None]; T_ax = tw + ss * (tv - tw)
    axis_exact = np.trapezoid(R.phi(T_ax, P_ax), ss)
    rows.append((F[eq].mean(), axis_exact, axis_ord, eq.size, onmax.size, Lm))
r = np.array(rows)
d1 = r[:, 0] - r[:, 1]; d2 = r[:, 0] - r[:, 2]; d3 = r[:, 2] - r[:, 1]
print(f"rho {rho:g} tau {tau0} tau_m {tau_m}: n {len(r)}; equator events {r[:,3].mean():.0f}, max-chain events {r[:,4].mean():.0f} (L_max {r[:,5].mean():.1f})")
print(f"  M_eq - exact axis mean: {d1.mean():+.4f} +- {d1.std()/math.sqrt(len(d1)):.4f} (sd {d1.std():.4f}); field sd {np.std(r[:,1]):.3f}")
print(f"  M_eq - longest-chain mean: {d2.mean():+.4f} +- {d2.std()/math.sqrt(len(d2)):.4f} (sd {d2.std():.4f})")
print(f"  longest-chain mean - exact axis mean: {d3.mean():+.4f} (sd {d3.std():.4f}); corr(M_eq, exact) {np.corrcoef(r[:,0], r[:,1])[0,1]:.3f}")
