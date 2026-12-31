"""F5.7a development (decides nothing): is the chain statistic P(n | tau) of the grown order the same in the static
well of the load as on the flat order? The kernel weight w(n) of variant B was calibrated on the flat sprinkling; if
P(n | tau) shifts with Pi, the same n stands for another proper interval and the retarded sum is mis-weighted.

The same candidates and marks, two orders, no field (phi0 = 0, kappa = 0): "well" (L_extra = the load's continuum L at
t = 12, static: cones, proper time and thinning from it) and "flat" (L_extra = 0). For target events v in regions by
the distance r from the load (late times), the longest chain n(u, v) to every realised ancestor u (backward dynamic
programme through the links, n = 1 for the links of v), the proper time tau(u, v) of the static metric
-Pi^2 dt^2 + Pi^-2 dx^2 along the straight segment (Pi averaged on it; weak field), and per tau bin:
  mean and sd of n, the number of ancestors per unit proper volume of the bin (should be rho), and the kernel sum
  (1/rho) sum w(n) per unit proper volume of the bin (the Green weight density); ancestors within static-frame proper
  time TW of v.
    python diag/osc/f57_diag/chain_stats.py RHO SEED
"""
import sys, math, pickle
import numpy as np
sys.path.insert(0, ".")
from diag.osc import f57_passive_dev as P, f57_continuum_ref as CR
B3, FG, B0, derive_seed, nb = P.B3, P.FG, P.B0, P.derive_seed, P.B3._nb


@nb.njit(cache=True)
def chains(v, nr_real, ridx, ls, le, links, N):
    """n(u, v) for every candidate index u (0 = not an ancestor); ridx: realised candidates in time order."""
    n = np.zeros(N, np.int64)
    n[v] = 0
    mark = np.zeros(N, np.bool_)
    mark[v] = True
    best = np.zeros(N, np.int64)
    # walk realised events backwards from v
    for a in range(nr_real - 1, -1, -1):
        w = ridx[a]
        if not mark[w]:
            continue
        b = best[w]
        for e in range(ls[w], le[w]):
            p = links[e]
            if not mark[p] or best[p] < b + 1:
                best[p] = b + 1
                mark[p] = True
    for a in range(nr_real):
        w = ridx[a]
        if mark[w] and w != v:
            n[w] = best[w]
    return n


rho, s = float(sys.argv[1]), int(sys.argv[2])
T, X, Lmin = 8.0, 14.0, -1.2
seed = derive_seed(49100, "F57a_chains", rho, s)
t, x, y = B3.sprinkle_pyramid(rho * math.exp(-Lmin), X, X, T, seed)
mark = np.random.default_rng(derive_seed(seed, "marks")).uniform(0, 1, t.size)
r0 = np.hypot(x, y)
tg, rg, Ls = CR.load_L(12.0, 0.01, 40.0, 1.5, 2 * X + 8)
Lst = Ls[-1]
wL = B0.weight_table("B", rho, B3.CALIB); tc = 1.15 * (12.0 * 25.0 / (math.pi * rho)) ** (1.0 / 3.0)
tb = np.arange(0.0, 4.01, 0.25); nbin = tb.size - 1
TW = 3.0   # ancestors within static-frame proper time TW (inside the domain for t_v > 6.5)
tt_ = np.linspace(0, TW, 3001)
VOL = np.array([np.trapezoid(np.pi * (np.maximum(tt_ ** 2 - a_ ** 2, 0) - np.maximum(tt_ ** 2 - b_ ** 2, 0)), tt_)
                for a_, b_ in zip(tb[:-1], tb[1:])])   # proper 3-volume of {tau in [a, b), dt' <= TW} in 2+1
regions = {"r<1.5": (0.0, 1.5), "2.5-4": (2.5, 4.0), ">7": (7.0, 9.0)}
res = {}
for geo_name, Lx in (("well", np.interp(r0, rg, Lst)), ("flat", np.zeros(t.size))):
    real, phi, L, Pi, q, ls, le, links, over = FG.grow(t, x, y, mark, np.zeros(t.size), rho, 1.0, 0.0, wL, tc * tc, Lmin,
                                                       -2.0, -1.0, X, X, 0.25, 0.5, 0.5, True, 0.0, Lx, np.zeros(t.size),
                                                       0.0, 3)
    ridx = np.nonzero(real)[0]
    rng = np.random.default_rng(s + 7)
    for reg, (lo, hi) in regions.items():
        cand = ridx[(t[ridx] > 6.5) & (t[ridx] < 7.5) & (r0[ridx] >= lo) & (r0[ridx] < hi)]
        tv = rng.choice(cand, size=min(25, cand.size), replace=False)
        acc = {"n": [[] for _ in range(nbin)], "cnt": np.zeros(nbin), "wsum": np.zeros(nbin), "vol": np.zeros(nbin)}
        for v in tv:
            n = chains(v, ridx.size, ridx, ls, le, links, t.size)
            us = np.nonzero(n > 0)[0]
            # proper time along the straight segment, Pi averaged on 11 points (static L)
            ss = np.linspace(0, 1, 11)[:, None]
            xs_ = x[us] + ss * (x[v] - x[us]); ys_ = y[us] + ss * (y[v] - y[us])
            Pib = np.exp(np.interp(np.hypot(xs_, ys_), rg, Lst if geo_name == "well" else 0 * Lst)).mean(0)
            dt = t[v] - t[us]; d2 = (x[v] - x[us]) ** 2 + (y[v] - y[us]) ** 2
            tau = np.sqrt(np.maximum(Pib ** 2 * dt ** 2 - d2 / Pib ** 2, 0.0))
            ib = np.searchsorted(tb, tau) - 1
            ok = (ib >= 0) & (ib < nbin) & (Pib * dt <= TW)   # static-frame proper time difference <= TW
            for i in range(nbin):
                m = ok & (ib == i)
                acc["n"][i].extend(n[us[m]].tolist())
                acc["cnt"][i] += m.sum()
                acc["wsum"][i] += (wL[np.minimum(n[us[m]], wL.size - 1)]).sum() / rho
            acc["vol"] += VOL
        res[(geo_name, reg)] = acc
        print(geo_name, reg, "targets", tv.size, flush=True)
pickle.dump({"tb": tb, "res": {k: {"n": [np.array(z) for z in v["n"]], "cnt": v["cnt"], "wsum": v["wsum"], "vol": v["vol"]}
                               for k, v in res.items()}},
            open(f"diag/out/f57_diag/chainstats_rho{rho:g}_s{s}.pkl", "wb"))
print("done", flush=True)
