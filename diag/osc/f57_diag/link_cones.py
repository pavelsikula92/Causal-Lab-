"""F5.7a (development, decides nothing): do the links of the grown order respect the cone of the metric they are meant
to sprinkle? Static well (L_extra = the load's continuum L at t = 12), no field. For every link (u, v): d / (Pi^2 dt)
with Pi^2 read at the coordinate midpoint of the continuum L (1 = on the metric's null cone), split by whether the
growth rule could read Pi^2 from a non-empty midpoint bin (else it falls back to the parent's Pi_u^2).
    python diag/osc/f57_diag/link_cones.py RHO [GEO]   (GEO 7: cone from both ends, diagnosis)"""
import sys, math, pickle, numpy as np
sys.path.insert(0, ".")
from diag.osc import f57_passive_dev as P, f57_continuum_ref as CR
B3, FG, B0 = P.B3, P.FG, P.B0
rho = float(sys.argv[1]); GEO = int(sys.argv[2]) if len(sys.argv) > 2 else 3; T, X, Lmin, bt, bx = 6.0, 10.0, -1.2, 0.25, 0.5
t, x, y = B3.sprinkle_pyramid(rho * math.exp(-Lmin), X, X, T, 5)
mark = np.random.default_rng(6).uniform(0, 1, t.size)
tg, rg, Ls = CR.load_L(12.0, 0.01, 40.0, 1.5, 2 * X + 8); Lst = Ls[-1]
Lx = np.interp(np.hypot(x, y), rg, Lst)
wL = B0.weight_table("B", rho, B3.CALIB); tc = 1.15 * (12.0 * 25.0 / (math.pi * rho)) ** (1.0 / 3.0)
real, phi, L, Pi, q, ls, le, links, over = FG.grow(t, x, y, mark, np.zeros(t.size), rho, 1.0, 0.0, wL, tc * tc, Lmin,
                                                   -2.0, -1.0, X, X, bt, bx, bx, True, 0.0, Lx, np.zeros(t.size), 0.0, GEO)
R = np.nonzero(real)[0]
cnt = np.zeros((int(T / bt) + 2, int(2 * X / bx) + 1, int(2 * X / bx) + 1), int)
np.add.at(cnt, ((t[R] / bt).astype(int), ((x[R] + X) / bx).astype(int), ((y[R] + X) / bx).astype(int)), 1)
vs = np.repeat(np.arange(t.size), le - ls)[np.repeat(real, le - ls)] if False else None
vs, us = [], []
for v in R:
    vs.extend([v] * (le[v] - ls[v])); us.extend(links[ls[v]:le[v]].tolist())
vs = np.array(vs); us = np.array(us)
dt = t[vs] - t[us]; d = np.hypot(x[vs] - x[us], y[vs] - y[us])
xm, ym, tm = 0.5 * (x[us] + x[vs]), 0.5 * (y[us] + y[vs]), 0.5 * (t[us] + t[vs])
Lmid = np.interp(np.hypot(xm, ym), rg, Lst)
ratio = d / (dt * np.exp(2 * Lmid))
filled = cnt[(tm / bt).astype(int), ((xm + X) / bx).astype(int), ((ym + X) / bx).astype(int)] > 0
inwell = np.hypot(xm, ym) < 3
print(f"geo {GEO}, rho {rho:g}: {vs.size} links; link dt mean {dt.mean():.2f}, median {np.median(dt):.2f}; tau_cut {tc:.2f}; "
      f"empty midpoint bins for {np.mean(~filled):.2f} of the links")
out = {}
for nm, m in (("midpoint r < 3", inwell), ("midpoint r >= 3", ~inwell)):
    for fn, f in (("bin filled", filled), ("fallback Pi_u", ~filled)):
        mm = m & f
        print(f"  {nm:16s} {fn:14s}: n {mm.sum():7d}  d/(Pi_mid^2 dt) > 1: {np.mean(ratio[mm] > 1):.3f}, > 1.05: "
              f"{np.mean(ratio[mm] > 1.05):.3f}, max {ratio[mm].max():.3f}")
        out[(nm, fn)] = dict(n=int(mm.sum()), gt1=float(np.mean(ratio[mm] > 1)), gt105=float(np.mean(ratio[mm] > 1.05)),
                             mx=float(ratio[mm].max()))
out.update(links=int(vs.size), dt_mean=float(dt.mean()), empty=float(np.mean(~filled)),
           well_gt1=float(np.mean(ratio[inwell] > 1)), well_gt105=float(np.mean(ratio[inwell] > 1.05)))
pickle.dump(out, open(f"diag/out/f57_diag/linkcones_rho{rho:g}_g{GEO}.pkl", "wb"))
