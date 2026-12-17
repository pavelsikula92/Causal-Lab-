"""conditional linear reference: given the realised source events, E[L(v)] = -kappa c sum_u Wbar(tau_uv) q(u) (flat,
Poisson-mean MV8 weight); per sprinkling n of L and of L_cond in the band."""
import sys, math, numpy as np
sys.path.insert(0, '.')
from scipy.stats import poisson
from core.order.sprinkle import derive_seed
from diag import b4_growth as G, b4_dev as D
P = dict(D.D1); rho = P["rho"]
W, ctd, c, tc2 = G.kernel(rho, P["mv"]); kk = np.arange(P["kmax"] + 1)
sg = np.linspace(0, math.sqrt(tc2), 2001)
wb = np.array([np.sum(W[:kk.size] * poisson.pmf(kk, rho * math.pi * s ** 4 / 24)) for s in sg])
edges = np.linspace(1.5, 3.5, 9); rc0 = 0.5 * (edges[1:] + edges[:-1])
def one(s, k):
    seed = derive_seed(41000, "B4dev", s)
    o = G.task(P, seed, k)
    t, x, y, z, mark = G.sprinkle_cyl(rho * math.exp(-2 * P["Lmin"]), P["R"], P["T"], seed)
    tr = o["t"]; idx = np.searchsorted(t.astype(np.float32), tr)  # realised candidates
    ok = np.all(t[idx].astype(np.float32) == tr); assert ok
    r = np.sqrt(x*x+y*y+z*z)
    q = G.smooth(t, P["t1"], P["t2"]) * G.q0(r, P["Q"], P["a"])
    src = idx[q[idx] > 0]
    L = o["L"].astype(float); rr = o["r"].astype(float)
    m = (rr >= 1.5) & (rr < 3.5) & (tr >= 6) & (tr < 7)
    v = idx[m]
    Lc = np.zeros(v.size)
    for j0 in range(0, v.size, 500):
        vv = v[j0:j0+500]
        dt = t[vv][:, None] - t[src][None, :]
        d2 = (x[vv][:, None]-x[src])**2 + (y[vv][:, None]-y[src])**2 + (z[vv][:, None]-z[src])**2
        tau2 = dt*dt - d2
        ok = (dt > 0) & (tau2 > 0) & (tau2 <= tc2)
        ww = np.where(ok, np.interp(np.sqrt(np.clip(tau2, 0, None)), sg, wb), 0.0)
        Lc[j0:j0+500] = -k * c * (ww * q[src][None, :]).sum(1)
    Lm, Lcm, rcs = [], [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        mm = (rr[m] >= lo) & (rr[m] < hi); Lm.append(L[m][mm].mean()); Lcm.append(Lc[mm].mean()); rcs.append(rr[m][mm].mean())
    Lm, Lcm = np.array(Lm), np.array(Lcm)
    n = -np.polyfit(np.log(rcs), np.log(-Lm), 1)[0]; nc = -np.polyfit(np.log(rcs), np.log(-Lcm), 1)[0]
    return n, nc, Lm / Lcm
for k in (0.01, 0.25, 0.5):
    R = [one(s, k) for s in range(16)]
    n = np.array([a[0] for a in R]); nc = np.array([a[1] for a in R]); pr = np.array([a[2] for a in R])
    print(f"kQ {k}: n {n.mean():.3f} +- {n.std()/4:.3f}; n_cond {nc.mean():.3f} +- {nc.std()/4:.3f}; n - n_cond {np.mean(n-nc):+.4f} +- {np.std(n-nc)/4:.4f}")
    print("   L/L_cond by bin:", np.round(pr.mean(0), 4), "se", np.round(pr.std(0)/4, 4).max())
