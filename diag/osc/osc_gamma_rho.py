"""B4-O step 1d (decides nothing): the friction gamma that fits the order's oscillon, per sprinkling and density.
Reads diag/out/osc2p1/*.pkl (osc_2p1_batch); fits phi_tt + g phi_t = lap phi - sin phi on the binned mean field over
the core r < 4; prints the best g (parabola through the grid minimum), its rms, and the bare rms."""
import glob, math, os, pickle, sys
import numpy as np
from diag.osc import osc_2p1_order as O
from diag.osc.osc_damping_fit import radial

G = np.array([-0.03, -0.02, -0.01, -0.005, 0.0, 0.005, 0.01, 0.015, 0.02, 0.025, 0.03, 0.04])
I0 = 4
CACHE = {}


def pred_tab(g, T, tc, rc):
    key = (g, T)
    if key not in CACHE:
        tg, rg, tab = radial(3.0, 3.0, T, 1.0, g)
        CACHE[key] = np.array([[O.interp(tg, rg, tab, np.array([a]), np.array([b]))[0] for b in rc] for a in tc])
    return CACHE[key]


rows = {}
for fn in sorted(glob.glob("diag/out/osc2p1/*.pkl")):
    d = pickle.load(open(fn, "rb"))
    tb, rb, mean = d["tb"], d["rb"], d["mean"]
    tc, rc = 0.5 * (tb[1:] + tb[:-1]), 0.5 * (rb[1:] + rb[:-1]); core = rc < 4.0; T = float(tb[-1])
    rms = np.array([math.sqrt(np.nanmean((mean - pred_tab(g, T, tc, rc))[:, core] ** 2)) for g in G])
    i = int(np.argmin(rms)); i = min(max(i, 1), len(G) - 2)
    x, y = G[i - 1:i + 2], rms[i - 1:i + 2]
    cf = np.polyfit(x, y, 2); gb = -cf[1] / (2 * cf[0]) if cf[0] > 0 else G[np.argmin(rms)]
    s2 = float(np.nanmean(d["s2"][tc > 1.0]))
    rows.setdefault(d["rho"], []).append((gb, rms.min(), rms[I0], s2))
    print(f"{os.path.basename(fn)}: best gamma {gb:.4f} (rms {rms.min():.3f}; bare {rms[I0]:.3f}); s^2 {s2:.3f}", flush=True)
ens = {}
for fn in sorted(glob.glob("diag/out/osc2p1/*.pkl")):
    d = pickle.load(open(fn, "rb")); ens.setdefault(d["rho"], []).append(d)
for rho, ds in sorted(ens.items()):
    d = ds[0]; tb, rb = d["tb"], d["rb"]; tc, rc = 0.5 * (tb[1:] + tb[:-1]), 0.5 * (rb[1:] + rb[:-1]); core = rc < 4.0
    mean = np.nanmean([x["mean"] for x in ds], axis=0); T = float(tb[-1])
    rms = np.array([math.sqrt(np.nanmean((mean - pred_tab(g, T, tc, rc))[:, core] ** 2)) for g in G])
    print(f"rho {rho:g} ensemble mean of {len(ds)}: rms by gamma " + " ".join(f"{g:+.3f}:{v:.3f}" for g, v in zip(G, rms)))
    late = tc > 10
    rl = np.array([math.sqrt(np.nanmean((mean - pred_tab(g, T, tc, rc))[late][:, core] ** 2)) for g in G])
    print(f"   late slabs (t > 10): " + " ".join(f"{g:+.3f}:{v:.3f}" for g, v in zip(G, rl)))
for rho, R in sorted(rows.items()):
    g = np.array([r[0] for r in R])
    print(f"rho {rho:g}: gamma {g.mean():.4f} +- {g.std(ddof=1) / math.sqrt(g.size) if g.size > 1 else float('nan'):.4f} "
          f"(n {g.size}); rms best {np.mean([r[1] for r in R]):.3f}, bare {np.mean([r[2] for r in R]):.3f}; s^2 {np.mean([r[3] for r in R]):.3f}")
