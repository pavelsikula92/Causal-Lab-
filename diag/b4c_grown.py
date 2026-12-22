"""B4c development: the chain-fall readout on the cached grown B4 orders (kappa Q 0.5 against 0 on the same
candidates), with the order's own radial gradient of L at the probes and the Newtonian g from its realised active mass.
    python -m diag.b4c_grown <which: dev|f52e|f52f> <n> <workers>"""
import math, sys
import numpy as np
from core.order.sprinkle import derive_seed
from core.stats.parallel import parallel_map
from diag import b4_dev as D, b4_growth as G, b4b_metrics as M
from diag import b4c_chainfall as CF
from diag.b4c_chainfall_batch import GEO

P = dict(D.D1)


def seed_of(which, s):
    return {"dev": lambda: derive_seed(41000, "B4dev", s), "f52e": lambda: derive_seed(0, "F5.2e", 30.0, s),
            "f52f": lambda: derive_seed(0, "F5.2f", 30.0, s)}[which]()


def own_gradient(o, r_band=(1.0, 2.0), t_band=(3.0, 7.0)):
    """d<L>/dr of the order's own realised events: a straight fit of L against r over the band."""
    t, r, L = o["t"].astype(float), o["r"].astype(float), o["L"].astype(float)
    m = (r >= r_band[0]) & (r < r_band[1]) & (t >= t_band[0]) & (t < t_band[1])
    return float(np.polyfit(r[m], L[m], 1)[0])


def job(which, s, k):
    seed = seed_of(which, s)
    out = {}
    for kp in (0.0, k):
        o = G.task(P, seed, kp)
        O = CF.grown_order(P, seed, o)
        out[kp] = (CF.chain_fall(P, O, seed, **GEO), own_gradient(o) if kp > 0 else 0.0,
                   M.source_mass(P, o))
    return s, out


if __name__ == "__main__":
    which, n, w = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    k = 0.5
    rows = parallel_map(job, [(which, s, k) for s in range(n)], w, lambda m: None, lambda i, r, d, N: None)
    gh = lambda R: np.sum(R[:, 0]) / np.sum(R[:, 1])
    d = np.array([gh(out[k][0]) - gh(out[0.0][0]) for s, out in rows])
    g1 = np.array([gh(out[k][0]) for s, out in rows]); g0 = np.array([gh(out[0.0][0]) for s, out in rows])
    go = np.array([out[k][1] for s, out in rows])
    m = np.array([out[k][2] / out[0.0][2] for s, out in rows])
    rm = np.concatenate([out[k][0][:, 5] for s, out in rows]).mean()
    kf = D.kernel_factor(P)
    gN = k * m.mean() / (4 * math.pi * rm ** 2) * float(kf(np.array([rm]))[0])
    se = lambda a: a.std(ddof=1) / math.sqrt(a.size)
    print(f"{which} ({n} orders): g_hat field {g1.mean():+.5f} +- {se(g1):.5f}; flat {g0.mean():+.5f} +- {se(g0):.5f}; "
          f"paired {d.mean():+.5f} +- {se(d):.5f}")
    print(f"  own gradient dL/dr (r 1-2, t 3-7) {go.mean():.5f} +- {se(go):.5f}; Newton k m/(4 pi r^2) k(r) at r {rm:.3f}: "
          f"{gN:.5f} (m {m.mean():.4f})")
