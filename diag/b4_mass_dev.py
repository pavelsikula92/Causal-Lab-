import sys, math, numpy as np
sys.path.insert(0, '.')
from core.order.sprinkle import derive_seed
from diag import b4_growth as G, b4_dev as D
from diag.b4_continuum import Ref
P = dict(D.D1)
src = open(sys.argv[1]).read().split("for r in (0.0")[0]; ns = {}; exec(src, ns)
rg = np.linspace(0, 1, 41); dg = np.array([ns["Ldisc"](x) - ns["Lcont"](x) for x in rg])
def msum(o, P):
    t, r = o["t"].astype(float), o["r"].astype(float)
    m = (t >= 2) & (t < 6) & (r < 1)
    return np.sum(G.smooth(t[m], P["t1"], P["t2"]) * G.q0(r[m], P["Q"], P["a"]))
rng = np.random.default_rng(1)
for k in (0.01, 0.25, 0.5):
    rat = [msum(G.task(P, derive_seed(41000, "B4dev", s), k), P) / msum(G.task(P, derive_seed(41000, "B4dev", s), 0.0), P) for s in range(16)]
    ref = Ref(dict(P, kappa=k))
    # continuum: <e^{-2L}> weighted by q over the source volume, t 2..6
    rr = rng.uniform(0, 1, 20000) ** (1/3); tt = rng.uniform(2, 6, 20000); qq = G.q0(rr, 1, 1)
    Lb = ref(tt, rr); Lk = Lb + k * np.interp(rr, rg, dg)
    eb = np.sum(qq * np.exp(-2 * Lb)) / qq.sum(); ek = np.sum(qq * np.exp(-2 * Lk)) / qq.sum()
    print(f"kQ {k}: realised source mass / flat {np.mean(rat):.4f} +- {np.std(rat)/4:.4f};  box_g e^-2L {eb:.4f};  box_g+kernel {ek:.4f}")
