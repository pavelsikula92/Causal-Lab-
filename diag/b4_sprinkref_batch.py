"""B4b development: sprinkled-geometry clock references for box_g and box_g + the kernel's interior response."""
import sys, math, numpy as np
from core.order.sprinkle import derive_seed
from core.stats.parallel import parallel_map
from diag import b4_growth as G, b4_dev as D
from diag.b4_sprinkref import sprinkled_clocks

P = dict(D.D1)
_REF = {}


def dgrid():
    src = open("diag/b4_kernel_interior.py").read().split("for r in (0.0")[0]
    ns = {}
    exec(src, ns)
    rg = np.linspace(0, 1.6, 33)
    return rg, np.array([ns["Ldisc"](x) - ns["Lcont"](x) for x in rg])


def job(s, k, variant, base):
    from diag.b4_continuum import Ref
    key = (k,)
    if key not in _REF:
        _REF[key] = (Ref(dict(P, kappa=k)), dgrid())
    ref, (rg, dg) = _REF[key]
    if variant == "box":
        f = lambda t, r: ref(t, r)
    else:
        f = lambda t, r: ref(t, r) + k * np.interp(r, rg, dg) * G.smooth(t, P["t1"], P["t2"] + 1.0)
    seed = derive_seed(base, "B4sref", s)
    c1 = sprinkled_clocks(P, seed, f)
    c0 = sprinkled_clocks(P, seed, lambda t, r: np.zeros_like(t))
    return s, k, variant, (c1["near"][0] / c1["far"][0]) / (c0["near"][0] / c0["far"][0])


if __name__ == "__main__":
    n = int(sys.argv[1]); w = int(sys.argv[2])
    jobs = [(s, k, v, 43000) for s in range(n) for k in (0.25, 0.5) for v in ("box", "ker")]
    rows = parallel_map(job, jobs, w, lambda m: None, lambda i, r, d, N: f"{d}/{N}" if d % 40 == 0 else None)
    for k in (0.25, 0.5):
        for v in ("box", "ker"):
            a = np.array([r[3] for r in rows if r[1] == k and r[2] == v]); a = a[np.isfinite(a)]
            print(f"kQ {k} {v}: sprinkled clocks {a.mean():.4f} +- {a.std() / math.sqrt(a.size):.4f} (n {a.size}, sd {a.std():.3f})")
