"""B4c development (decides nothing): the chain-fall readout's discreteness bias against density. Sprinklings of the
box_g field (kappa Q 0.5) and flat at density rho; G_ref / (continuum dL/dr) at the pairs' midpoints.
    python -m diag.b4c_bias_rho <rho> <n> <workers>"""
import math, sys
import numpy as np
from core.order.sprinkle import derive_seed
from core.stats.parallel import parallel_map
from diag import b4_dev as D
from diag import b4c_chainfall as CF
from diag.b4c_chainfall_batch import GEO

_R = {}


def ref(P):
    from diag.b4_continuum import Ref
    if "r" not in _R:
        _R["r"] = Ref(dict(P, kappa=0.5))
    return _R["r"]


def job(s, rho):
    P = dict(D.D1, rho=float(rho))
    seed = derive_seed(47000, "B4cbias", float(rho), s)
    out = {}
    for name in ("flat", "field"):
        f = (lambda t, r: np.zeros_like(t)) if name == "flat" else (lambda t, r: ref(P)(t, r))
        O = CF.given_field_order(P, seed, f)
        R = CF.chain_fall(P, O, seed, **GEO)
        out[name] = (R[:, 0].sum(), R[:, 1].sum(), R[:, 5].mean() if len(R) else np.nan, len(R))
    return out


def main_chunk(rho, s0, s1, w, fn):
    """run sprinklings s0..s1-1 and append their rows to the pickle fn (so a long run survives being cut)."""
    import os, pickle
    rows = parallel_map(job, [(s, rho) for s in range(s0, s1)], w, lambda m: None, lambda *a: None)
    old = pickle.load(open(fn, "rb")) if os.path.exists(fn) else []
    pickle.dump(old + rows, open(fn, "wb"))
    return old + rows


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "chunk":
    rho, s0, s1, w, fn = float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
    if len(sys.argv) > 7:
        GEO["n_probe"] = int(sys.argv[7])
    rows = main_chunk(rho, s0, s1, w, fn)
    d = np.array([o["field"][0] / o["field"][1] - o["flat"][0] / o["flat"][1] for o in rows])
    P = dict(D.D1, rho=rho)
    rm = np.nanmean([o["field"][2] for o in rows])
    tm = 0.5 * sum(GEO["t_band"]) + 0.25 * sum(GEO["dt_band"])
    rf = ref(P)
    g = float((rf(np.array([tm]), np.array([rm + 0.01])) - rf(np.array([tm]), np.array([rm - 0.01])))[0] / 0.02)
    G, se = d.mean(), d.std(ddof=1) / math.sqrt(d.size)
    print(f"rho {rho:g}: G {G:+.5f} +- {se:.5f} (n {d.size}); box_g dL/dr at r {rm:.3f}: {g:.5f}; bias {G / g:.3f} +- "
          f"{se / g:.3f}", flush=True)
elif __name__ == "__main__":
    rho, n, w = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    if len(sys.argv) > 4:
        GEO["n_probe"] = int(sys.argv[4])
    rows = parallel_map(job, [(s, rho) for s in range(n)], w, lambda m: None, lambda *a: None)
    d = np.array([o["field"][0] / o["field"][1] - o["flat"][0] / o["flat"][1] for o in rows])
    P = dict(D.D1, rho=rho)
    rm = np.nanmean([o["field"][2] for o in rows])
    tm = 0.5 * sum(GEO["t_band"]) + 0.25 * sum(GEO["dt_band"])
    rf = ref(P)
    g = float((rf(np.array([tm]), np.array([rm + 0.01])) - rf(np.array([tm]), np.array([rm - 0.01])))[0] / 0.02)
    G, se = d.mean(), d.std(ddof=1) / math.sqrt(d.size)
    print(f"rho {rho:g}: G {G:+.5f} +- {se:.5f} (n {d.size}, pairs/order {np.mean([o['field'][3] for o in rows]):.0f}); "
          f"box_g dL/dr at r {rm:.3f}: {g:.5f}; bias {G / g:.3f} +- {se / g:.3f}", flush=True)
