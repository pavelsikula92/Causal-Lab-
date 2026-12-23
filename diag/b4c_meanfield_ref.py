"""B4c development (decides nothing): why does the free body of the grown order fall 19 % more than the sprinkled
reference (F5.2g)? The reference field is replaced by the MEAN field of the grown orders themselves (binned realised L
over 56 development orders, kappa Q 0.5), with or without per-event noise of the grown orders' scatter; the chain-fall
readout as F5.2g on sprinklings of that field, paired with flat.
    python -m diag.b4c_meanfield_ref <n> <workers> <variant: mean|noise>"""
import math, os, pickle, sys
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from core.order.sprinkle import derive_seed
from core.stats.parallel import parallel_map
from diag import b4_dev as D, b4_growth as G
from diag import b4c_chainfall as CF
from diag.b4c_chainfall_batch import GEO

P = dict(D.D1)
FN = "diag/out/dev/b4c_meanfield.pkl"
TE = np.arange(0.0, 7.01, 0.25)
RE = np.arange(0.0, 5.51, 0.1)


def seeds():
    return [derive_seed(41000, "B4dev", s) for s in range(16)] + [derive_seed(0, "F5.2e", 30.0, s) for s in range(32)] + \
           [derive_seed(7, "F5.2f", 30.0, s) for s in range(8)]


def build():
    S = np.zeros((TE.size - 1, RE.size - 1)); S2 = np.zeros_like(S); N = np.zeros_like(S)
    for sd in seeds():
        o = G.task(P, sd, 0.5)
        t, r, L = o["t"].astype(float), o["r"].astype(float), o["L"].astype(float)
        it = np.clip(np.digitize(t, TE) - 1, 0, TE.size - 2); ir = np.clip(np.digitize(r, RE) - 1, 0, RE.size - 2)
        np.add.at(S, (it, ir), L); np.add.at(S2, (it, ir), L * L); np.add.at(N, (it, ir), 1)
    mean = S / np.maximum(N, 1); sd = np.sqrt(np.maximum(S2 / np.maximum(N, 1) - mean ** 2, 0))
    pickle.dump((mean, sd), open(FN, "wb"))
    return mean, sd


_F = None


def field():
    global _F
    if _F is None:
        mean, sd = pickle.load(open(FN, "rb")) if os.path.exists(FN) else build()
        tc, rc = 0.5 * (TE[1:] + TE[:-1]), 0.5 * (RE[1:] + RE[:-1])
        fm = RegularGridInterpolator((tc, rc), mean, bounds_error=False, fill_value=None)
        fs = RegularGridInterpolator((tc, rc), sd, bounds_error=False, fill_value=None)
        _F = (fm, fs)
    return _F


def job(s, variant, base):
    fm, fs = field()
    seed = derive_seed(base, "B4cmf", s)
    rng = np.random.default_rng(derive_seed(seed, "noise"))

    def f(t, r):
        pts = np.column_stack([t, r])
        L = fm(pts)
        if variant == "noise":
            L = L + rng.standard_normal(t.size) * fs(pts)
        return np.minimum(L, 0.0)
    out = {}
    for name, fn in (("flat", lambda t, r: np.zeros_like(t)), ("field", f)):
        O = CF.given_field_order(P, seed, fn)
        R = CF.chain_fall(P, O, seed, **GEO)
        out[name] = (R[:, 0].sum(), R[:, 1].sum())
    return out


if __name__ == "__main__":
    n, w, variant = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    fm, fs = field()
    rows = parallel_map(job, [(s, variant, 46000) for s in range(n)], w, lambda m: None, lambda *a: None)
    gh = lambda a: a[0] / a[1]
    d = np.array([gh(o["field"]) - gh(o["flat"]) for o in rows])
    tm = 0.5 * sum(GEO["t_band"]) + 0.25 * sum(GEO["dt_band"])
    g = (fm([[tm, 1.538]]) - fm([[tm, 1.518]]))[0] / 0.02
    print(f"{variant}: G {d.mean():+.5f} +- {d.std(ddof=1) / math.sqrt(d.size):.5f} (n {d.size}); mean-field dL/dr at "
          f"r 1.528, t {tm:.2f}: {g:.5f}; L sd there {float(fs([[tm, 1.528]])[0]):.4f}")
