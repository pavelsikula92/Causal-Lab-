"""B4c development: the chain-fall readout on many sprinklings of a given field (flat and box_g (+ kernel)), with the
field's own g = dL/dr at each pair's midpoint as the prediction."""
import math, sys
import numpy as np
from core.order.sprinkle import derive_seed
from core.stats.parallel import parallel_map
from diag import b4_dev as D, b4_growth as G
from diag import b4c_chainfall as CF

P = dict(D.D1)
GEO = dict(r_band=(1.25, 1.75), t_band=(2.5, 3.0), dt_band=(3.5, 4.0), wide=0.3, n_probe=600)
_R = {}


def ref(k):
    from diag.b4_continuum import Ref
    if k not in _R:
        _R[k] = Ref(dict(P, kappa=k))
    return _R[k]


def job(s, k, base):
    seed = derive_seed(base, "B4cfall", s)
    out = {}
    for name in ("flat", "field"):
        f = (lambda t, r: np.zeros_like(t)) if name == "flat" else (lambda t, r: ref(k)(t, r))
        O = CF.given_field_order(P, seed, f)
        R = CF.chain_fall(P, O, seed, **GEO)
        out[name] = R
    return s, out


if __name__ == "__main__":
    n, k, w = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
    rows = parallel_map(job, [(s, k, 44000) for s in range(n)], w, lambda m: None, lambda i, r, d, N: None)
    rf = ref(k)
    tm = 0.5 * (GEO["t_band"][0] + GEO["t_band"][1]) + 0.5 * (GEO["dt_band"][0] + GEO["dt_band"][1]) / 2
    for name in ("flat", "field"):
        per = []
        allg = []
        for s, out in rows:
            R = out[name]
            if len(R):
                per.append(np.sum(R[:, 0]) / np.sum(R[:, 1]))
                allg.extend(R[:, 0] / R[:, 1])
        per = np.array(per)
        print(f"{name}: per-sprinkling g_hat {per.mean():+.5f} +- {per.std(ddof=1) / math.sqrt(per.size):.5f} "
              f"(n {per.size}, sd {per.std():.4f}); pairs {len(allg)}")
    d = np.array([np.sum(out["field"][:, 0]) / np.sum(out["field"][:, 1]) - np.sum(out["flat"][:, 0]) /
                  np.sum(out["flat"][:, 1]) for s, out in rows if len(out["field"]) and len(out["flat"])])
    print(f"paired field - flat: {d.mean():+.5f} +- {d.std(ddof=1) / math.sqrt(d.size):.5f} (n {d.size})")
    for name in ("field",):
        rm = np.concatenate([out[name][:, 5] for s, out in rows])
        g = (rf(np.full(rm.size, tm), rm + 0.01) - rf(np.full(rm.size, tm), rm - 0.01)) / 0.02
        print(f"prediction: mean dL/dr at the pair midpoints {g.mean():.5f} (r mean {rm.mean():.3f}, t {tm:.2f})")
