"""B4b development rows (decides nothing): the b4b_metrics readouts on the cached B4 development orders (16
sprinklings, base 41000 'B4dev', rho 30) and the static kernel active mass."""
import math, sys
import numpy as np
from core.order.sprinkle import derive_seed
from diag import b4_growth as G, b4_dev as D
from diag import b4b_metrics as M

if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 16
    which = sys.argv[2] if len(sys.argv) > 2 else "dev"      # "dev": base 41000 'B4dev'; "f52e": the F5.2e runs
    P = dict(D.D1)
    sd = (lambda s: derive_seed(41000, "B4dev", s)) if which == "dev" else (lambda s: derive_seed(0, "F5.2e", 30.0, s))
    tab = M.wbar_table(P)
    for k in (0.01, 0.25, 0.5):
        rows = []
        for s in range(n):
            seed = sd(s)
            rows.append(M.per_seed(P, seed, G.task(P, seed, k), G.task(P, seed, 0.0), k, tab))
        sm = M.static_mass(P, k)
        out = []
        for key in ("A", "dn", "m"):
            a = np.array([r[key] for r in rows]); a = a[np.isfinite(a)]
            out.append(f"{key} {a.mean():+.4f} +- {a.std() / math.sqrt(a.size):.4f} (sd {a.std():.4f})")
        m = np.array([r["m"] for r in rows])
        print(f"kQ {k}: " + "; ".join(out) + f"; m_pred kernel {sm['kernel']:.4f} continuum {sm['continuum']:.4f}; "
              f"m/m_pred - 1 {m.mean() / sm['kernel'] - 1:+.4f}", flush=True)
