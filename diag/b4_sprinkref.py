"""
B4b development (decides nothing): clocks of a sprinkling of a GIVEN field, read exactly as the growth runs read them
===================================================================================================================
The candidates and marks of diag/b4_growth.sprinkle_cyl; L at every candidate is set from a reference field
Lref(t, r) instead of being grown; a candidate is realised iff mark < exp(2 (Lmin - L)) (density rho Pi^-2 as in the
growth); the binned (t, r) potential of the realised events, P2 and cmax are built as grow() leaves them at its end; the
clock probes and the longest chains are those of run_one (same probe RNG, same chain_len, same cone rule).

So the ratio of clocks near/far of such a sprinkling is the reference "what the order's own readout gives on the
geometry of that field", free of the pointwise approximation (int Pi dt)^p.

    python -m diag.b4_sprinkref --kappa 0.5 --seeds 4
"""
from __future__ import annotations

import argparse
import math
import time

import numpy as np

from core.order.sprinkle import derive_seed
from diag import b4_growth as G


def sprinkled_clocks(P, seed, Lfun, n_probe=12):
    rho = P["rho"]
    t, x, y, z, mark = G.sprinkle_cyl(rho * math.exp(-2 * P["Lmin"]), P["R"], P["T"], seed)
    r = np.sqrt(x * x + y * y + z * z)
    Lv = Lfun(t, r)
    real = mark < np.exp(2.0 * (P["Lmin"] - Lv)) if P["dens"] else mark < math.exp(2.0 * P["Lmin"])
    nt = int(t[-1] / P["bt"]) + 2
    nrb = int(P["R"] / P["br"]) + 2
    Lsum = np.zeros((nt, nrb))
    Lcnt = np.zeros((nt, nrb), np.int64)
    it = (t[real] / P["bt"]).astype(np.int64)
    ir = (r[real] / P["br"]).astype(np.int64)
    ok = ir < nrb
    np.add.at(Lsum, (it[ok], ir[ok]), Lv[real][ok])
    np.add.at(Lcnt, (it[ok], ir[ok]), 1)
    P2 = np.ones(t.size)
    P2[real] = np.exp(2.0 * Lv[real])
    with np.errstate(invalid="ignore", divide="ignore"):
        cb = np.where(Lcnt > 0, np.exp(2.0 * Lsum / np.maximum(Lcnt, 1)), 0.0)
    cmax = float(max(1.0, cb.max(), P2[real].max()))
    nc, start, cidx = G.build_grid(x, y, z, P["R"], P["h"])
    rng = np.random.default_rng(derive_seed(seed, "probe"))
    buf = np.empty(20000, np.int64)
    out = {}
    for name in ("near", "far"):
        r0, r1 = P[name]
        cand = np.flatnonzero(real & (t >= P["probe_t"][0]) & (t < P["probe_t"][1]) & (r >= r0) & (r < r1))
        if cand.size > n_probe:
            cand = np.sort(rng.choice(cand, n_probe, replace=False))
        vals = []
        for p in cand:
            sel = np.flatnonzero(real & (t >= t[p] + P["dt_tgt"][0]) & (t < t[p] + P["dt_tgt"][1]) &
                                 ((x - x[p]) ** 2 + (y - y[p]) ** 2 + (z - z[p]) ** 2 < P["wide"] ** 2))
            for w in sel:
                c = G.chain_len(p, w, t, x, y, z, real, P2, Lsum, Lcnt, P["bt"], P["br"], P["R"], P["h"], nc, start,
                                cidx, cmax, buf, P["mode"])
                if c > 0:
                    vals.append(c)
        out[name] = (float(np.mean(vals)) if vals else float("nan"), len(vals))
    return out


def main():
    from diag import b4_dev as D
    from diag.b4_continuum import Ref
    ap = argparse.ArgumentParser()
    ap.add_argument("--kappa", type=float, default=0.5)
    ap.add_argument("--seeds", type=int, default=2)
    ap.add_argument("--seed0", type=int, default=0)
    ap.add_argument("--base", type=int, default=43000)
    a = ap.parse_args()
    P = dict(D.D1)
    ref = Ref(dict(P, kappa=a.kappa))
    for s in range(a.seed0, a.seed0 + a.seeds):
        seed = derive_seed(a.base, "B4sref", s)
        t0 = time.time()
        c1 = sprinkled_clocks(P, seed, lambda t, r: ref(t, r))
        c0 = sprinkled_clocks(P, seed, lambda t, r: np.zeros_like(t))
        rat = (c1["near"][0] / c1["far"][0]) / (c0["near"][0] / c0["far"][0])
        print(f"seed {s}: clocks {rat:.4f} (near {c1['near']}, far {c1['far']}; flat {c0['near']}, {c0['far']}) "
              f"{time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
