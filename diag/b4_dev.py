"""
B4, development rows (decides nothing): the potential of a localised load in a growing 3+1 order against the flat
linear continuum, its shape, its proportionality to the load and the clocks, over sprinklings and loads kappa Q.

    python -m diag.b4_dev --seeds 4 --workers 1 --kappas 0,0.1,0.5,1,2
"""
from __future__ import annotations

import argparse
import json
import math
import time

import numpy as np

from core.order.sprinkle import derive_seed
from core.stats.parallel import parallel_map
from diag import b4_growth as G

D1 = dict(G.P0, R=5.5, T=7.0, probe_t=(3.5, 4.0), dt_tgt=(2.5, 3.0), far=(3.0, 3.5))
BAND_R = (1.5, 3.5)
BAND_T = (6.0, 7.0)
P_CHAIN = 1.126          # d ln f / d ln tau of the longest chain at tau 2.75, rho 30 (diag/b4_chaincal.py, 4 seeds)


def _task(P, seed, kappa):
    a = time.time()
    out = G.task(P, seed, kappa)
    return seed, kappa, out, time.time() - a


def reference(P, k):
    """the continuum of the theory (box_g, nonlinear) on the band, projected on the linear continuum; and the clocks
    ratio near/far of int Pi dt over the probe windows (probe r uniform by volume, t uniform, Delta t uniform)."""
    from diag.b4_continuum import Ref
    Pk = dict(P, kappa=k)
    ref = Ref(Pk)
    rng = np.random.default_rng(5)
    n = 4000
    tt = rng.uniform(*BAND_T, n)
    rr = (rng.uniform(BAND_R[0] ** 3, BAND_R[1] ** 3, n)) ** (1 / 3)
    Lc = G.cont_linear(tt, rr, Pk)
    proj = float(np.sum(ref(tt, rr) * Lc) / np.sum(Lc * Lc))

    def clock(r0, r1):
        r = rng.uniform(r0 ** 3, r1 ** 3, 400) ** (1 / 3)
        t0 = rng.uniform(*P["probe_t"], 400)
        d = rng.uniform(*P["dt_tgt"], 400)
        out = []
        for a, b, c in zip(r, t0, d):
            ts = np.linspace(b, b + c, 60)
            out.append(np.trapezoid(np.exp(ref(ts, np.full_like(ts, a))), ts) / c)
        return float(np.mean(out))
    return proj, (clock(*P["near"]) / clock(*P["far"])) ** P_CHAIN


def stats(rows, P, kappas):
    """per kappa: r_L (projection on the linear continuum), the shape exponent n (fit of log|L| on log r over the band,
    event means per radial bin), clocks near/far paired with kappa = 0; mean and SE over sprinklings."""
    by = {}
    for seed, kappa, o, _ in rows:
        by.setdefault(kappa, {})[seed] = o
    seeds = sorted(set(s for s, _, _, _ in rows))
    res = {}
    for k in kappas:
        if k == 0:
            continue
        rL, nexp, clk, prof, rel = [], [], [], [], []
        for s in seeds:
            o = by.get(k, {}).get(s)
            o0 = by.get(0.0, {}).get(s)
            if o is None:
                continue
            Pk = dict(P, kappa=k)
            t, r, L = o["t"].astype(float), o["r"].astype(float), o["L"].astype(float)
            m = (r >= BAND_R[0]) & (r < BAND_R[1]) & (t >= BAND_T[0]) & (t < BAND_T[1])
            Lc = G.cont_linear(t[m], r[m], Pk)
            rL.append(np.sum(L[m] * Lc) / np.sum(Lc * Lc))
            ob = by.get(0.01, {}).get(s)
            if ob is not None and k != 0.01:
                tb, rb, Lb = ob["t"].astype(float), ob["r"].astype(float), ob["L"].astype(float)
                mb = (rb >= BAND_R[0]) & (rb < BAND_R[1]) & (tb >= BAND_T[0]) & (tb < BAND_T[1])
                Lcb = G.cont_linear(tb[mb], rb[mb], dict(P, kappa=0.01))
                rel.append(rL[-1] / (np.sum(Lb[mb] * Lcb) / np.sum(Lcb * Lcb)))
            edges = np.linspace(BAND_R[0], BAND_R[1], 9)
            rc, Lm, Lcm = [], [], []
            for lo, hi in zip(edges[:-1], edges[1:]):
                mm = m & (r >= lo) & (r < hi)
                rc.append(np.mean(r[mm]))
                Lm.append(np.mean(L[mm]))
                Lcm.append(np.mean(G.cont_linear(t[mm], r[mm], Pk)))
            prof.append(np.array(Lm) / np.array(Lcm))
            Lm = np.array(Lm)
            if np.all(Lm < 0):
                nexp.append(-np.polyfit(np.log(rc), np.log(-Lm), 1)[0])
            if o0 is not None:
                clk.append((o["clk_near"] / o["clk_far"]) / (o0["clk_near"] / o0["clk_far"]))

        def ms(a):
            a = np.asarray(a, float)
            a = a[np.isfinite(a)]
            return (float(a.mean()), float(a.std(ddof=1) / math.sqrt(a.size)) if a.size > 1 else float("nan"),
                    int(a.size))
        res[k] = {"r_L": ms(rL), "n": ms(nexp), "clocks": ms(clk), "rel": ms(rel), "ref": reference(P, k),
                  "prof": np.mean(prof, axis=0).round(4).tolist() if prof else None}
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", type=int, default=2)
    ap.add_argument("--seed0", type=int, default=0)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--kappas", default="0,0.1,0.5,1,2")
    ap.add_argument("--rho", type=float, default=30.0)
    ap.add_argument("--base", type=int, default=41000)
    a = ap.parse_args()
    P = dict(D1, rho=a.rho)
    kappas = [float(v) for v in a.kappas.split(",")]
    jobs = [(P, derive_seed(a.base, "B4dev", s), k) for s in range(a.seed0, a.seed0 + a.seeds) for k in kappas]
    rows = parallel_map(_task, jobs, a.workers, lambda m: print(m, flush=True),
                        lambda i, r, d, n: f"[B4dev] {d}/{n} seed {r[0] % 10000} kQ {r[1]} {r[3]:.0f}s")
    for seed, k, o, dt in rows:
        print(f"seed {seed % 10000:4d} kQ {k:4.2f}: real {int(o['n_real'])} over {int(o['over'])} cmax "
              f"{float(o['cmax']):.4f} dens {float(o['dens']):.4f} clk {float(o['clk_near']):.3f}/"
              f"{float(o['clk_far']):.3f} ({int(o['n_near'])}/{int(o['n_far'])}) {float(o['time']):.0f}s")
    S = stats(rows, P, kappas)
    for k, v in S.items():
        print(f"kQ {k}: r_L {v['r_L'][0]:.4f} +- {v['r_L'][1]:.4f}  rel(0.01) {v['rel'][0]:.4f} +- {v['rel'][1]:.4f}  "
              f"[box_g {v['ref'][0]:.4f}]  n {v['n'][0]:.3f} +- {v['n'][1]:.3f}  clocks {v['clocks'][0]:.4f} +- "
              f"{v['clocks'][1]:.4f} [box_g {v['ref'][1]:.4f}]  (n {v['r_L'][2]})  prof {v['prof']}")


if __name__ == "__main__":
    main()
