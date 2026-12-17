"""
B4, development: the longest chain against the proper time on a flat 3+1 sprinkling (decides nothing)
====================================================================================================
f(tau) = mean longest chain (links) between two events of proper time tau at density rho; the local exponent
p = d ln f / d ln tau converts a ratio of proper times into the expected ratio of chain lengths, (s_near/s_far)^p.

    python -m diag.b4_chaincal --rho 30 --seeds 4
"""
from __future__ import annotations

import argparse
import math

import numpy as np

from core.order.sprinkle import derive_seed
from diag import b4_growth as G


def one(rho, seed, n_probe=40, R=2.5, T=5.0):
    t, x, y, z, _ = G.sprinkle_cyl(rho, R, T, seed)
    real = np.ones(t.size, bool)
    P2 = np.ones(t.size)
    Ls = np.zeros((4, 4))
    Lc = np.zeros((4, 4), np.int64)
    nc, start, cidx = G.build_grid(x, y, z, R, 0.5)
    buf = np.empty(40000, np.int64)
    rng = np.random.default_rng(derive_seed(seed, "cal"))
    r = np.sqrt(x * x + y * y + z * z)
    probes = np.flatnonzero((t < 0.5) & (r < 0.5))
    probes = rng.choice(probes, min(n_probe, probes.size), replace=False)
    out = []
    for p in probes:
        sel = np.flatnonzero((t > t[p] + 1.0) & (t < t[p] + 4.2) &
                             ((x - x[p]) ** 2 + (y - y[p]) ** 2 + (z - z[p]) ** 2 < 0.16))
        for w in sel:
            c = G.chain_len(p, w, t, x, y, z, real, P2, Ls, Lc, 1.0, 1.0, R, 0.5, nc, start, cidx, 1.0, buf, 0)
            if c > 0:
                dt = t[w] - t[p]
                d2 = (x[w] - x[p]) ** 2 + (y[w] - y[p]) ** 2 + (z[w] - z[p]) ** 2
                out.append((math.sqrt(dt * dt - d2), c))
    return np.array(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rho", type=float, default=30.0)
    ap.add_argument("--seeds", type=int, default=4)
    ap.add_argument("--seed0", type=int, default=0)
    a = ap.parse_args()
    D = np.vstack([one(a.rho, derive_seed(42000, "B4cal", s)) for s in range(a.seed0, a.seed0 + a.seeds)])
    edges = np.arange(1.0, 4.21, 0.25)
    tc, fm = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (D[:, 0] >= lo) & (D[:, 0] < hi)
        if m.sum() > 5:
            tc.append(D[m, 0].mean())
            fm.append(D[m, 1].mean())
            print(f"tau [{lo:.2f},{hi:.2f}): n {m.sum():4d}  tau {tc[-1]:.3f}  chain {fm[-1]:.3f} +- "
                  f"{D[m, 1].std() / math.sqrt(m.sum()):.3f}  chain/(rho^1/4 tau) {fm[-1] / (a.rho ** 0.25 * tc[-1]):.3f}")
    tc, fm = np.array(tc), np.array(fm)
    A, B = np.polyfit(tc, fm, 1)
    print(f"linear fit chain = {A:.4f} tau + {B:.4f}")
    for t0 in (2.5, 2.75, 3.0):
        print(f"local exponent p at tau {t0}: {A * t0 / (A * t0 + B):.4f}")


if __name__ == "__main__":
    main()
