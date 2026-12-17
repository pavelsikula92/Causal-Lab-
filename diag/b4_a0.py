"""
B4, development: the locality instrument A0 of the growth (decides nothing)
==========================================================================
New marks for the latest 10 % of candidates (by time) must leave every earlier candidate's realisation and potential
unchanged, bit for bit: the rule reads only the realised past.

    python -m diag.b4_a0 --R 3 --T 4 --kappa 0.5
"""
from __future__ import annotations

import argparse
import math

import numpy as np

from core.order.sprinkle import derive_seed
from diag import b4_growth as G


def grow_marks(P, seed, mark_override=None):
    rho = P["rho"]
    W, ctd, cc, tc2 = G.kernel(rho, P["mv"])
    t, x, y, z, mark = G.sprinkle_cyl(rho * math.exp(-2 * P["Lmin"]), P["R"], P["T"], seed)
    if mark_override is not None:
        mark = mark_override(mark)
    r = np.sqrt(x * x + y * y + z * z)
    qv = G.smooth(t, P["t1"], P["t2"]) * G.q0(r, P["Q"], P["a"])
    nc, start, cidx = G.build_grid(x, y, z, P["R"], P["h"])
    real, Lv, *_ = G.grow(t, x, y, z, mark, qv, qv, W[:P["kmax"] + 1], P["kmax"], P["kappa"], cc, ctd, tc2,
                          P["Lmin"], P["R"], P["h"], nc, start, cidx, P["bt"], P["br"], P["mode"], P["dens"])
    return t, real, Lv


def a0(P, seed, frac=0.1):
    t, real, Lv = grow_marks(P, seed)
    n0 = int(math.floor(t.size * (1 - frac)))
    rng = np.random.default_rng(derive_seed(seed, "A0"))

    def remark(m):
        m = m.copy()
        m[n0:] = rng.random(m.size - n0)
        return m
    t2, real2, Lv2 = grow_marks(P, seed, remark)
    same = bool(np.array_equal(real[:n0], real2[:n0]) and np.array_equal(Lv[:n0], Lv2[:n0]))
    changed_late = int(np.sum(real[n0:] != real2[n0:]))
    return same, changed_late, n0, t.size


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--R", type=float, default=3.0)
    ap.add_argument("--T", type=float, default=4.0)
    ap.add_argument("--kappa", type=float, default=0.5)
    ap.add_argument("--seeds", type=int, default=1)
    a = ap.parse_args()
    P = dict(G.P0, R=a.R, T=a.T, kappa=a.kappa)
    for s in range(a.seeds):
        same, ch, n0, n = a0(P, derive_seed(41000, "B4a0", s), 0.1)
        print(f"seed {s}: earlier {n0} of {n} unchanged: {same}; later realisations changed: {ch}", flush=True)


if __name__ == "__main__":
    main()
