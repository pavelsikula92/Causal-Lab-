"""
B4c development (decides nothing): does the longest chain of an order around a localised load fall as a Newtonian
test body?
==================================================================================================================
A free massive body maximises its proper time; in a causal set the free worldline between two events is the longest
chain (the discrete geodesic). Between two events p, w at (nearly) the same place a time Dt apart, the maximal proper
time path in the static weak field Phi = L rises against the field and returns: with xdd = -grad L,
    x(t) = x_lin(t) + (g/2) (t - t_p)(t_w - t) rhat,   g = |grad L| at the place,
a bulge g Dt^2 / 8 outward (the thrown body that falls back). Readout per pair: the events on any maximal chain
(f + b - 1 = L_max, f and b the longest chains from p and to w), their radial offset from the straight line p -> w,
and the least-squares amplitude
    g_hat = sum delta_e phi_e / sum phi_e^2,   phi_e = (t_e - t_p)(t_w - t_e) / 2.
Prediction: g_hat = g of the order's field at the probes (outward bulge for attraction); flat: 0.

The orders: sprinklings of a given field (diag/b4_sprinkref rule: density rho Pi^-2, binned cones, mode 2), or the
grown B4 orders (regenerated candidates + the realised set of the cache).

    python -m diag.b4c_chainfall --kappa 0.5 --seeds 4
"""
from __future__ import annotations

import argparse
import math
import time

import numpy as np

from core.order.sprinkle import derive_seed
from diag import b4_growth as G

_nb = G._nb


def given_field_order(P, seed, Lfun):
    t, x, y, z, mark = G.sprinkle_cyl(P["rho"] * math.exp(-2 * P["Lmin"]), P["R"], P["T"], seed)
    r = np.sqrt(x * x + y * y + z * z)
    Lv = Lfun(t, r)
    real = mark < np.exp(2.0 * (P["Lmin"] - Lv))
    return finish(P, t, x, y, z, real, Lv)


def finish(P, t, x, y, z, real, Lv):
    r = np.sqrt(x * x + y * y + z * z)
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
    return dict(t=t, x=x, y=y, z=z, r=r, real=real, P2=P2, Lsum=Lsum, Lcnt=Lcnt, cmax=cmax, nc=nc, start=start,
                cidx=cidx)


def grown_order(P, seed, o):
    """the grown order of a cached B4 run: regenerated candidates, realised set and potential from the cache."""
    t, x, y, z, _ = G.sprinkle_cyl(P["rho"] * math.exp(-2 * P["Lmin"]), P["R"], P["T"], seed)
    idx = np.searchsorted(t.astype(np.float32), o["t"])
    if not np.all(t[idx].astype(np.float32) == o["t"]):
        raise RuntimeError("realised events do not match the regenerated sprinkling")
    real = np.zeros(t.size, bool)
    real[idx] = True
    Lv = np.zeros(t.size)
    Lv[idx] = o["L"].astype(float)
    return finish(P, t, x, y, z, real, Lv)


if _nb is not None:
    @_nb.njit(cache=True)
    def _fall(p, w, mem, n, t, x, y, z, P2, Lsum, Lcnt, bt, br, mode):
        """g_hat numerator, denominator and the number of maximal-chain events for the pair (p, w); members mem[:n]."""
        # sort members by t (insertion sort on indices: n is ~1e3)
        m = mem[:n].copy()
        for i in range(1, n):
            k = m[i]
            j = i - 1
            while j >= 0 and t[m[j]] > t[k]:
                m[j + 1] = m[j]
                j -= 1
            m[j + 1] = k
        f = np.ones(n, np.int64)
        for i in range(n):
            best = 0
            for j in range(i):
                if f[j] > best and G._prec(m[j], m[i], t, x, y, z, P2, Lsum, Lcnt, bt, br, mode):
                    best = f[j]
            f[i] = best + 1
        b = np.ones(n, np.int64)
        for i in range(n - 1, -1, -1):
            best = 0
            for j in range(i + 1, n):
                if b[j] > best and G._prec(m[i], m[j], t, x, y, z, P2, Lsum, Lcnt, bt, br, mode):
                    best = b[j]
            b[i] = best + 1
        Lmax = 0
        for i in range(n):
            if f[i] + b[i] - 1 > Lmax:
                Lmax = f[i] + b[i] - 1
        # radial unit vector at the midpoint of p, w
        mx = 0.5 * (x[p] + x[w])
        my = 0.5 * (y[p] + y[w])
        mz = 0.5 * (z[p] + z[w])
        rm = math.sqrt(mx * mx + my * my + mz * mz)
        ex, ey, ez = mx / rm, my / rm, mz / rm
        dt = t[w] - t[p]
        num = 0.0
        den = 0.0
        cnt = 0
        for i in range(n):
            if f[i] + b[i] - 1 == Lmax:
                e = m[i]
                s = (t[e] - t[p]) / dt
                lx = x[p] + s * (x[w] - x[p])
                ly = y[p] + s * (y[w] - y[p])
                lz = z[p] + s * (z[w] - z[p])
                d = (x[e] - lx) * ex + (y[e] - ly) * ey + (z[e] - lz) * ez
                ph = 0.5 * (t[e] - t[p]) * (t[w] - t[e])
                num += d * ph
                den += ph * ph
                cnt += 1
        return num, den, cnt, Lmax


def chain_fall(P, O, seed, r_band=(1.5, 2.0), t_band=(3.5, 4.0), dt_band=(3.0, 3.5), wide=0.3, n_probe=300, cap=6000):
    t, x, y, z, real = O["t"], O["x"], O["y"], O["z"], O["real"]
    r = O["r"]
    rng = np.random.default_rng(derive_seed(seed, "fallprobe"))
    cand = np.flatnonzero(real & (t >= t_band[0]) & (t < t_band[1]) & (r >= r_band[0]) & (r < r_band[1]))
    if cand.size > n_probe:
        cand = np.sort(rng.choice(cand, n_probe, replace=False))
    out = np.empty(cap + 2, np.int64)
    rows = []
    for p in cand:
        sel = np.flatnonzero(real & (t >= t[p] + dt_band[0]) & (t < t[p] + dt_band[1]) &
                             ((x - x[p]) ** 2 + (y - y[p]) ** 2 + (z - z[p]) ** 2 < wide ** 2))
        for w in sel:
            n = G.interval_members(p, w, t, x, y, z, real, O["P2"], O["Lsum"], O["Lcnt"], P["bt"], P["br"], P["R"],
                                   P["h"], O["nc"], O["start"], O["cidx"], O["cmax"], cap, out, P["mode"])
            if n == 0 or n > cap:
                continue
            num, den, cnt, Lm = _fall(p, w, out, n, t, x, y, z, O["P2"], O["Lsum"], O["Lcnt"], P["bt"], P["br"],
                                      P["mode"])
            rows.append((num, den, cnt, Lm, n, float(np.sqrt(0.25 * ((x[p] + x[w]) ** 2 + (y[p] + y[w]) ** 2 +
                                                                        (z[p] + z[w]) ** 2)))))
    return np.array(rows) if rows else np.zeros((0, 6))


def main():
    from diag import b4_dev as D
    from diag.b4_continuum import Ref
    ap = argparse.ArgumentParser()
    ap.add_argument("--kappa", type=float, default=0.5)
    ap.add_argument("--seeds", type=int, default=2)
    ap.add_argument("--base", type=int, default=44000)
    a = ap.parse_args()
    P = dict(D.D1)
    ref = Ref(dict(P, kappa=a.kappa))
    for s in range(a.seeds):
        seed = derive_seed(a.base, "B4cfall", s)
        for name, f in (("flat", lambda t, r: np.zeros_like(t)), ("field", lambda t, r: ref(t, r))):
            t0 = time.time()
            O = given_field_order(P, seed, f)
            R = chain_fall(P, O, seed)
            gh = R[:, 0] / R[:, 1]
            print(f"seed {s} {name}: pairs {len(R)}, g_hat {gh.mean():+.4f} +- {gh.std() / math.sqrt(len(gh)):.4f} "
                  f"(sd {gh.std():.3f}); mean max-chain set {R[:, 2].mean():.1f}, L_max {R[:, 3].mean():.1f}, "
                  f"members {R[:, 4].mean():.0f}; {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
