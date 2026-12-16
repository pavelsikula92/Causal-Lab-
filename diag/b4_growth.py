"""
B4, development: a localised static load in a growing 3+1 order (roadmap step 2, decision 64; decides nothing)
=============================================================================================================
The 3+1 analogue of B3a (F5.2d) with a compact source and the C0 kernel (MV8 + counterterm, F3.16b) as the Green weight.

Candidates: a Poisson sprinkling of the coordinate cylinder |x| <= R, t in [0, T] at density rho e^{-2 Lmin}, each with an
independent mark. In time order, every candidate v
  1. gets the potential from the REALISED source events u of its past shell:
       L(v) = -kappa c sum_u W[n(u, v)] q(u) + kappa ctd q(v),   c = 1 / (2 pi sqrt(6 rho)),
     W = minvar(8) (the C0 layer kernel), n(u, v) = the number of realised events in the interval (u, v), the shell
     tau(u, v) <= tc (lambda 22 as C0), ctd the counterterm of (A2); q(u) = s(t_u) q0(|x_u|), q0 a smooth ball of radius
     a and integral Q (inserted: the structure is not yet from the order), s a smoothstep from t1 to t2;
  2. is realised iff mark < exp(2 (Lmin - L(v))): coordinate density rho Pi^-2 = rho sqrt(-g) of the metric
     -Pi^2 dt^2 + Pi^-2 dx^2, Pi = e^L;
  3. the causal relation of realised events: u < w iff |dx|^2 < (Pi_m^2 dt)^2, Pi_m^2 from the binned (t, r) potential of
     the realised events at the coordinate midpoint (the B3a proxy: the rest frame of the static source), fallback the
     earlier event's own Pi^2.
Only source events carry q, so the potential of v needs only the source events of its shell and the interval counts
n(u, v) (a cell grid of the candidates; the interval lies in the spheroid |x - x_u| + |x - x_v| <= c_max dt).

Continuum (linear, flat): L_c(t, r) = -(kappa / 2r) int r' q0(r') [S1(t - |r - r'|) - S1(t - r - r')] dr', S1 = int s;
static outside the source: -kappa Q / (4 pi r).

    python -m diag.b4_growth --rho 10 --R 4 --T 5 --seeds 1
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import time

import numpy as np

from core.order.sprinkle import derive_seed
from diag.c0_apex import delta
from diag.c0_minvar import minvar
from phases.F3_structure import field1d as F

_nb = F._nb
LAM = 22.0
P0 = {"rho": 30.0, "kappa": 1.0, "Q": 1.0, "a": 1.0, "R": 6.5, "T": 8.0, "t1": 0.25, "t2": 1.25, "Lmin": -0.4,
      "h": 0.5, "bt": 0.25, "br": 0.25, "kmax": 8, "mv": 8,
      "mode": 2, "dens": True, "n_probe": 12, "probe_t": (4.5, 5.0), "dt_tgt": (2.5, 3.0), "near": (0.0, 0.5),
      "far": (3.5, 4.0), "wide": 0.4}


def q0_norm(a):
    return 105.0 / (32.0 * math.pi * a ** 3)


def q0(r, Q, a):
    r = np.asarray(r, float)
    u = np.clip(1.0 - (r / a) ** 2, 0.0, None)
    return Q * q0_norm(a) * u * u


def smooth(t, t1, t2):
    u = np.clip((np.asarray(t, float) - t1) / (t2 - t1), 0.0, 1.0)
    return u * u * (3.0 - 2.0 * u)


def S1(t, t1, t2):
    """int_{-inf}^t s."""
    t = np.asarray(t, float)
    h = t2 - t1
    u = np.clip((t - t1) / h, 0.0, 1.0)
    part = h * (u ** 3 - 0.5 * u ** 4)
    return np.where(t >= t2, 0.5 * h + (t - t2), part)


def cont_linear(tt, rr, P, n=400):
    """The flat retarded potential of the switched ball source (exact quadrature in r')."""
    a, Q, k = P["a"], P["Q"], P["kappa"]
    rp = (np.arange(n) + 0.5) * a / n
    w = rp * q0(rp, Q, a) * (a / n)
    tt = np.asarray(tt, float)[..., None]
    rr = np.asarray(rr, float)[..., None]
    I = S1(tt - np.abs(rr - rp), P["t1"], P["t2"]) - S1(tt - rr - rp, P["t1"], P["t2"])
    return -(k / (2.0 * rr[..., 0])) * np.sum(w * I, axis=-1)


def sprinkle_cyl(rho, R, T, seed):
    rng = np.random.default_rng(seed)
    n = int(rng.poisson(rho * T * 8.0 * R ** 3))
    t = rng.uniform(0, T, n)
    x = rng.uniform(-R, R, n)
    y = rng.uniform(-R, R, n)
    z = rng.uniform(-R, R, n)
    keep = x * x + y * y + z * z <= R * R
    t, x, y, z = t[keep], x[keep], y[keep], z[keep]
    o = np.argsort(t, kind="stable")
    mark = rng.uniform(0, 1, o.size)
    return t[o], x[o], y[o], z[o], mark


def build_grid(x, y, z, R, h):
    nc = int(math.ceil(2 * R / h)) + 1
    ix = np.clip(((x + R) / h).astype(np.int64), 0, nc - 1)
    iy = np.clip(((y + R) / h).astype(np.int64), 0, nc - 1)
    iz = np.clip(((z + R) / h).astype(np.int64), 0, nc - 1)
    cell = (ix * nc + iy) * nc + iz
    o = np.argsort(cell, kind="stable")                 # time order kept inside each cell
    cnt = np.bincount(cell, minlength=nc ** 3)
    start = np.zeros(nc ** 3 + 1, np.int64)
    start[1:] = np.cumsum(cnt)
    return nc, start, o.astype(np.int64)


if _nb is not None:
    @_nb.njit(cache=True, inline="always")
    def _lbin(tm, mx, my, mz, Lsum, Lcnt, bt, br):
        it = int(tm / bt)
        ir = int(math.sqrt(mx * mx + my * my + mz * mz) / br)
        if it < Lsum.shape[0] and ir < Lsum.shape[1] and Lcnt[it, ir] > 0:
            return True, Lsum[it, ir] / Lcnt[it, ir]
        return False, 0.0

    @_nb.njit(cache=True, inline="always")
    def _c2(tu, xu, yu, zu, tv, xv, yv, zv, fb, Lsum, Lcnt, bt, br, mode):
        """the coordinate speed of light Pi^2 for the pair: mode 0 flat (1); 1 at the coordinate midpoint (B3a);
        2 the harmonic mean along the straight segment (the optical length int dl / Pi^2, Simpson on 5 points);
        fallback fb where a bin is empty."""
        if mode == 0:
            return 1.0
        if mode == 1:
            ok, L = _lbin(0.5 * (tu + tv), 0.5 * (xu + xv), 0.5 * (yu + yv), 0.5 * (zu + zv), Lsum, Lcnt, bt, br)
            return math.exp(2.0 * L) if ok else fb
        acc = 0.0
        for k in range(5):
            f = 0.25 * k
            wk = 1.0 if (k == 0 or k == 4) else (4.0 if k % 2 == 1 else 2.0)
            ok, L = _lbin(tu + f * (tv - tu), xu + f * (xv - xu), yu + f * (yv - yu), zu + f * (zv - zu),
                          Lsum, Lcnt, bt, br)
            acc += wk * (math.exp(-2.0 * L) if ok else 1.0 / fb)
        return 12.0 / acc

    @_nb.njit(cache=True, inline="always")
    def _prec(i, j, t, x, y, z, P2, Lsum, Lcnt, bt, br, mode):
        """i < j in the order (t[i] < t[j] assumed checked by the caller)."""
        dt = t[j] - t[i]
        if dt <= 0.0:
            return False
        d2 = (x[j] - x[i]) ** 2 + (y[j] - y[i]) ** 2 + (z[j] - z[i]) ** 2
        c2 = _c2(t[i], x[i], y[i], z[i], t[j], x[j], y[j], z[j], P2[i], Lsum, Lcnt, bt, br, mode)
        return d2 < c2 * c2 * dt * dt

    @_nb.njit(cache=True)
    def _bisect(arr_t, idx, lo, hi, tv):
        """first position p in [lo, hi) with arr_t[idx[p]] > tv."""
        while lo < hi:
            m = (lo + hi) // 2
            if arr_t[idx[m]] > tv:
                hi = m
            else:
                lo = m + 1
        return lo

    @_nb.njit(cache=True)
    def interval_members(u, v, t, x, y, z, real, P2, Lsum, Lcnt, bt, br, R, h, nc, start, cidx, cmax, cap, out, mode):
        """realised w with u < w < v; stops after cap + 1 (returns the count, members in out[:count] if out.size)."""
        dt = t[v] - t[u]
        A = 0.5 * cmax * dt
        dx = x[v] - x[u]
        dy = y[v] - y[u]
        dz = z[v] - z[u]
        D = math.sqrt(dx * dx + dy * dy + dz * dz)
        B2 = A * A - 0.25 * D * D
        if B2 < 0.0:
            B2 = 0.0
        if D > 0.0:
            ex, ey, ez = dx / D, dy / D, dz / D
        else:
            ex, ey, ez = 0.0, 0.0, 1.0
        mx = 0.5 * (x[u] + x[v])
        my = 0.5 * (y[u] + y[v])
        mz = 0.5 * (z[u] + z[v])
        hx = math.sqrt(A * A * ex * ex + B2 * (1.0 - ex * ex))
        hy = math.sqrt(A * A * ey * ey + B2 * (1.0 - ey * ey))
        hz = math.sqrt(A * A * ez * ez + B2 * (1.0 - ez * ez))
        hd = 0.8660254037844386 * h
        i0 = max(0, int((mx - hx + R) / h))
        i1 = min(nc - 1, int((mx + hx + R) / h))
        j0 = max(0, int((my - hy + R) / h))
        j1 = min(nc - 1, int((my + hy + R) / h))
        k0 = max(0, int((mz - hz + R) / h))
        k1 = min(nc - 1, int((mz + hz + R) / h))
        n = 0
        lim = cmax * dt + 2.0 * hd
        for i in range(i0, i1 + 1):
            cx = -R + (i + 0.5) * h
            for j in range(j0, j1 + 1):
                cy = -R + (j + 0.5) * h
                for k in range(k0, k1 + 1):
                    cz = -R + (k + 0.5) * h
                    du = math.sqrt((cx - x[u]) ** 2 + (cy - y[u]) ** 2 + (cz - z[u]) ** 2)
                    dv = math.sqrt((cx - x[v]) ** 2 + (cy - y[v]) ** 2 + (cz - z[v]) ** 2)
                    if du + dv > lim:
                        continue
                    tlo = t[u] + max(0.0, du - hd) / cmax
                    thi = t[v] - max(0.0, dv - hd) / cmax
                    if thi <= tlo:
                        continue
                    c = (i * nc + j) * nc + k
                    p = _bisect(t, cidx, start[c], start[c + 1], tlo)
                    while p < start[c + 1]:
                        w = cidx[p]
                        p += 1
                        if t[w] >= thi or w >= v:
                            break
                        if w <= u or not real[w]:
                            continue
                        if _prec(u, w, t, x, y, z, P2, Lsum, Lcnt, bt, br, mode) and \
                                _prec(w, v, t, x, y, z, P2, Lsum, Lcnt, bt, br, mode):
                            if n < out.size:
                                out[n] = w
                            n += 1
                            if n > cap:
                                return n
        return n

    @_nb.njit(cache=True)
    def grow(t, x, y, z, mark, qs, qv, W, kmax, kappa, cc, ctd, tc2, Lmin, R, h, nc, start, cidx, bt, br, mode, dens):
        N = t.size
        nt = int(t[N - 1] / bt) + 2
        nrb = int(R / br) + 2
        Lsum = np.zeros((nt, nrb))
        Lcnt = np.zeros((nt, nrb), np.int64)
        real = np.zeros(N, np.bool_)
        Lv = np.zeros(N)
        P2 = np.ones(N)
        src = np.empty(N, np.int64)
        ns = 0
        over = 0
        npair = 0
        dummy = np.empty(0, np.int64)
        cmax = 1.0
        for v in range(N):
            S = 0.0
            for a in range(ns):
                u = src[a]
                dt = t[v] - t[u]
                if dt <= 0.0:
                    continue
                d2 = (x[v] - x[u]) ** 2 + (y[v] - y[u]) ** 2 + (z[v] - z[u]) ** 2
                if d2 >= cmax * cmax * dt * dt:
                    continue
                c2 = _c2(t[u], x[u], y[u], z[u], t[v], x[v], y[v], z[v], P2[u], Lsum, Lcnt, bt, br, mode)
                if d2 >= c2 * c2 * dt * dt:
                    continue
                if c2 * dt * dt - d2 / c2 > tc2:
                    continue
                npair += 1
                nn = interval_members(u, v, t, x, y, z, real, P2, Lsum, Lcnt, bt, br, R, h, nc, start, cidx,
                                      cmax, kmax, dummy, mode)
                if nn <= kmax:
                    S += W[nn] * qs[u]
            L = -kappa * cc * S + kappa * ctd * qv[v]
            Lv[v] = L
            if L < Lmin:
                over += 1
            if mark[v] < (math.exp(2.0 * (Lmin - L)) if dens else math.exp(2.0 * Lmin)):
                real[v] = True
                P2[v] = math.exp(2.0 * L)
                it = int(t[v] / bt)
                ir = int(math.sqrt(x[v] ** 2 + y[v] ** 2 + z[v] ** 2) / br)
                if ir < nrb:
                    Lsum[it, ir] += L
                    Lcnt[it, ir] += 1
                    c2 = math.exp(2.0 * Lsum[it, ir] / Lcnt[it, ir])
                    if c2 > cmax:
                        cmax = c2
                if P2[v] > cmax:
                    cmax = P2[v]
                if qs[v] != 0.0:
                    src[ns] = v
                    ns += 1
        return real, Lv, P2, Lsum, Lcnt, over, npair, cmax

    @_nb.njit(cache=True)
    def chain_len(p, w, t, x, y, z, real, P2, Lsum, Lcnt, bt, br, R, h, nc, start, cidx, cmax, buf, mode):
        """the longest chain (number of links) from p to w through realised events of the interval."""
        if not _prec(p, w, t, x, y, z, P2, Lsum, Lcnt, bt, br, mode):
            return -1
        n = interval_members(p, w, t, x, y, z, real, P2, Lsum, Lcnt, bt, br, R, h, nc, start, cidx, cmax,
                             buf.size - 1, buf, mode)
        m = min(n, buf.size)
        mem = np.sort(buf[:m])                         # index order = time order
        best = np.ones(m, np.int64)                    # p -> mem[i]: one link
        for i in range(m):
            for j in range(i):
                if best[j] + 1 > best[i] and _prec(mem[j], mem[i], t, x, y, z, P2, Lsum, Lcnt, bt, br, mode):
                    best[i] = best[j] + 1
        out = 1
        for i in range(m):
            if best[i] + 1 > out:
                out = best[i] + 1
        return out


def kernel(rho, mv=8):
    w = minvar(mv)
    return w, delta(w, rho), 1.0 / (2.0 * math.pi * math.sqrt(6.0 * rho)), (24.0 * LAM / (math.pi * rho)) ** 0.5


def run_one(P, seed, kappa=None, n_probe=12, probe_t=(4.5, 5.0), dt_tgt=(2.5, 3.0), near=(0.0, 0.5),
            far=(3.5, 4.0), wide=0.4):
    P = dict(P)
    if kappa is not None:
        P["kappa"] = kappa
    rho = P["rho"]
    W, ctd, cc, tc2 = kernel(rho, P["mv"])
    t, x, y, z, mark = sprinkle_cyl(rho * math.exp(-2 * P["Lmin"]), P["R"], P["T"], seed)
    r = np.sqrt(x * x + y * y + z * z)
    qv = smooth(t, P["t1"], P["t2"]) * q0(r, P["Q"], P["a"])
    nc, start, cidx = build_grid(x, y, z, P["R"], P["h"])
    a0 = time.time()
    real, Lv, P2, Lsum, Lcnt, over, npair, cmax = grow(t, x, y, z, mark, qv, qv, W[:P["kmax"] + 1], P["kmax"],
                                                       P["kappa"], cc, ctd, tc2, P["Lmin"], P["R"], P["h"], nc,
                                                       start, cidx, P["bt"], P["br"], P["mode"], P["dens"])
    tg = time.time() - a0
    # clocks: probes in a radial window at t in probe_t; targets straight above (within `wide`) at t + dt_tgt
    rng = np.random.default_rng(derive_seed(seed, "probe"))
    buf = np.empty(20000, np.int64)
    clocks = {}
    for name, (r0, r1) in (("near", near), ("far", far)):
        cand = np.flatnonzero(real & (t >= probe_t[0]) & (t < probe_t[1]) & (r >= r0) & (r < r1))
        if cand.size > n_probe:
            cand = np.sort(rng.choice(cand, n_probe, replace=False))
        vals = []
        for p in cand:
            sel = np.flatnonzero(real & (t >= t[p] + dt_tgt[0]) & (t < t[p] + dt_tgt[1]) &
                                 ((x - x[p]) ** 2 + (y - y[p]) ** 2 + (z - z[p]) ** 2 < wide * wide))
            for w in sel:
                c = chain_len(p, w, t, x, y, z, real, P2, Lsum, Lcnt, P["bt"], P["br"], P["R"], P["h"], nc, start,
                              cidx, cmax, buf, P["mode"])
                if c > 0:
                    vals.append(c)
        clocks[name] = (float(np.mean(vals)) if vals else float("nan"), len(vals))
    tr = time.time() - a0 - tg
    sel = real
    return {"t": t[sel], "r": r[sel], "L": Lv[sel], "over": int(over), "npair": int(npair), "cmax": float(cmax),
            "n_real": int(sel.sum()), "n_cand": int(t.size), "clocks": clocks, "time_grow": tg, "time_read": tr,
            "dens": float(sel.sum() / np.sum(np.minimum(1.0, np.exp(2 * (P["Lmin"] - Lv)))))}


def readout(res, P, rband=(1.5, 4.5), tband=None):
    if tband is None:
        tband = (P["T"] - 1.0, P["T"])
    t, r, L = res["t"], res["r"], res["L"]
    m = (r >= rband[0]) & (r < rband[1]) & (t >= tband[0]) & (t < tband[1])
    Lc = cont_linear(t[m], r[m], P)
    rL = float(np.sum(L[m] * Lc) / np.sum(Lc * Lc))
    # radial profile in the band
    edges = np.linspace(rband[0], rband[1], 7)
    prof = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        mm = m & (r >= lo) & (r < hi)
        prof.append((0.5 * (lo + hi), float(np.mean(L[mm])) if mm.any() else float("nan"),
                     float(np.mean(cont_linear(t[mm], r[mm], P))) if mm.any() else float("nan"), int(mm.sum())))
    return rL, prof


def task(P, seed, kappa, cache_dir="diag/out/B4_cache"):
    """one growth run; the realised (t, r, L) as float32 and the readouts, cached by (P, seed, kappa, this file)."""
    key = hashlib.sha256(json.dumps([sorted(P.items()), seed, kappa, _src_hash()], default=str).encode()).hexdigest()[:20]
    fn = os.path.join(cache_dir, key + ".npz")
    if os.path.exists(fn):
        d = np.load(fn, allow_pickle=False)
        return {k: d[k] for k in d.files}
    res = run_one(P, seed, kappa=kappa, n_probe=P["n_probe"], probe_t=tuple(P["probe_t"]), dt_tgt=tuple(P["dt_tgt"]),
                  near=tuple(P["near"]), far=tuple(P["far"]), wide=P["wide"])
    out = {"t": res["t"].astype(np.float32), "r": res["r"].astype(np.float32), "L": res["L"].astype(np.float32),
           "over": np.int64(res["over"]), "n_real": np.int64(res["n_real"]), "dens": np.float64(res["dens"]),
           "cmax": np.float64(res["cmax"]), "time": np.float64(res["time_grow"] + res["time_read"]),
           "clk_near": np.float64(res["clocks"]["near"][0]), "clk_far": np.float64(res["clocks"]["far"][0]),
           "n_near": np.int64(res["clocks"]["near"][1]), "n_far": np.int64(res["clocks"]["far"][1])}
    os.makedirs(cache_dir, exist_ok=True)
    tmp = fn + f".tmp{os.getpid()}.npz"
    np.savez(tmp, **out)
    os.replace(tmp, fn)
    return out


_SRC = None


def _src_hash():
    global _SRC
    if _SRC is None:
        _SRC = hashlib.sha256(open(__file__, "rb").read()).hexdigest()[:16]
    return _SRC


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rho", type=float, default=10.0)
    ap.add_argument("--R", type=float, default=4.0)
    ap.add_argument("--T", type=float, default=5.0)
    ap.add_argument("--Q", type=float, default=1.0)
    ap.add_argument("--kappa", type=float, default=1.0)
    ap.add_argument("--seeds", type=int, default=1)
    ap.add_argument("--base", type=int, default=41000)
    ap.add_argument("--mode", type=int, default=2)
    ap.add_argument("--dens", type=int, default=1)
    a = ap.parse_args()
    P = dict(P0, rho=a.rho, R=a.R, T=a.T, Q=a.Q, kappa=a.kappa, mode=a.mode, dens=bool(a.dens))
    for s in range(a.seeds):
        seed = derive_seed(a.base, "B4dev", s)
        res = run_one(P, seed, probe_t=(1.0, 1.5), dt_tgt=(1.5, 2.0), far=(2.0, 2.5))
        rL, prof = readout(res, P, rband=(1.5, 3.0))
        print(f"seed {s}: N {res['n_cand']} real {res['n_real']} pairs {res['npair']} over {res['over']} cmax "
              f"{res['cmax']:.4f} dens {res['dens']:.4f} grow {res['time_grow']:.1f}s read {res['time_read']:.1f}s")
        print(f"  r_L {rL:.4f}; clocks {res['clocks']}")
        for row in prof:
            print("   r %.2f  L %.5f  Lc %.5f  n %d" % row)


if __name__ == "__main__":
    main()
