"""Q.2 development: the chain propagator through a two-opening screen on one 1+1 sprinkling (crossing classes).

Card docs/quantum/Q2_card_draft.md (draft 0, not frozen). Exact means: diag/q2_mean.py.

Geometry (t, x): source x0 = (0, 0); screen line t = t_s; detectors y_j = (t_d, x_j). Elements are sprinkled with
density rho (per unit t-x area) in the rectangle of light-cone coordinates u = t + x, v = t - x that holds every
causal diamond x0 -> y_j; elements with t >= t_d are dropped (they are in no detector's past).

K = a C (1 - a b C)^-1, a = 1/2, b = -m^2/rho (Q.1); forward recursion in t with a mask on the relations:
    k_j = a (C_0j M_0j + b sum_{i < j, i < j causally} k_i C_ij M_ij),
M_ij = 1 if the straight segment i -> j does not cross t_s, or crosses it inside the allowed set (opening A, opening B,
everything, or everything outside the openings). Every chain from x0 to y crosses t_s exactly once, so the classes
A, B, outside partition the chains: K_A + K_B + K_out = K_full on every realisation (instrument I2).
"""

from __future__ import annotations

import math
import sys
import time

import numpy as np

try:
    import numba as nb
except ImportError:                               # pragma: no cover
    nb = None

A_AMP = 0.5


def _kernel_py(t, x, ts, lo, hi, b, mode, td, xd):
    """Reference (pure numpy) recursion; mode 0 = full, 1 = crossing inside [lo, hi] only, 2 = outside the union of
    the intervals in (lo, hi) arrays. Returns k at the elements and at the detectors."""
    n = t.size
    k = np.zeros(n)
    u, v = t + x, t - x

    def allowed(t1, x1, t2, x2):
        cross = (t1 < ts) & (t2 > ts)
        xc = x1 + (x2 - x1) * (ts - t1) / np.where(t2 > t1, t2 - t1, 1.0)
        inside = np.zeros_like(cross)
        for a_, b_ in zip(lo, hi):
            inside |= (xc >= a_) & (xc <= b_)
        if mode == 0:
            return np.ones_like(cross)
        if mode == 1:
            return ~cross | inside
        return ~cross | ~inside

    for j in range(n):
        rel = (u[:j] < u[j]) & (v[:j] < v[j])
        m = allowed(t[:j], x[:j], t[j], x[j]) & rel
        m0 = allowed(np.zeros(1), np.zeros(1), t[j:j + 1], x[j:j + 1])[0] and (abs(x[j]) < t[j])
        k[j] = A_AMP * (float(m0) + b * float(k[:j][m].sum()))
    kd = np.zeros(td.size)
    for d in range(td.size):
        rel = (u < td[d] + xd[d]) & (v < td[d] - xd[d])
        m = allowed(t, x, np.full(n, td[d]), np.full(n, xd[d])) & rel
        m0 = allowed(np.zeros(1), np.zeros(1), td[d:d + 1], xd[d:d + 1])[0] and (abs(xd[d]) < td[d])
        kd[d] = A_AMP * (float(m0) + b * float(k[m].sum()))
    return k, kd


if nb is not None:
    @nb.njit(cache=True)
    def _ok(t1, x1, t2, x2, ts, lo, hi, mode):
        if mode == 0:
            return True
        if not (t1 < ts and t2 > ts):
            return True
        xc = x1 + (x2 - x1) * (ts - t1) / (t2 - t1)
        inside = False
        for q in range(lo.size):
            if xc >= lo[q] and xc <= hi[q]:
                inside = True
        if mode == 1:
            return inside
        return not inside

    @nb.njit(cache=True)
    def _kernel_nb(t, x, ts, lo, hi, b, mode, td, xd):
        n = t.size
        k = np.zeros(n)
        u = t + x
        v = t - x
        for j in range(n):
            acc = 0.0
            for i in range(j):
                if u[i] < u[j] and v[i] < v[j]:
                    if _ok(t[i], x[i], t[j], x[j], ts, lo, hi, mode):
                        acc += k[i]
            m0 = 1.0 if (abs(x[j]) < t[j] and _ok(0.0, 0.0, t[j], x[j], ts, lo, hi, mode)) else 0.0
            k[j] = A_AMP * (m0 + b * acc)
        kd = np.zeros(td.size)
        for d in range(td.size):
            ud = td[d] + xd[d]
            vd = td[d] - xd[d]
            acc = 0.0
            for i in range(n):
                if u[i] < ud and v[i] < vd:
                    if _ok(t[i], x[i], td[d], xd[d], ts, lo, hi, mode):
                        acc += k[i]
            m0 = 1.0 if (abs(xd[d]) < td[d] and _ok(0.0, 0.0, td[d], xd[d], ts, lo, hi, mode)) else 0.0
            kd[d] = A_AMP * (m0 + b * acc)
        return k, kd


if nb is not None:
    @nb.njit(cache=True)
    def _kernel_all(t, x, ts, lo, hi, b, td, xd):
        """All classes in one pass: column 0 full, 1..q the openings, q+1 outside. Returns (n, q+2), (nd, q+2)."""
        n = t.size
        nq = lo.size
        k = np.zeros((n, nq + 2))
        u = t + x
        v = t - x
        acc = np.zeros(nq + 2)
        for j in range(n):
            acc[:] = 0.0
            for i in range(j):
                if u[i] < u[j] and v[i] < v[j]:
                    cls = -1
                    if t[i] < ts and t[j] > ts:
                        xc = x[i] + (x[j] - x[i]) * (ts - t[i]) / (t[j] - t[i])
                        cls = nq
                        for q in range(nq):
                            if xc >= lo[q] and xc <= hi[q]:
                                cls = q
                    for c in range(nq + 2):
                        if c == 0:
                            acc[0] += k[i, 0]
                        elif cls == -1 or cls == c - 1:
                            acc[c] += k[i, c]
            # the source relation
            c0 = -1
            if abs(x[j]) < t[j]:
                c0 = -2
                if t[j] > ts:
                    xc = x[j] * ts / t[j]
                    c0 = nq
                    for q in range(nq):
                        if xc >= lo[q] and xc <= hi[q]:
                            c0 = q
            for c in range(nq + 2):
                m0 = 0.0
                if c0 != -1:
                    if c == 0 or c0 == -2 or c0 == c - 1:
                        m0 = 1.0
                k[j, c] = A_AMP * (m0 + b * acc[c])
        kd = np.zeros((td.size, nq + 2))
        for d in range(td.size):
            ud = td[d] + xd[d]
            vd = td[d] - xd[d]
            acc[:] = 0.0
            for i in range(n):
                if u[i] < ud and v[i] < vd:
                    cls = -1
                    if t[i] < ts:
                        xc = x[i] + (xd[d] - x[i]) * (ts - t[i]) / (td[d] - t[i])
                        cls = nq
                        for q in range(nq):
                            if xc >= lo[q] and xc <= hi[q]:
                                cls = q
                    for c in range(nq + 2):
                        if c == 0 or cls == -1 or cls == c - 1:
                            acc[c] += k[i, c]
            c0 = -1
            if abs(xd[d]) < td[d]:
                xc = xd[d] * ts / td[d]
                c0 = nq
                for q in range(nq):
                    if xc >= lo[q] and xc <= hi[q]:
                        c0 = q
            for c in range(nq + 2):
                m0 = 0.0
                if c0 != -1 and (c == 0 or c0 == c - 1):
                    m0 = 1.0
                kd[d, c] = A_AMP * (m0 + b * acc[c])
        return k, kd


def sprinkle(rho, td, xd, seed):
    """Poisson sprinkling (density rho per unit t-x area) of the u-v rectangle holding every diamond x0 -> y_d;
    elements with t >= t_d dropped; sorted by t."""
    rng = np.random.default_rng(seed)
    umax = float(np.max(td + xd))
    vmax = float(np.max(td - xd))
    area = 0.5 * umax * vmax
    n = rng.poisson(rho * area)
    u = rng.random(n) * umax
    v = rng.random(n) * vmax
    t, x = 0.5 * (u + v), 0.5 * (u - v)
    keep = t < float(np.min(td))
    t, x = t[keep], x[keep]
    o = np.argsort(t)
    return t[o], x[o]


def classes(m, rho, ts, td, xd, openings, seed, sign=-1.0, use_nb=True):
    """K at the detectors for the classes: full, each opening, outside. openings = [(lo, hi), ...]."""
    t, x = sprinkle(rho, td, xd, seed)
    b = sign * m * m / rho
    lo = np.array([o[0] for o in openings], float)
    hi = np.array([o[1] for o in openings], float)
    if use_nb and nb is not None:
        _, kd = _kernel_all(t, x, ts, lo, hi, b, td, xd)
        out = {"N": int(t.size), "full": kd[:, 0], "outside": kd[:, -1]}
        for q in range(len(openings)):
            out[f"open{q}"] = kd[:, q + 1]
        return out
    ker = _kernel_py
    out = {"N": int(t.size)}
    _, out["full"] = ker(t, x, ts, lo, hi, b, 0, td, xd)
    for q, (a_, b_) in enumerate(openings):
        _, out[f"open{q}"] = ker(t, x, ts, np.array([a_]), np.array([b_]), b, 1, td, xd)
    _, out["outside"] = ker(t, x, ts, lo, hi, b, 2, td, xd)
    return out


if __name__ == "__main__":
    # check: numba against numpy on a small sprinkling; completeness; timing at the card's densities
    td = np.full(5, 2.0)
    xd = np.linspace(-0.6, 0.6, 5)
    op = [(-0.25, -0.15), (0.15, 0.25)]
    t, x = sprinkle(300.0, td, xd, 1)
    b = -25.0 / 300.0
    lo, hi = np.array([-0.25, 0.15]), np.array([-0.15, 0.25])
    for mode, (l_, h_) in ((0, (lo, hi)), (1, (lo[:1], hi[:1])), (2, (lo, hi))):
        k1, d1 = _kernel_py(t, x, 1.0, l_, h_, b, mode, td, xd)
        k2, d2 = _kernel_nb(t, x, 1.0, l_, h_, b, mode, td, xd)
        print(f"mode {mode}: N {t.size}, max |nb - py| elements {np.max(np.abs(k1 - k2)):.1e}, detectors "
              f"{np.max(np.abs(d1 - d2)):.1e}")
    r1 = classes(5.0, 300.0, 1.0, td, xd, op, 3)
    r2 = classes(5.0, 300.0, 1.0, td, xd, op, 3, use_nb=False)
    print("one pass vs per class:", max(float(np.max(np.abs(r1[c] - r2[c]))) for c in ("full", "open0", "open1", "outside")))
    for rho in (float(a) for a in sys.argv[1:]) if len(sys.argv) > 1 else (2000.0,):
        a0 = time.time()
        r = classes(5.0, rho, 1.0, td, xd, op, 7)
        comp = np.max(np.abs(r["open0"] + r["open1"] + r["outside"] - r["full"]))
        print(f"rho {rho:g}: N {r['N']}, completeness {comp:.1e}, {time.time() - a0:.1f} s")
