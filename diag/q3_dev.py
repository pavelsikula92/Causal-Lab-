"""Q.3 development D1: the quantum measure of a thick three-strip screen for the chain propagator (1+1).

Card docs/quantum/Q3_card_draft.md (draft 0, not frozen), section 8 D1: the size of I3 and of the multi-strip
fraction at small N, before any test is written.

Slab t in [t_s, t_s + h]; strips (spacetime strips of the slab) x in [lo_q, hi_q], q = 0, 1, 2 (A, B, C). For an open
set X (a bit mask over the strips) a chain is transmitted if every element it has inside the slab lies in a strip of X
and every relation that crosses a face of the slab (t_s or t_s + h) crosses it inside a strip of X (the crossing rule of
Q.2 at both faces). K_X = the chain sum over the transmitted chains (K = aC(1 - abC)^-1, a = 1/2, b = -m^2/rho).
mu(X) = K_X^2;  I2(A,B) = mu(AB) - mu(A) - mu(B);  I3 = mu(ABC) - mu(AB) - mu(BC) - mu(AC) + mu(A) + mu(B) + mu(C).
With h = 0 (thin screen) every chain crosses once and I3 = 0 to rounding (instrument I1 of the card).
"""

from __future__ import annotations

import math
import sys
import time

import numpy as np
import numba as nb

from diag.q2_dev import sprinkle

A_AMP = 0.5
SETS = [0b001, 0b010, 0b100, 0b011, 0b110, 0b101, 0b111]          # A, B, C, AB, BC, AC, ABC


@nb.njit(cache=True)
def _strip(xc, lo, hi):
    for q in range(lo.size):
        if xc >= lo[q] and xc <= hi[q]:
            return q
    return -1


@nb.njit(cache=True)
def _req(t1, x1, t2, x2, ts, h, lo, hi):
    """Strips a relation 1 -> 2 needs (bit mask), or -1 if it crosses a face outside every strip."""
    need = 0
    for face in (ts, ts + h):
        if t1 < face and t2 > face:
            xc = x1 + (x2 - x1) * (face - t1) / (t2 - t1)
            q = _strip(xc, lo, hi)
            if q < 0:
                return -1
            need |= 1 << q
        if h == 0.0:
            break
    return need


@nb.njit(cache=True)
def kernel(t, x, ts, h, lo, hi, b, sets, td, xd):
    n = t.size
    ns = sets.size
    k = np.zeros((n, ns))
    u = t + x
    v = t - x
    el = np.zeros(n, np.int64)                       # strip mask of an element in the slab (0 outside the slab)
    for j in range(n):
        if h > 0.0 and t[j] >= ts and t[j] <= ts + h:
            q = _strip(x[j], lo, hi)
            el[j] = -1 if q < 0 else (1 << q)
    acc = np.zeros(ns)
    for j in range(n):
        acc[:] = 0.0
        if el[j] == -1:
            continue
        for i in range(j):
            if u[i] < u[j] and v[i] < v[j] and el[i] != -1:
                r = _req(t[i], x[i], t[j], x[j], ts, h, lo, hi)
                if r < 0:
                    continue
                need = r | el[j]
                for s in range(ns):
                    if (need & ~sets[s]) == 0 and (el[i] & ~sets[s]) == 0:
                        acc[s] += k[i, s]
        r0 = _req(0.0, 0.0, t[j], x[j], ts, h, lo, hi) if abs(x[j]) < t[j] else -1
        for s in range(ns):
            if (el[j] & ~sets[s]) != 0:
                k[j, s] = 0.0
                continue
            m0 = 1.0 if (r0 >= 0 and ((r0 | el[j]) & ~sets[s]) == 0) else 0.0
            k[j, s] = A_AMP * (m0 + b * acc[s])
    kd = np.zeros((td.size, ns))
    for d in range(td.size):
        acc[:] = 0.0
        for i in range(n):
            if u[i] < td[d] + xd[d] and v[i] < td[d] - xd[d] and el[i] != -1:
                r = _req(t[i], x[i], td[d], xd[d], ts, h, lo, hi)
                if r < 0:
                    continue
                for s in range(ns):
                    if (r & ~sets[s]) == 0:
                        acc[s] += k[i, s]
        r0 = _req(0.0, 0.0, td[d], xd[d], ts, h, lo, hi) if abs(xd[d]) < td[d] else -1
        for s in range(ns):
            m0 = 1.0 if (r0 >= 0 and (r0 & ~sets[s]) == 0) else 0.0
            kd[d, s] = A_AMP * (m0 + b * acc[s])
    return kd


def measures(m, rho, ts, h, strips, td, xd, seed, sign=-1.0):
    t, x = sprinkle(rho, td, xd, seed)
    lo = np.array([s[0] for s in strips], float)
    hi = np.array([s[1] for s in strips], float)
    kd = kernel(t, x, ts, h, lo, hi, sign * m * m / rho, np.array(SETS, np.int64), td, xd)
    return t.size, kd                                  # (nd, 7) in the order of SETS


def interference(kd):
    mu = kd ** 2
    A, B, C, AB, BC, AC, ABC = (mu[:, i] for i in range(7))
    I2 = AB - A - B
    I3 = ABC - AB - BC - AC + A + B + C
    multi = kd[:, 6] - kd[:, 0] - kd[:, 1] - kd[:, 2]  # amplitude of the chains through two or three strips
    return I2, I3, multi


if __name__ == "__main__":
    ts, tdv = 1.0, 2.2
    strips = [(-0.34, -0.26), (-0.04, 0.04), (0.26, 0.34)]
    xd = np.array([-0.3, 0.0, 0.3]); td = np.full(3, tdv)
    m = float(sys.argv[1]) if len(sys.argv) > 1 else 5.0
    for h in [float(a) for a in sys.argv[3].split(",")] if len(sys.argv) > 3 else (0.0, 0.05, 0.2):
        for rho in (500.0, 2000.0):
            a0 = time.time()
            R = int(sys.argv[2]) if len(sys.argv) > 2 else 60
            I2s, I3s, MUs, MS = [], [], [], []
            for r in range(R):
                N, kd = measures(m, rho, ts, h, strips, td, xd, 9000 + r)
                I2, I3, multi = interference(kd)
                I2s.append(I2); I3s.append(I3); MUs.append(kd[:, 6] ** 2); MS.append(multi)
            I2s, I3s, MUs, MS = map(np.array, (I2s, I3s, MUs, MS))
            c = 1
            print(f"h {h} rho {rho} (N ~{N}) centre: I2 {I2s[:, c].mean():+.2e} +- {I2s[:, c].std() / math.sqrt(R):.1e}; "
                  f"I3 {I3s[:, c].mean():+.2e} +- {I3s[:, c].std() / math.sqrt(R):.1e} (|I3| max per order "
                  f"{np.max(np.abs(I3s)):.1e}); mu(ABC) {MUs[:, c].mean():.2e}; multi amp {MS[:, c].mean():+.2e} "
                  f"({time.time() - a0:.0f} s)", flush=True)
